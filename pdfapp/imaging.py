"""Detector-frame loading, calibrant-ring geometry and pyFAI integration."""

from __future__ import annotations

from base64 import b64encode
from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
import json
import math
from pathlib import Path
import re

import fabio.edfimage
import h5py
import numpy as np
from PIL import Image
from pyFAI.calibrant import CALIBRANT_FACTORY
from pyFAI.detectors import ALL_DETECTORS, Detector
from pyFAI.integrator.azimuthal import AzimuthalIntegrator
from scipy.ndimage import map_coordinates
from scipy.optimize import brentq, least_squares
from scipy.spatial import cKDTree
from skimage.measure import find_contours

from .common import InputError


MAX_PIXELS = 20_000_000
MAX_FILE_BYTES = 128 * 1024 * 1024
MAX_H5_OBJECTS = 1024
MAX_H5_CHUNK_BYTES = 64 * 1024 * 1024
MAX_POINTS = 3000
H5_MAGIC = b"\x89HDF\r\n\x1a\n"
TIFF_MAGIC = (b"II*\x00", b"MM\x00*", b"II+\x00", b"MM\x00+")
PARAMETERS = ("distance_m", "poni1_m", "poni2_m", "rot1_rad", "rot2_rad", "rot3_rad")
UNITS = {"q_inv_a": "q_A^-1", "two_theta_deg": "2th_deg"}
METHODS = {"no": ("no", "histogram", "cython"), "bbox": ("bbox", "histogram", "cython")}


@dataclass(frozen=True)
class Frame:
    data: np.ndarray
    kind: str
    index: int
    count: int
    dataset: str | None = None
    choices: tuple[str, ...] = ()
    storage_id: int | None = None


def number(config, key, default=None, *, low=-math.inf, high=math.inf):
    value = config.get(key, default)
    try:
        result = float(value)
        if isinstance(value, bool) or not math.isfinite(result) or not low <= result <= high:
            raise ValueError
    except (TypeError, ValueError, OverflowError) as exc:
        raise InputError("invalid_imaging_settings", f"{key} 超出允许范围或缺少数值。") from exc
    return result


def integer(config, key, default=None, *, low=0, high=1_000_000):
    value = number(config, key, default, low=low, high=high)
    if value != int(value):
        raise InputError("invalid_imaging_settings", f"{key} 必须为整数。")
    return int(value)


def image_shape(shape):
    if len(shape) != 2 or min(shape) < 3 or math.prod(shape) > MAX_PIXELS:
        raise InputError("invalid_image_shape", "只支持灰度二维图像，单帧最多 2,000 万像素。")
    return tuple(int(v) for v in shape)


def frame_index(index, count):
    if index >= count:
        raise InputError("invalid_frame_index", f"图像共有 {count} 帧，帧索引须从 0 开始。")
    return index


def h5_datasets(group):
    """Audit metadata without following links or reading array payloads."""
    datasets = {}
    visited = set()
    pending = [(group, 0)]
    seen_links = 0
    while pending:
        current, depth = pending.pop()
        address = h5py.h5o.get_info(current.id).addr
        if address in visited:
            continue
        visited.add(address)
        if depth > 32 or seen_links + len(current) > MAX_H5_OBJECTS:
            raise InputError("hdf5_metadata_limit", "HDF5 目录过深或条目过多。")
        for name in current:
            seen_links += 1
            if not isinstance(current.get(name, getlink=True), h5py.HardLink):
                raise InputError("unsafe_hdf5_link", "HDF5 文件包含外部链接或软链接。")
            item = current[name]
            if isinstance(item, h5py.Group):
                pending.append((item, depth + 1))
                continue
            if not isinstance(item, h5py.Dataset):
                continue
            props = item.id.get_create_plist()
            if item.is_virtual or props.get_external_count() > 0:
                raise InputError("unsafe_hdf5_storage", "HDF5 不允许外部存储或虚拟数据集。")
            if item.ndim in (2, 3) and item.dtype.kind in "buif":
                datasets[item.name] = item
    return datasets


def read_hdf5(path, dataset, index):
    with h5py.File(path, "r") as source:
        available = h5_datasets(source)
        choices = tuple(sorted(available))
        if not choices:
            raise InputError("missing_hdf5_image", "文件未包含二维图像或三维帧栈。")
        if dataset is None:
            if len(choices) != 1:
                raise InputError("ambiguous_hdf5_dataset", "请选择 HDF5 数据集。可选：" + ", ".join(choices[:12]))
            dataset = choices[0]
        if not isinstance(dataset, str) or len(dataset) > 1024:
            raise InputError("invalid_hdf5_dataset", "HDF5 数据集路径无效。")
        key = "/" + dataset.lstrip("/")
        if key not in available:
            raise InputError("invalid_hdf5_dataset", "HDF5 路径没有可用的数值图像。")
        image = available[key]
        image_shape(image.shape[-2:])
        if image.chunks and math.prod(image.chunks) * image.dtype.itemsize > MAX_H5_CHUNK_BYTES:
            raise InputError("hdf5_chunk_too_large", "HDF5 单个解压数据块最多支持 64 MiB。")
        props = image.id.get_create_plist()
        if any(props.get_filter(i)[0] not in (1, 2, 3, 4, 5, 6) for i in range(props.get_nfilters())):
            raise InputError("unsupported_hdf5_filter", "HDF5 图像需要受支持的内置数据滤镜。")
        count = image.shape[0] if image.ndim == 3 else 1
        frame_index(index, count)
        pixels = image[index, :, :] if image.ndim == 3 else image[:, :]
        address = h5py.h5o.get_info(image.id).addr
        return Frame(pixels, "hdf5", index, count, key, choices, storage_id=address)


def edf_header(path):
    with path.open("rb") as stream:
        prefix = stream.read(65536)
    end = prefix.find(b"}")
    if end < 0:
        raise InputError("invalid_edf", "EDF 图像标头无效或过长。")
    header = {}
    for field in prefix[:end].lstrip(b"{\r\n ").decode("ascii", errors="replace").split(";"):
        key, separator, value = field.partition("=")
        if separator:
            header[key.strip().casefold()] = value.strip()
    if any("binaryfilename" in key for key in header):
        raise InputError("unsafe_edf_storage", "EDF 外部二进制引用不受支持。")
    if header.get("compression", "none").casefold() not in ("none", "no", "0"):
        raise InputError("unsupported_edf_compression", "请提交未压缩的 EDF。")
    image_shape((int(header.get("dim_2", "0")), int(header.get("dim_1", "0"))))


def load_frame(value, config, prefix="", *, is_mask=False):
    path = Path(value)
    index = integer(config, f"{prefix}frame_index", 0)
    dataset = config.get(f"{prefix}hdf5_dataset")
    try:
        if path.stat().st_size > MAX_FILE_BYTES:
            raise InputError("imaging_file_too_large", "单个图像文件最多支持 128 MiB。")
        with path.open("rb") as stream:
            magic = stream.read(16)
        if magic.startswith(H5_MAGIC):
            return read_hdf5(path, dataset, index)
        if any(magic.startswith(signature) for signature in TIFF_MAGIC):
            with Image.open(path, formats=["TIFF"]) as image:
                count = image.n_frames
                image.seek(frame_index(index, count))
                image_shape((image.height, image.width))
                if len(image.getbands()) != 1:
                    raise InputError("invalid_image_shape", "多通道 TIFF 不能用于方位积分。")
                return Frame(np.asarray(image), "tiff", index, count)
        if magic.lstrip().startswith(b"{"):
            edf_header(path)
            frame_index(index, 1)
            with fabio.edfimage.EdfImage().read(str(path)) as image:
                if image.nframes != 1:
                    raise InputError("invalid_edf", "EDF 请按单帧上传，帧栈可使用 HDF5。")
                image_shape(image.data.shape)
                return Frame(np.asarray(image.data), "edf", 0, 1)
        if is_mask and magic.startswith(b"\x93NUMPY"):
            frame_index(index, 1)
            image = np.load(path, mmap_mode="r", allow_pickle=False, max_header_size=8192)
            image_shape(image.shape)
            if image.dtype.kind not in "bui":
                raise InputError("invalid_imaging_mask", "NumPy 掩膜必须采用布尔或整数类型。")
            return Frame(image, "npy", 0, 1)
        raise InputError("unsupported_image_format", "请上传 TIFF、EDF 或 HDF5。掩膜另支持 NumPy .npy。")
    except InputError:
        raise
    except (OSError, ValueError, TypeError, OverflowError, KeyError, RuntimeError, Image.DecompressionBombError) as exc:
        raise InputError("unreadable_image", "图像文件畸形、损坏或格式不受支持。") from exc


def frame_summary(frame):
    return {
        "image_format": frame.kind, "shape": list(frame.data.shape),
        "frame_index": frame.index, "frame_count": frame.count,
        "hdf5_dataset": frame.dataset, "hdf5_datasets": list(frame.choices),
    }


def file_digest(path):
    if path is None:
        return None
    with Path(path).open("rb") as stream:
        digest = sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def user_mask(mask_path, config, shape):
    if mask_path is None:
        return np.zeros(shape, dtype=bool)
    array = load_frame(mask_path, config, "mask_", is_mask=True).data
    if array.shape != shape or not np.all(np.isfinite(array)):
        raise InputError("invalid_imaging_mask", "掩膜的尺寸必须和图像一致，且内容必须为有限数值。")
    return np.asarray(array != 0)


def valid_pixels(arrays, mask, detector=None):
    result = mask.copy()
    if detector is not None and detector.mask is not None:
        result |= detector.mask != 0
    for values in arrays:
        result |= ~np.isfinite(values) | (values < 0)
    if np.all(result):
        raise InputError("invalid_imaging_mask", "掩膜或无效像素覆盖了整张图。")
    return result


def check_exposure(arrays, mask, config):
    """Screen the common usable area. An unknown linear limit is never inferred from bit depth."""
    limit = None
    if config.get("saturation_limit") is not None:
        limit = number(config, "saturation_limit", low=1.e-12)
    checks = []
    for data in arrays:
        valid = data[~mask]
        highest = float(np.max(valid))
        plateau = int(np.count_nonzero(valid == highest))
        # A repeated maximum is only evidence of possible clipping. Ask for review
        # instead of quietly removing peaks from the radial profile.
        if limit is not None and highest >= limit:
            raise InputError("saturated_image", f"有效区域有 {np.count_nonzero(valid >= limit)} 个像素达到或超过设定上限 {limit:g}。请核对线性区、曝光和掩膜。")
        if highest > 0 and plateau >= max(32, math.ceil(valid.size * .001)):
            raise InputError("possible_clipping", f"有效区域有 {plateau} 个像素同为最大值 {highest:g}，疑似截顶。请核对原始计数及曝光或排除异常像素后重试。")
        checks.append({"maximum": highest, "maximum_count": plateau})
    return {"saturation_limit": limit, "frames": checks, "dark_field": "unknown", "flat_field": "unknown"}


def check_priors(config, wave, distance_mm):
    """Compare with separately recorded *effective* distance, not a motor setting."""
    record = {}
    if config.get("prior_wavelength_angstrom") is not None:
        known = number(config, "prior_wavelength_angstrom", low=0.02, high=5)
        record["prior_wavelength_angstrom"] = known
        if not math.isclose(wave, known, rel_tol=1.e-6):
            raise InputError("wavelength_conflict", "几何波长与独立采集记录不一致。请先统一波长，避免距离补偿波长误差。")
    if config.get("prior_distance_mm") is not None or config.get("distance_tolerance_mm") is not None:
        dist = number(config, "prior_distance_mm", low=5, high=50000)
        tol = number(config, "distance_tolerance_mm", low=1.e-6, high=dist)
        record.update(prior_distance_mm=dist, distance_tolerance_mm=tol)
        if abs(distance_mm - dist) > tol + 1.e-9:
            raise InputError("distance_conflict", f"距离 {distance_mm:.4f} mm 超出独立记录的 {dist:g} ± {tol:g} mm。请区分有效距离和电机读数。")
    return record


def measurement_warnings(priors, exposure):
    notes = []
    if "prior_wavelength_angstrom" not in priors or "prior_distance_mm" not in priors:
        notes.append("波长和有效距离未完全交叉核对，低角区两者可互相补偿。请核对采集记录。")
    if exposure["saturation_limit"] is None:
        notes.append("未提供探测器线性上限，仅筛查明显截顶。暗场、平场校正状态未知。")
    else:
        notes.append("按给定上限检查了有效像素。暗场、平场校正状态未知。")
    return notes


def preview_image(pixels, mask, max_side=650):
    h, w = pixels.shape
    factor = max(1, math.ceil(max(h, w) / max_side))
    scaled = pixels[::factor, ::factor]
    masked = mask[::factor, ::factor]
    valid = np.maximum(scaled[~masked], 0).astype(float)
    if valid.size == 0:
        valid = np.asarray(pixels[~mask], dtype=float)
    lo, hi = np.quantile(np.log1p(valid), [0.02, 0.998])
    compressed = np.log1p(np.maximum(np.where(masked, 0, scaled), 0).astype(float))
    shade = np.clip((compressed - lo) / max(hi - lo, 1e-9), 0, 1)
    shade = np.asarray(255 * shade, dtype=np.uint8)
    pixels_rgb = np.repeat(shade[:, :, None], 3, axis=2)
    pixels_rgb[masked] = (108, 40, 90)
    buffer = BytesIO()
    Image.fromarray(pixels_rgb).save(buffer, format="PNG")
    return {
        "data_url": "data:image/png;base64," + b64encode(buffer.getvalue()).decode("ascii"),
        "width": shade.shape[1], "height": shade.shape[0], "source_width": w, "source_height": h,
    }


def config_object(value):
    if not isinstance(value, dict):
        raise InputError("invalid_imaging_settings", "二维计算参数必须为 JSON 对象。")
    return value


def preview(image_path, config, *, mask_path=None):
    config = config_object(config)
    frame = load_frame(image_path, config)
    mask = valid_pixels((frame.data,), user_mask(mask_path, config, frame.data.shape))
    return {"preview": preview_image(frame.data, mask),
            "summary": {**frame_summary(frame), "masked_pixels": int(np.count_nonzero(mask))}}


def detector_for(name, shape, config):
    if not isinstance(name, str) or len(name) > 80:
        raise InputError("invalid_detector", "请选择已支持的探测器。")
    key = re.sub(r"[^a-z0-9]", "", name.casefold())
    orientation = integer(config, "orientation", 3, low=1, high=4)
    if key in ("detector", "generic"):
        return Detector(pixel1=number(config, "pixel1_m", low=1e-6, high=0.01),
                        pixel2=number(config, "pixel2_m", low=1e-6, high=0.01),
                        max_shape=shape, orientation=orientation)
    catalog = {re.sub(r"[^a-z0-9]", "", str(k).casefold()): v for k, v in ALL_DETECTORS.items()}
    if key not in catalog:
        raise InputError("invalid_detector", "探测器须是 pyFAI 内置型号，或使用有像素尺寸的 generic。")
    try:
        detector = catalog[key](orientation=orientation)
    except (TypeError, ValueError, RuntimeError) as exc:
        raise InputError("invalid_detector", "该探测器型号需要当前工作流未支持的配置。") from exc
    if tuple(detector.shape or detector.max_shape or ()) != shape:
        raise InputError("geometry_shape_mismatch", "探测器型号的图像尺寸与上传帧不一致。")
    for k, physical in (("pixel1_m", detector.pixel1), ("pixel2_m", detector.pixel2)):
        if k in config and not math.isclose(number(config, k), physical, rel_tol=5e-6):
            raise InputError("invalid_detector", "指定像素尺寸与内置探测器不一致。")
    return detector


def make_ai(geometry, shape):
    geo = config_object(geometry)
    if "image_shape" in geo and geo["image_shape"] != list(shape):
        raise InputError("geometry_shape_mismatch", "复用几何的图像尺寸与上传帧不一致。")
    detector = detector_for(geo.get("detector"), shape, geo)
    params = [number(geo, PARAMETERS[0], low=0.005, high=50)]
    params.extend(number(geo, key, low=-5, high=5) for key in PARAMETERS[1:3])
    for key in PARAMETERS[3:]:
        angle = number(geo, key, 0, low=-math.tau, high=math.tau)
        if not -math.pi <= angle <= math.pi:
            angle = (angle + math.pi) % math.tau - math.pi
        params.append(angle)
    angstrom = number(geo, "wavelength_angstrom", low=0.02, high=5)
    return AzimuthalIntegrator(*params, detector=detector, wavelength=angstrom * 1e-10), params


def geometry_json(detector_name, ai, params, shape):
    return {
        "schema_version": 1, "detector": detector_name, "image_shape": list(shape),
        "pixel1_m": float(ai.detector.pixel1), "pixel2_m": float(ai.detector.pixel2),
        "orientation": int(ai.detector.orientation), "wavelength_angstrom": ai.wavelength * 1e10,
        **dict(zip(PARAMETERS, map(float, params), strict=True)),
    }


def poni_geometry(value, shape):
    if not isinstance(value, str) or len(value) > 16384:
        raise InputError("invalid_poni", "PONI 必须是小于 16 KiB 的内联文本。")
    fields = {"poni_version", "detector", "detector_config", "pixelsize1", "pixelsize2",
              "distance", "poni1", "poni2", "rot1", "rot2", "rot3", "wavelength"}
    parsed = {}
    for line in value.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        key, colon, content = line.partition(":")
        key = key.strip().casefold()
        if not colon or key not in fields or key in parsed:
            raise InputError("invalid_poni", "PONI 含未支持字段、外部路径或重复设置。")
        parsed[key] = content.strip()
    try:
        detector = json.loads(parsed.get("detector_config", "{}"))
    except (ValueError, RecursionError) as exc:
        raise InputError("invalid_poni", "PONI 探测器参数须为 JSON 对象。") from exc
    if not isinstance(detector, dict) or set(detector) - {"pixel1", "pixel2", "max_shape", "orientation"}:
        raise InputError("invalid_poni", "PONI 探测器只支持内联尺寸、像素和方向，外部路径不可用。")
    if detector.get("max_shape") not in (None, list(shape)):
        raise InputError("geometry_shape_mismatch", "PONI 记录尺寸与图像不一致。")
    result = {
        "detector": parsed.get("detector", "generic"),
        "wavelength_angstrom": number(parsed, "wavelength", low=2e-12, high=5e-10) * 1e10,
        "distance_m": parsed.get("distance"), "poni1_m": parsed.get("poni1"), "poni2_m": parsed.get("poni2"),
        "rot1_rad": parsed.get("rot1", 0), "rot2_rad": parsed.get("rot2", 0), "rot3_rad": parsed.get("rot3", 0),
        "orientation": detector.get("orientation", 3) or 3,
    }
    for index in (1, 2):
        size = detector.get(f"pixel{index}", parsed.get(f"pixelsize{index}"))
        if size is not None:
            result[f"pixel{index}_m"] = size
    return result


def as_poni(geometry):
    detector = "Detector" if geometry["detector"].casefold() == "generic" else geometry["detector"]
    config = {"pixel1": geometry["pixel1_m"], "pixel2": geometry["pixel2_m"],
              "max_shape": geometry["image_shape"], "orientation": geometry["orientation"]}
    values = list(zip(("Distance", "Poni1", "Poni2", "Rot1", "Rot2", "Rot3"),
                      (geometry[k] for k in PARAMETERS), strict=True))
    values.append(("Wavelength", geometry["wavelength_angstrom"] * 1e-10))
    return "\n".join(["poni_version: 2.1", f"Detector: {detector}",
                      "Detector_config: " + json.dumps(config),
                      *(f"{key}: {value:.15g}" for key, value in values)]) + "\n"


def standard_rings(name, wavelength_m):
    aliases = {key.casefold(): key for key in CALIBRANT_FACTORY.keys()}
    if not isinstance(name, str) or name.casefold() not in aliases:
        raise InputError("invalid_calibrant", "标样须使用 pyFAI 内置名称，如 LaB6 或 CeO2。")
    chosen = aliases[name.casefold()]
    sample = CALIBRANT_FACTORY(chosen)
    sample.wavelength = wavelength_m
    theta = np.array([angle for angle in sample.get_2th() if angle is not None], dtype=float)
    q = (4 * np.pi / (wavelength_m * 1e10)) * np.sin(theta / 2)
    return chosen, q


def automatic_points(image, mask, ai, rings, q_tolerance):
    shape = image.shape
    q = (ai.qArray(shape) / 10).ravel()
    chi = ai.center_array(shape, unit="chi_rad").ravel()
    signal = image.ravel()
    available = np.flatnonzero(~mask.ravel())
    sorted_pixels = available[np.argsort(q[available])]
    sorted_q = q[sorted_pixels]
    # Dark modules and gaps are masked before peaks are picked by radial/azimuthal neighborhood.
    sector = np.floor((chi + np.pi) * (72 / (2 * np.pi))).astype(int)
    points = []
    for ring, target in enumerate(rings):
        left, right = np.searchsorted(sorted_q, [target - q_tolerance, target + q_tolerance])
        match = sorted_pixels[left:right]
        if match.size < 8:
            continue
        for angle_index in np.unique(sector[match]):
            local = match[sector[match] == angle_index]
            if local.size < 8:
                continue
            intensity = signal[local].astype(float)
            best = int(np.argmax(intensity))
            median = float(np.median(intensity))
            scatter = 1.4826 * np.median(np.abs(intensity - median))
            if intensity[best] < median + 4 * max(scatter, math.sqrt(max(median, 1)), 1):
                continue
            y, x = np.unravel_index(local[best], shape)
            points.append((float(y), float(x), ring, False))
    return points


def aps_radial_points(image, mask, ai, rings, center):
    """Locate resolved radial maxima between neighboring CeO2 rings on the APS panel."""
    xc, yc = center
    points = []
    for angle in np.deg2rad(np.arange(15, 335, 8)):
        cs, sn = np.cos(angle), np.sin(angle)

        def q_at(radius):
            theta = ai.tth(np.atleast_1d(yc + radius * sn), np.atleast_1d(xc + radius * cs))
            return float(4 * np.pi * np.sin(theta[0] / 2) / (ai.wavelength * 1e10))

        left_q, right_q = q_at(1), q_at(980)
        positions = [(index, brentq(lambda radius: q_at(radius) - target, 1, 980))
                     for index, target in enumerate(rings) if left_q < target < right_q]
        for j, (ring, radius) in enumerate(positions):
            gaps = [abs(radius - other) for other_ring, other in positions[max(0, j - 1):j + 2]
                    if other_ring != ring]
            half = min(6.5, 0.46 * min(gaps or [15]))
            if half < 2.4:
                continue
            grid = np.linspace(radius - half, radius + half, round(half * 8) + 1)
            # Reject a ray window if a masked neighbour would enter bilinear interpolation.
            yy, xx = yc + grid * sn, xc + grid * cs
            row, col = np.floor(yy).astype(int), np.floor(xx).astype(int)
            if np.any(mask[row, col] | mask[row + 1, col] | mask[row, col + 1] | mask[row + 1, col + 1]):
                continue
            curve = map_coordinates(image, [yy, xx], order=1)
            peak = int(curve.argmax())
            if peak < 3 or peak >= len(grid) - 3:
                continue
            flank = max(curve[:3].mean(), curve[-3:].mean())
            if curve[peak] < flank * 1.075 + 250:
                continue
            a, b, c = map(float, curve[peak - 1:peak + 2])
            curvature = a - 2 * b + c
            offset = 0.5 * (a - c) / curvature if curvature < 0 else 0.0
            r = grid[peak] + np.clip(offset, -1, 1) * (grid[1] - grid[0])
            y, x = float(yc + r * sn), float(xc + r * cs)
            if not mask[round(y), round(x)]:
                points.append((y, x, ring, False))
    return points


def fit_aps_geometry(image, mask, ai, start, rings, config, detector_name):
    """Refit the known APS panel in stages, withholding complete rings per stage."""
    if image.shape != (2048, 2048) or config.get("calibrant", "").lower() != "ceo2":
        raise InputError("invalid_imaging_settings", "APS 分阶段选环须用于已核对的 2048×2048 CeO₂ 标样。")
    center = (number(config, "center_x_px", low=1000, high=1025),
              number(config, "center_y_px", low=1000, high=1025))
    stage_results = []
    for limit in (5, 18, 40):
        selected_rings = [ring for ring in (2, 5, 8) if ring < limit]
        adjustable = ["distance", "center_x", "center_y"]
        if limit > 5:
            adjustable += ["rot1", "rot2"]
        points = aps_radial_points(image, mask, ai, rings[:limit], center)
        start, report = fit_ring_geometry(ai, start, points, rings, {
            **config, "fit_parameters": adjustable, "holdout_rings": selected_rings
        }, panel_center=center)
        stage_results.append({"ring_limit": limit, "status": report["status"],
                              "holdout_rms_q": report["holdout_rms_q"],
                              "sector_validation": report["sector_validation"]})
        if report["status"] != "passed":
            break
        geometry = geometry_json(detector_name, ai, start, image.shape)
        ai, start = make_ai(geometry, image.shape)
    return start, {**report, "strategy": "aps_11idb_radial", "stages": stage_results}


def explicit_points(entries, shape, mask, n_rings):
    if not isinstance(entries, list) or len(entries) > MAX_POINTS:
        raise InputError("invalid_ring_points", "手动环点须是数组，最多 3000 点。")
    points = []
    known = set()
    for entry in entries:
        if not isinstance(entry, dict):
            raise InputError("invalid_ring_points", "环点须含 x、y、ring 字段。")
        y = number(entry, "y", low=0, high=shape[0] - 1)
        x = number(entry, "x", low=0, high=shape[1] - 1)
        ring = integer(entry, "ring", low=0, high=n_rings - 1)
        if mask[round(y), round(x)]:
            raise InputError("invalid_ring_points", "手动环点落在掩膜或无效像素上。")
        held = entry.get("holdout", False)
        key = (y, x)
        if key in known or not isinstance(held, bool):
            raise InputError("invalid_ring_points", "环点重复或留出标记无效。")
        known.add(key)
        points.append((y, x, ring, held))
    return points


def sector_split(ai, selected, panel_center):
    """Withhold angular blocks before any fit; APS uses the same rays in every stage."""
    if panel_center is not None:
        cx, cy = panel_center
        angle = np.degrees(np.arctan2(selected[:, 0] - cy, selected[:, 1] - cx)) % 360
        return angle, [(0.,45.), (180.,225.)], "panel_xy_deg"
    # A narrow arc can straddle ±180°. Unwrap at the largest empty azimuth gap.
    angle = np.degrees(ai.chi(selected[:, 0].copy(), selected[:, 1].copy())) % 360
    az = np.sort(angle)
    cut = (np.argmax(np.diff(np.r_[az, az[0] + 360])) + 1) % len(az)
    angle = (angle - az[cut]) % 360 + az[cut]
    # Boundaries depend only on angular coverage, never on residuals.
    edge = float(np.quantile(angle, .20))
    return angle, [(float(az[cut]), edge)], "initial_chi_deg_unwrapped"


def fit_ring_geometry(ai, start, points, rings, config, *, panel_center=None):
    expected = {"distance", "center_x", "center_y", "rot1", "rot2"}
    adjustable = config.get("fit_parameters", ["distance", "center_x", "center_y"])
    if (not isinstance(adjustable, list) or not adjustable or
            any(not isinstance(p, str) or p not in expected for p in adjustable) or
            len(set(adjustable)) != len(adjustable)):
        raise InputError("invalid_imaging_settings", "待精修参数须来自 distance、center_x、center_y、rot1、rot2。")
    indices = np.array([i for i, key in enumerate(("distance", "center_y", "center_x", "rot1", "rot2"))
                        if key in adjustable])
    start = np.asarray(start, dtype=float)
    ordered = sorted(points, key=lambda p: (p[2], p[0], p[1]))
    selected = np.asarray(ordered, dtype=float).reshape(-1, 4)
    holdout = selected[:, 3].astype(bool)
    held_rings = config.get("holdout_rings", [])
    if not isinstance(held_rings, list) or len(held_rings) > len(rings):
        raise InputError("invalid_ring_points", "holdout_rings 须为 0 起算的环号数组。")
    held_rings = sorted({integer({"ring": ring}, "ring", high=len(rings)-1) for ring in held_rings})
    available_rings = sorted({int(ring) for ring in selected[:, 2]})
    if not held_rings and len(available_rings) >= 3:
        held_rings = [available_rings[(len(available_rings)-1)//2]]
    if set(held_rings) - set(available_rings):
        raise InputError("insufficient_ring_points", "预留整环无可用环点。请确认其可见性或手动补点。")
    if not held_rings:
        raise InputError("insufficient_ring_points", "至少需要三个可见环，其中一个整环留出，另两个用于拟合。")
    holdout |= np.isin(selected[:, 2], held_rings)
    angle, boundaries, basis = sector_split(ai, selected, panel_center)
    blocks = [(angle >= lo) & (angle < hi) & ~holdout for lo,hi in boundaries]
    reserved = np.logical_or.reduce(blocks)
    train = selected[~(holdout | reserved), :3]
    test = selected[holdout, :3]
    if (len(train) < max(8, 2 * len(indices)) or len(set(train[:, 2])) < 2 or
            any(np.count_nonzero(test[:, 2] == ring) < 2 for ring in held_rings) or
            any(len(set(selected[block,2])) < 2 for block in blocks)):
        raise InputError("insufficient_ring_points", "整环及独立方位扇区留出后须有跨两环的至少八个训练点，每个留出环至少两点，各扇区至少跨两环。请核对初值、掩膜或补充环点。")

    def residual(parameters, rows):
        tth = ai.tth(rows[:, 0], rows[:, 1], param=list(parameters), path="cython")
        return (4 * np.pi / (ai.wavelength * 1e10)) * np.sin(tth / 2) - rings[rows[:, 2].astype(int)]

    def residual_selected(values):
        full = start.copy()
        full[indices] = values
        return residual(full, train)

    lower = np.array([0.005, -5, -5, -math.pi, -math.pi])
    upper = np.array([50, 5, 5, math.pi, math.pi])
    fit = least_squares(residual_selected, start[indices], bounds=(lower[indices], upper[indices]),
                        x_scale="jac", loss="soft_l1", f_scale=0.003, max_nfev=240)
    params = start.copy()
    params[indices] = fit.x
    sv = np.linalg.svd(fit.jac, compute_uv=False)
    condition = float(sv[0] / sv[-1]) if sv[-1] > 0 else math.inf
    if not fit.success or condition > 1e7 or np.any(fit.active_mask):
        raise InputError("unidentifiable_geometry", "环点无法稳定确定所选几何参数。可固定部分参数或增加覆盖不同方位的环点。")

    def records(rows, errors):
        return [{"x": float(x), "y": float(y), "ring": int(ring), "delta_q": float(error)}
                for (y, x, ring), error in zip(rows, errors, strict=True)]

    train_err = residual(params, train)
    test_err = residual(params, test)
    holdout_rms = float(np.sqrt(np.mean(test_err**2)))
    max_holdout = number(config, "max_holdout_rms_q", 0.025, low=1e-5, high=1.0)
    holdout_ring_rms = {str(ring): float(np.sqrt(np.mean(test_err[test[:, 2] == ring]**2)))
                        for ring in held_rings}
    sectors = []
    for (lo, hi), block in zip(boundaries, blocks, strict=True):
        err = residual(params, selected[block,:3])
        sectors.append({"azimuth_deg":[lo, hi], "count":int(err.size),
                        "rms_q":float(np.sqrt(np.mean(err**2))),"mean_delta_q":float(np.mean(err))})
    sector_rows = selected[reserved,:3]
    sector_err = residual(params, sector_rows)
    passed = (holdout_rms <= max_holdout and all(error <= max_holdout for error in holdout_ring_rms.values())
              and all(item["rms_q"] <= max_holdout for item in sectors))
    report = {
        "status": "passed" if passed else "review_required",
        "rms_q": float(np.sqrt(np.mean(train_err**2))), "holdout_rms_q": holdout_rms,
        "initial_rms_q": float(np.sqrt(np.mean(residual(start, train)**2))),
        "train_count": len(train), "holdout_count": len(test),
        "train_ring_ids": sorted({int(ring) for ring in train[:, 2]}),
        "holdout_point_ring_ids": sorted({int(ring) for ring in test[:, 2]}),
        "holdout_rings": held_rings, "holdout_ring_rms_q": holdout_ring_rms,
        "train_points": records(train, train_err), "holdout_points": records(test, test_err),
        "sector_validation": {"basis":basis, "sectors":sectors, "count":len(sector_rows),
                              "rms_q":float(np.sqrt(np.mean(sector_err**2)))},
        "sector_points": records(sector_rows, sector_err),
        "max_holdout_rms_q": max_holdout, "jacobian_condition": condition,
        "fit_parameters": adjustable, "fixed_wavelength": True, "fixed_rot3": True,
    }
    return params, report


def ring_overlay(ai, shape, rings):
    step = max(1, math.ceil(max(shape) / 470))
    yy, xx = np.mgrid[0:shape[0]:step, 0:shape[1]:step]
    q = (4 * np.pi / (ai.wavelength * 1e10)) * np.sin(ai.tth(yy, xx) / 2)
    low, high = float(np.min(q)), float(np.max(q))
    output = []
    for index, ring in enumerate(rings):
        if not low < ring < high:
            continue
        segments = []
        for contour in find_contours(q, level=ring):
            if len(contour) >= 3:
                thin = contour[::max(1, math.ceil(len(contour) / 180))]
                segments.append((thin[:, ::-1] * step).round(2).tolist())
        if segments:
            output.append({"ring": index, "q": float(ring), "segments": segments})
    return output


def calibrate(image_path, config, *, mask_path=None):
    config = config_object(config)
    frame = load_frame(image_path, config)
    shape = frame.data.shape
    detector_name = config.get("detector", "generic")
    detector_config = {"orientation": config.get("orientation", 3)}
    if re.sub(r"[^a-z0-9]", "", str(detector_name).casefold()) in ("generic", "detector"):
        detector_config.update({f"pixel{i}_m": number(config, f"pixel{i}_mm", low=0.001, high=10) * 1e-3
                                for i in (1, 2)})
    detector = detector_for(detector_name, shape, detector_config)
    mask = valid_pixels((frame.data,), user_mask(mask_path, config, shape), detector)
    rotations = config.get("rotation_rad", [0, 0, 0])
    if not isinstance(rotations, list) or len(rotations) != 3:
        raise InputError("invalid_imaging_settings", "rotation_rad 须为三个弧度数值。")
    possible = {name: value for name, value in zip(PARAMETERS[3:], rotations, strict=True)}
    start = {
        "detector": detector_name, **detector_config,
        "wavelength_angstrom": number(config, "wavelength_angstrom", low=0.02, high=5),
        "distance_m": number(config, "distance_mm", low=5, high=50000) * 1e-3,
        "poni1_m": (number(config, "center_y_px", (shape[0] - 1) / 2) + 0.5) * detector.pixel1,
        "poni2_m": (number(config, "center_x_px", (shape[1] - 1) / 2) + 0.5) * detector.pixel2,
        **possible,
    }
    initial, start_params = make_ai(start, shape)
    check_priors(config, start["wavelength_angstrom"], start["distance_m"] * 1000)
    exposure = check_exposure((frame.data,), mask, config)
    calibrant, rings = standard_rings(config.get("calibrant", "LaB6"), initial.wavelength)
    supplied = config.get("ring_points")
    mode = config.get("points_mode", "manual" if supplied is not None else "automatic")
    if mode not in ("automatic", "manual", "supplement"):
        raise InputError("invalid_ring_points", "points_mode 须为 automatic、manual 或 supplement。")
    if mode == "automatic" and config.get("ring_strategy") == "aps_11idb_radial":
        fitted, report = fit_aps_geometry(frame.data, mask, initial, start_params, rings, config, detector_name)
    else:
        points = explicit_points(supplied, shape, mask, len(rings)) if mode in ("manual", "supplement") else []
        if mode != "manual":
            tolerance = number(config, "ring_search_q_tolerance", 0.04, low=0.001, high=0.20)
            automatic = automatic_points(frame.data, mask, initial, rings, tolerance)
            if points and automatic:
                tree = cKDTree(np.array(points)[:, :2])
                dist, _ = tree.query(np.array(automatic)[:, :2])
                automatic = [point for point, gap in zip(automatic, dist, strict=True) if gap > 1]
            remaining = MAX_POINTS - len(points)
            subset = np.linspace(0, len(automatic) - 1, min(remaining, len(automatic)), dtype=int)
            points.extend(automatic[i] for i in subset)
        fitted, report = fit_ring_geometry(initial, start_params, points, rings, config)
    geometry = geometry_json(detector_name, initial, fitted, shape)
    priors = check_priors(config, geometry["wavelength_angstrom"], geometry["distance_m"] * 1000)
    report["geometry_check"] = priors
    warnings = measurement_warnings(priors, exposure)
    if report["status"] != "passed":
        warnings.insert(0, "留出环或方位扇区偏差超出设定阈值，请复核后再使用几何。")
    if report.get("strategy") == "aps_11idb_radial" and "prior_wavelength_angstrom" not in priors:
        report["status"] = "review_required"
        warnings.insert(0, "APS 分段拟合可用距离补偿错误的波长。请在读取设置中填写采集记录波长，核对后重新标定。")
    ai, _ = make_ai(geometry, shape)
    return {
        "preview": preview_image(frame.data, mask), "geometry": geometry, "poni_text": as_poni(geometry),
        "rings": ring_overlay(ai, shape, rings),
        "calibration": {**report, "calibrant": calibrant, "point_source": mode},
        "settings": {"mask_sha256": file_digest(mask_path), "image_sha256": file_digest(image_path),
                     "geometry_check": priors, "exposure": exposure},
        "summary": {**frame_summary(frame), "masked_pixels": int(np.count_nonzero(mask))},
        "warnings": warnings,
    }


def interval(config, key, *, low, high):
    value = config.get(key)
    if value is None:
        return None
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise InputError("invalid_imaging_settings", f"{key} 须为两个数值。")
    values = tuple(number({key: part}, key, low=low, high=high) for part in value)
    if values[0] >= values[1]:
        raise InputError("invalid_imaging_settings", f"{key} 上限须高于下限。")
    return values


APS_MASK_PAIRS = {
    "aps_11idb_170": (
        "9c41cfff27fb16326163be154ba834d54b071603a48c331b67a936f59dea28b3",
        "c5fd63de524373e5dfa574e4bd160b36e8ca6be946a5561abaca7e7246da9f48",
    ),
    "aps_11idb_180": (
        "94c2d3c3c90503916bc8700a2a71af7aefdb1e1c76c0e6d70fc5c690967e9d90",
        "4528ba2619209881c14885e953630715f303b68f17b0803d5af1a3c4eefe87a1",
    ),
}


def reference_aps_mask(profile, sample_hash, background_hash, shape):
    """Recreate the archived APS common mask for its exact sample/background pair."""
    if (shape != (2048, 2048) or not isinstance(profile, str) or
            APS_MASK_PAIRS.get(profile) != (sample_hash, background_hash)):
        raise InputError("invalid_imaging_mask", "参考掩膜只适用于与采集记录匹配的 APS 样品和本底。")
    y, x = np.ogrid[:2048, :2048]
    radius = np.hypot(x - 1011, y - 1012)
    angle = np.rad2deg(np.arctan2(y - 1012, x - 1011))
    mask = (radius < 24) | ((angle > -18) & (angle < 1)) | (x < 14) | (y < 14) | (
        x >= 2034) | (y >= 2034) | ((x > 1990) & (x < 2025))
    buffer = BytesIO()
    np.save(buffer, mask.astype(np.uint8))
    return mask, sha256(buffer.getvalue()).hexdigest()


def azimuth_scatter(ai, pixels, normalization, options):
    """Unweighted variation of sample intensity across illuminated sectors per bin.

    This is a heterogeneity diagnostic, never a replacement for counting errors.
    """
    params = {key:value for key,value in options.items() if key not in ("npt", "error_model")}
    res = ai.integrate2d_ng(pixels, npt_rad=options["npt"], npt_azim=8,
                            normalization_factor=normalization, **params)
    valid = (res.count >= 1.) & np.isfinite(res.intensity)
    active = valid.sum(axis=0)
    intensity = np.where(valid, res.intensity, 0.).astype(float)
    mean = intensity.sum(axis=0) / np.maximum(active, 1)
    ss = np.where(valid, (intensity - mean)**2, 0.).sum(axis=0)
    enough = (active >= 2) & (mean > 0)
    cv = np.sqrt(ss[enough] / (active[enough]-1)) / mean[enough]
    return {"azimuth_centers_deg": res.azimuthal.tolist(), "bins_per_sector": valid.sum(axis=1).tolist(),
            "bins_compared": int(len(cv)), "median_cv": float(np.median(cv)) if len(cv) else None,
            "p95_cv": float(np.quantile(cv, .95)) if len(cv) else None,
            "basis": "sample_before_background; unweighted sector SD/mean; >=1 pixel per sector; >=2 sectors"}


def integrate(image_path, config, *, mask_path=None, background_path=None):
    config = config_object(config)
    frame = load_frame(image_path, config)
    shape = frame.data.shape
    geo = config.get("geometry")
    poni = config.get("poni_text")
    if (geo is None) == (poni is None):
        raise InputError("invalid_imaging_geometry", "请提供几何 JSON 或 PONI 文本之一。")
    geo = poni_geometry(poni, shape) if geo is None else geo
    ai, params = make_ai(geo, shape)
    geometry = geometry_json(geo["detector"], ai, params, shape)
    priors = check_priors(config, geometry["wavelength_angstrom"], geometry["distance_m"] * 1000)
    if config.get("wavelength_angstrom") is not None and not math.isclose(
            number(config, "wavelength_angstrom"), geometry["wavelength_angstrom"], rel_tol=1.e-6):
        raise InputError("wavelength_conflict", "当前填写波长与积分几何不一致，请核对几何文件或重新标定。")
    background = load_frame(background_path, config, "background_") if background_path else None
    if background is not None and background.data.shape != shape:
        raise InputError("background_geometry_mismatch", "样品与背景图必须采用相同探测器尺寸和已确认的同一几何。")
    sample_hash = file_digest(image_path)
    background_hash = file_digest(background_path)
    if (background is not None and sample_hash == background_hash and
            (frame.storage_id, frame.index) == (background.storage_id, background.index)):
        raise InputError("identical_image_background", "样品与背景引用同一个图像帧。请提供独立背景。")
    declared = config.get("background_geometry")
    if background is not None and declared is not None:
        bg_ai, bg_params = make_ai(declared, shape)
        expected = np.array([*params, ai.wavelength, ai.detector.pixel1, ai.detector.pixel2])
        actual = np.array([*bg_params, bg_ai.wavelength, bg_ai.detector.pixel1, bg_ai.detector.pixel2])
        if (type(ai.detector) is not type(bg_ai.detector) or ai.detector.orientation != bg_ai.detector.orientation
                or not np.allclose(expected, actual, rtol=1e-6, atol=0)):
            raise InputError("background_geometry_mismatch", "背景的独立几何声明与样品几何不一致。")
    arrays = (frame.data, background.data) if background else (frame.data,)
    mask_recipe = config.get("mask_recipe")
    if mask_recipe is not None and mask_path is None:
        selected_mask, mask_hash = reference_aps_mask(mask_recipe, sample_hash, background_hash, shape)
    else:
        selected_mask = user_mask(mask_path, config, shape)
        mask_hash = file_digest(mask_path)
        mask_recipe = None
    mask = valid_pixels(arrays, selected_mask, ai.detector)
    exposure = check_exposure(arrays, mask, config)

    npt = integer(config, "npt", 1600, low=16, high=50_000)
    unit, method = config.get("unit", "q_inv_a"), config.get("pixel_split", "no")
    if not isinstance(unit, str) or unit not in UNITS or not isinstance(method, str) or method not in METHODS:
        raise InputError("invalid_imaging_settings", "只支持指定的 Q/2θ 输出单位和像素分割方式。")
    radial_range = interval(config, "radial_range", low=0, high=180 if unit == "two_theta_deg" else 1000)
    azimuth_range = interval(config, "azimuth_range", low=-180, high=180)
    polarization = None if config.get("polarization_factor") is None else number(config, "polarization_factor", low=-1, high=1)
    solid_angle = config.get("solid_angle", True)
    if not isinstance(solid_angle, bool):
        raise InputError("invalid_imaging_settings", "solid_angle 须为布尔值。")
    sample_norm = number(config, "normalization_factor", 1, low=1e-12, high=1e12)
    background_norm = number(config, "background_normalization_factor", 1, low=1e-12, high=1e12)
    scale = number(config, "background_scale", 1, low=0, high=1e6)
    integrate_options = {
        "npt": npt, "unit": UNITS[unit], "method": METHODS[method], "mask": mask,
        "radial_range": radial_range, "azimuth_range": azimuth_range,
        "polarization_factor": polarization, "correctSolidAngle": solid_angle, "error_model": "poisson",
    }

    def integrate_frame(source, normalization):
        # Pillow may yield an immutable buffer; pyFAI's Cython preprocessor needs writable native memory.
        pixels = np.require(source.data, dtype=source.data.dtype.newbyteorder("="), requirements=("C", "W"))
        return ai.integrate1d_ng(pixels, normalization_factor=normalization, **integrate_options)

    try:
        sample_curve = integrate_frame(frame, sample_norm)
        bg_curve = integrate_frame(background, background_norm) if background else None
    except (TypeError, ValueError, RuntimeError, OverflowError) as exc:
        raise InputError("integration_failed", "方位积分失败，请核对几何、数据和积分区间。") from exc
    keep = (sample_curve.count > 0) & np.isfinite(sample_curve.intensity) & np.isfinite(sample_curve.sigma)
    if bg_curve is not None:
        if not np.array_equal(sample_curve.radial, bg_curve.radial):
            raise InputError("background_geometry_mismatch", "样品与背景的积分网格无法对齐。")
        keep &= (bg_curve.count > 0) & np.isfinite(bg_curve.intensity) & np.isfinite(bg_curve.sigma)
    if np.count_nonzero(keep) < 3:
        raise InputError("empty_integration", "该积分区间没有足够的有效图像覆盖。")

    axis = sample_curve.radial[keep]
    # Trim only the outside of the aperture. Internal missing bins cannot be
    # treated as a continuous measured interval when passed to PDF reduction.
    observed = np.flatnonzero(keep)
    breaks = np.flatnonzero(np.diff(observed) > 1)
    internal_gaps = [{"first_missing": float(sample_curve.radial[observed[i]+1]),
                      "last_missing": float(sample_curve.radial[observed[i+1]-1]),
                      "bins": int(observed[i+1]-observed[i]-1)} for i in breaks]
    gap_bins = sum(x["bins"] for x in internal_gaps)
    sample_rows = np.column_stack((axis, sample_curve.intensity[keep], sample_curve.sigma[keep]))
    background_rows = np.column_stack((axis, bg_curve.intensity[keep], bg_curve.sigma[keep])) if background else None
    corrected = None
    if background_rows is not None:
        corrected = np.column_stack((axis, sample_rows[:, 1] - scale * background_rows[:, 1],
                                     np.hypot(sample_rows[:, 2], scale * background_rows[:, 2])))
    warnings = ["不确定度为泊松计数模型估计，不含归约、背景比例与几何系统误差。"]
    warnings.extend(measurement_warnings(priors, exposure))
    try:
        pixels = np.require(frame.data, dtype=frame.data.dtype.newbyteorder("="), requirements=("C","W"))
        scatter = azimuth_scatter(ai, pixels, sample_norm, integrate_options)
    except (TypeError, ValueError, RuntimeError, OverflowError, AttributeError) as exc:
        scatter = {"unavailable": type(exc).__name__}
        warnings.append("当前积分方法未能返回扇区强度差异，请核对探测器覆盖。")
    if background:
        warnings.append("样品与背景调用同一几何和掩膜，须按采集记录确认它们来自匹配的测量条件。")
    if gap_bins:
        warnings.insert(0, f"实测轴内部有 {len(internal_gaps)} 段缺口（{gap_bins} 点）。仅保留实测值，已暂停连续归约。请调整积分范围、点数或掩膜。")
    if np.count_nonzero(~keep) > gap_bins:
        warnings.append("积分两端未覆盖的点已去除，请核对实际范围。")
    return {
        "preview": preview_image(frame.data, mask), "geometry": geometry, "poni_text": as_poni(geometry),
        "curves": {"sample": sample_rows.tolist(), "background": background_rows.tolist() if background else None,
                   "corrected": corrected.tolist() if background else None},
        "settings": {"unit": unit, "npt": npt, "radial_range": radial_range, "azimuth_range": azimuth_range,
                     "solid_angle": solid_angle, "polarization_factor": polarization, "pixel_split": method,
                     "normalization_factor": sample_norm, "background_normalization_factor": background_norm,
                     "background_scale": scale, "mask_sha256": mask_hash, "mask_recipe": mask_recipe,
                     "geometry_check": priors, "exposure": exposure, "internal_gap_bins": gap_bins,
                     "image_sha256": sample_hash, "background_sha256": background_hash},
        "summary": {**frame_summary(frame), "background": frame_summary(background) if background else None,
                    "masked_pixels": int(np.count_nonzero(mask)), "valid_bins": int(np.count_nonzero(keep)),
                    "effective_pixel_counts": sample_curve.count[keep].tolist(),
                    "sample_sector_scatter": scatter,
                    "internal_gap_bins": gap_bins, "internal_gaps": internal_gaps, "reduction_ready": not gap_bins,
                    "excluded_bins": int(np.count_nonzero(~keep)), "actual_axis_range": [float(axis[0]), float(axis[-1])],
                    "maximum_axis_step": float(np.max(np.diff(axis))), "pyfai_version": version("pyFAI")},
        "warnings": warnings,
    }
