"""Content-addressed detector sources for a durable sequence job."""
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import NamedTemporaryFile

from .common import InputError

ROOT=Path(__file__).resolve().parent.parent
STORE=Path(os.environ.get("PDFAPP_SEQUENCE_HOME", ROOT / ".runtime/sequence")) / "images"
SUFFIXES={"tif","tiff","edf","h5","hdf5","nxs","npy"}


def store_blob(stream, length, suffix):
    if suffix not in SUFFIXES or not 0 < length <= 128*1024**2:
        raise InputError("invalid_image_upload","每个 TIFF、EDF、HDF5 或 NPY 文件需在 128 MiB 以内。")
    STORE.mkdir(parents=True,mode=0o700,exist_ok=True)
    seen=sha256()
    with NamedTemporaryFile(dir=STORE,delete=False) as output:
        tmp=Path(output.name)
        try:
            remaining=length
            while remaining:
                part=stream.read(min(remaining,1024**2))
                if not part:
                    raise InputError("truncated_image","探测器文件上传中断。")
                seen.update(part)
                output.write(part)
                remaining-=len(part)
            output.flush()
            os.fsync(output.fileno())
            token=f"{seen.hexdigest()}.{suffix}"
            os.replace(tmp,STORE/token)
            return {"asset":token,"sha256":seen.hexdigest(),"bytes":length}
        finally:
            tmp.unlink(missing_ok=True)


def asset(token,verify=False):
    if not isinstance(token,str) or not re.fullmatch(r"[a-f0-9]{64}\.(?:tiff?|edf|h5|hdf5|nxs|npy)",token):
        raise InputError("missing_image","二维文件缺失，请按帧表重新上传原图、本底和掩膜。")
    p=STORE/token
    if not p.is_file():
        raise InputError("missing_image","服务器上没有该输入文件，请按帧表上传原件。")
    if verify:
        h=sha256()
        with p.open("rb") as stream:
            for data in iter(lambda:stream.read(1024**2),b""):
                h.update(data)
        if h.hexdigest()!=token.split(".")[0]:
            raise InputError("invalid_image_hash","已保存的二维文件未通过哈希核对。")
    return p


def integrate_frame(recipe,frame):
    cfg=dict(recipe["integrations"][frame["geometry"]])
    cfg.update({k:frame[k] for k in ("hdf5_dataset","frame_index","background_frame_index","background_hdf5_dataset") if frame.get(k) is not None})
    cfg["unit"]="q_inv_a"
    cfg["background_scale"]=1
    assets=recipe["image_inputs"]
    job={"config":cfg,"image":str(asset(assets[frame["file"]],True)),
         "background":str(asset(assets[frame["background"]],True))}
    if frame.get("mask"):
        job["mask"]=str(asset(assets[frame["mask"]],True))
    exe=os.environ.get("PDFAPP_IMAGING_PYTHON", ROOT/".runtime/m2-imaging-env/bin/python")
    proc=subprocess.run([str(exe),"-m","pdfapp.worker","integrate"],cwd=ROOT,input=json.dumps(job).encode(),capture_output=True,timeout=240)
    if proc.returncode:
        raise InputError("integrate_frame","二维积分引擎未返回有效曲线。")
    answer=json.loads(proc.stdout)
    if "error" in answer:
        raise InputError(**answer["error"])
    result=answer["result"]
    result.pop("preview",None)
    result["settings"]["background_geometry_basis"]=cfg["background_geometry_basis"]
    return result
