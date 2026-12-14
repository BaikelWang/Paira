"""Bound a detector upload before handing server-owned paths to an isolated worker."""

import cgi
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryFile

from .common import InputError

MAX_MULTIPART = 128 * 1024 * 1024


def receive_images(stream, headers, size, folder):
    with TemporaryFile() as body:
        remaining = size
        while remaining:
            chunk = stream.read(min(remaining, 1024 * 1024))
            if not chunk:
                raise InputError("short_upload", "文件上传不完整。")
            body.write(chunk)
            remaining -= len(chunk)
        body.seek(0)
        try:
            fields = cgi.FieldStorage(fp=body, headers=headers, environ={"REQUEST_METHOD":"POST",
                "CONTENT_TYPE":headers["Content-Type"], "CONTENT_LENGTH":str(size)}, limit=size,
                max_num_fields=4, keep_blank_values=True)
        except (TypeError, ValueError) as exc:
            raise InputError("invalid_upload", "上传表单无法读取。") from exc
        parts = fields.list or []
        keys = [p.name for p in parts]
        if (len(keys)!=len(set(keys)) or "image" not in keys or "config" not in keys or
                set(keys)-{"image","config","mask","background"}):
            raise InputError("invalid_upload", "请上传图像和参数，可另附掩膜及背景各一份。")
        part = fields["config"]
        if part.filename or not isinstance(part.value,str) or len(part.value)>262144:
            raise InputError("invalid_settings", "二维参数应为不超过 256 KiB 的 JSON 文本。")
        try:
            config = json.loads(part.value)
        except (ValueError, RecursionError) as exc:
            raise InputError("invalid_settings", "二维参数 JSON 无法读取。") from exc
        if not isinstance(config,dict):
            raise InputError("invalid_settings", "二维参数应为 JSON 对象。")
        request = {"config":config}
        files = {}
        for key in keys:
            if key == "config":
                continue
            part = fields[key]
            if not part.filename or not part.file:
                raise InputError("missing_image", "未收到有效的探测器文件。")
            name = Path(part.filename.replace("\\","/")).name
            ext = Path(name).suffix.lower()
            if ext not in {".tif",".tiff",".edf",".h5",".hdf",".hdf5",".nxs",".nx5",".msk",".npy"}:
                raise InputError("image_extension", "请使用支持的 TIFF、EDF、HDF5/NeXus 或掩膜扩展名。")
            target = folder / (key + ext)
            digest = sha256()
            with target.open("xb") as out:
                while chunk := part.file.read(1024*1024):
                    out.write(chunk)
                    digest.update(chunk)
            if not target.stat().st_size:
                raise InputError("empty_file", "上传文件为空。")
            request[key] = str(target)
            files[key] = {"name":name, "bytes":target.stat().st_size, "sha256":digest.hexdigest()}
    return request, files
