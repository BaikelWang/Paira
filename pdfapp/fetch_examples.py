"""Fetch and verify original upstream files in the local example cache."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from urllib.request import urlopen

from .examples import ASSETS, ROOT


def fetch(item):
    filename, (url, expected) = item
    path = ROOT / "example_cache" / filename
    if path.is_file() and sha256(path.read_bytes()).hexdigest() == expected:
        return filename, expected
    with urlopen(url, timeout=25) as stream:
        content = stream.read(2_000_000)
    actual = sha256(content).hexdigest()
    if actual != expected:
        raise ValueError(f"Upstream hash changed for {filename}: {actual}")
    path.write_bytes(content)
    path.chmod(0o600)
    return filename, actual


if __name__ == "__main__":
    (ROOT / "example_cache").mkdir(mode=0o700, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        for name, checksum in pool.map(fetch, ASSETS.items()):
            print(f"{checksum}  {name}")
