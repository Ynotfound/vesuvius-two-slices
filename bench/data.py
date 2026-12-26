"""Input for the Scroll 1 experiment. No automatic downloads or extraction."""
import hashlib
from pathlib import Path
import re
from zipfile import ZipFile

from twoslices.storage import decode_nrrd

SHA256 = "729e4f54f637b8930b28c9c8c7673969c66160dceeb52dafafe6d5355f161b8a"
PATTERN = re.compile(r"instance-labels-harmonized/([0-9]{5}_[0-9]{5}_[0-9]{5})/\1_(volume|mask)\.nrrd")


def partition(name):
    z = int(name.split("_")[0])
    if z >= 10000:
        return "dev"
    if z >= 7000:
        return "val"
    return "test"


def digest(path):
    sha = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


class Archive:
    def __init__(self, path):
        self.path = Path(path)
        if digest(path) != SHA256:
            raise ValueError("This benchmark expects the published Scroll 1 archive identified in the protocol")
        self.members = {}
        with ZipFile(path) as source:
            for info in source.infolist():
                match = PATTERN.fullmatch(info.filename)
                if not match:
                    continue
                cube, kind = match.groups()
                record = self.members.setdefault(cube, {})
                if kind in record or info.file_size > 64 * 1024 * 1024:
                    raise ValueError("Unexpected NRRD member")
                record[kind] = info.filename
        if len(self.members) != 80 or any(len(x) != 2 for x in self.members.values()):
            raise ValueError("Expected 80 pairs of cubes")

    def cubes(self, split):
        return sorted(k for k in self.members if partition(k) == split)

    def read(self, cube):
        with ZipFile(self.path) as source:
            pair = [decode_nrrd(source.read(self.members[cube][k]), cube=True)
                    for k in ("volume", "mask")]
        if any(x.shape != (256, 256, 256) for x in pair):
            raise ValueError("Expected a pair of 256-cubed arrays")
        return pair
