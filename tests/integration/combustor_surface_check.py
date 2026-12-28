# SPDX-License-Identifier: Apache-2.0
"""Compare two fresh preparations of one gas inlet, with volume vs. surface tags.

Usage: combustor_surface_check.py SURFACE_SETUP_JSON VOLUME_CASE SURFACE_CASE
The second preparation must use the same physical data and volume geometry.
"""
import hashlib
import json
from pathlib import Path
import sys


def digest(p):
    token = hashlib.sha256()
    with p.open("rb") as stream:
        for part in iter(lambda: stream.read(1 << 20), b""):
            token.update(part)
    return token.hexdigest()


def check(setup, reference, case):
    def read(path):
        return json.loads(path.read_text(encoding="utf-8-sig"))

    doc = read(setup)
    imported = read(case / "source_mesh.json")
    old = read(reference / "source_mesh.json")
    records = imported.pop("inlet_surfaces")
    surfaces = {k: b["zones"] for k, b in doc["boundaries"].items()
                if "surface_file" in b.get("zones", {})}
    assert surfaces and records.keys() == surfaces.keys()
    for side, item in surfaces.items():
        assert records[side]["sha256"] == digest(setup.parent / item["surface_file"])
        assert records[side]["cell_field"] == item["cell_field"]
    # The volume may no longer carry the inlet array. The generated grid,
    # initial inventory, all individual ports and both native decks must agree.
    def original(data):
        if "cartesian" in data:
            return data["cartesian"].pop("source_sha256")
        return data.pop("sha256")

    assert original(imported) == digest(setup.parent / doc["mesh"]["file"])
    original(old)
    assert old == imported
    names = {p.name for p in reference.iterdir() if p.is_file()}
    assert names == {p.name for p in case.iterdir() if p.is_file()}
    for name in names - {"source_mesh.json"}:
        assert digest(reference / name) == digest(case / name), name
    print(doc["solver"], "inlet surfaces", len(records), "identical files", len(names)-1)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    check(*map(Path, sys.argv[1:]))
