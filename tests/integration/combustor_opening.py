# SPDX-License-Identifier: Apache-2.0
"""Two subcell inlet/outlet obstructions with unchanged open areas and cell mask."""
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from combustor_embed import embed


def prism(xy, lo, hi):
    points = [(x, y, z) for z in (lo, hi) for x, y in xy]
    n = len(xy)
    for i in range(n):
        j = (i+1) % n
        yield [points[i], points[j], points[j+n]]
        yield [points[i], points[j+n], points[i+n]]
    for j in range(1, n-1):
        yield [points[0], points[j+1], points[j]]
        yield [points[n], points[j+n], points[j+1+n]]


def check(root):
    # Millimetres. The two cap coordinates are not binary32 values.
    faces = list(prism([(.1, 1), (8.1, 1), (8.1, 9), (.1, 9)], 0, 8))
    for x in (.35, 7.85):
        # Clockwise solid crosses four normal links, at z = 2.5 ... 5.5.
        faces.extend(prism([(x-.15, 1.05), (x, 1.62), (x+.15, 1.05)], 2.1, 5.9))
    path = root / "duct.stl"
    with path.open("wb") as f:
        f.write(struct.pack("<80sI", b"duct", len(faces)))
        for face in faces:
            f.write(struct.pack("<12fH", 0, 0, 0, *np.ravel(face), 0))
    config = dict(cells=[8, 10, 8], bounds_m=[[.0001, .0081], [0., .01], [0., .008]],
                  max_volume_error=.005, max_open_area_error=.005)
    spec = dict(file=path.name, length_unit="mm", cartesian=config)
    ports = {"x-": "inlet", "x+": "pressure_outlet"}
    case = {"boundaries": {a+b: dict(type=ports.get(a+b, "wall")) for a in "xyz" for b in "-+"}}
    report = embed(path, spec, case, root / "duct.vti")
    assert report["fluid_cells"] == 512
    assert len(report["errors"]) == 2
    for side in ports:
        opening = report["openings"][side]
        assert opening["blocked_links"] == 4 and opening["mismatched_cells"] == 0
        assert any(s.startswith(side) for s in report["errors"])


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        check(Path(work))
