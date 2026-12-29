# SPDX-License-Identifier: Apache-2.0
"""Build a binary gas support and sparse fine-wall mask without sampling at centers.

The input is a physical SI mesh spec plus either the finest byte marker or
COAST partitions with local Cartesian face tables. Only cells completely
contained in a single input phase can be inherited from the support.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np


def axes(root):
    names = sorted(root.glob("local_axes_*.dat"))
    if not names:
        raise ValueError("missing local_axes files")
    seen = set()
    for path in names:
        suffix = path.stem.removeprefix("local_axes_")
        fields = path.read_text(encoding="ascii").split()
        if not suffix.isdigit() or fields[:3] != ["COAST_RUNTIME_LOCAL_AXES", "1", "rank"]:
            raise ValueError(f"unsupported axes file {path}")
        rank = int(suffix)
        if rank in seen or int(fields[3]) != rank or fields[4] != "grid":
            raise ValueError(f"rank mismatch {path}")
        seen.add(rank)
        dims = tuple(map(int, fields[5:8]))
        cur, faces = 8, []
        for label, n in zip("xyz", dims):
            if n <= 0 or fields[cur] != label or int(fields[cur+1]) != n+1:
                raise ValueError(f"invalid local size {path}")
            a = np.array(fields[cur+2:cur+3+n], dtype=float)
            if len(a) != n+1 or not np.isfinite(a).all() or not (np.diff(a) > 0).all():
                raise ValueError(f"invalid face coordinates {path}")
            faces.append(a)
            cur += n+3
        if cur != len(fields):
            raise ValueError(f"unexpected axes payload {path}")
        block = root / ("block_" + suffix + ".dat")
        with block.open(encoding="ascii") as stream:
            if (stream.readline().strip() != "COAST_RUNTIME_BLOCK 1" or
                    stream.readline().split() != ["rank", str(rank)]):
                raise ValueError(f"block rank mismatch {block}")
            dims_line = stream.readline().split()
            shape = tuple(d + 2 for d in dims)
            if dims_line[:1] != ["dims"] or tuple(map(int, dims_line[1:])) != shape:
                raise ValueError(f"expected one halo {block}")
            # Global indices may be partition-local in a repartitioned mesh.
            if stream.readline().split()[:1] != ["global"] or (
                    stream.readline().split() != ["marker", str(math.prod(shape))]):
                raise ValueError(f"bad marker header {block}")
            data = np.fromstring(stream.read(), sep=" ", dtype=np.int32)
        a = data.reshape(shape[::-1])[1:-1, 1:-1, 1:-1]
        if a.min() < 0 or a.max() > 1:
            raise ValueError(f"interior is not a binary phase mask {block}")
        yield faces, a.astype("u1")


def align(mesh, ratio, blocks):
    n = np.array(mesh["cells"])
    origin = np.array(mesh.get("origin_m", [0., 0., 0.]), dtype=float)
    length = np.array(mesh["length_m"], dtype=float)
    if (n.shape != (3,) or n.dtype.kind not in "iu" or n.min() < 3 or
            math.prod(n.tolist()) > 64 * 1024**2 or ratio not in (2, 4) or
            origin.shape != n.shape or length.shape != n.shape or
            not np.isfinite([origin, length]).all() or length.min() <= 0.):
        raise ValueError("expected a uniform three-dimensional base grid and ratio 2 or 4")
    step = length/(n*ratio)
    mapped = []
    for faces, a in blocks:
        coords = []
        for lo, dx, count, v in zip(origin, step, n, faces):
            q = (v-lo)/dx
            k = np.rint(q).astype(np.int64)
            if (np.abs(q-k).max() > 1.e-8 or k[0] < 0 or k[-1] > count*ratio or
                    np.any(np.diff(k) <= 0)):
                raise ValueError("an original face is not on the requested fine lattice")
            coords.append(k)
        mapped.append((coords, a))
    return tuple(map(int, n)), mapped


def slab(blocks, nx, ny, lo, hi):
    result = np.full((hi-lo, ny, nx), 2, dtype="u1")
    for (x, y, z), a in blocks:
        left, right = max(lo, z[0]), min(hi, z[-1])
        if left >= right:
            continue
        iz = np.searchsorted(z, np.arange(left, right), side="right") - 1
        dst = result[left-lo:right-lo, y[0]:y[-1], x[0]:x[-1]]
        if dst.min() != 2:
            raise ValueError("overlapping source blocks")
        dst[:] = np.repeat(np.repeat(a[iz], np.diff(y), 1), np.diff(x), 2)
    if result.max() > 1:
        raise ValueError("gap in the input mesh")
    return result


def convert(mesh, ratio, target, *, runtime=None, marker=None):
    if (runtime is None) == (marker is None):
        raise ValueError("choose one source")
    (nx, ny, nz), blocks = align(mesh, ratio, axes(runtime) if runtime else ())
    r = ratio
    if marker:
        if marker.stat().st_size != nx*ny*nz*r**3:
            raise ValueError("unexpected finest marker size")
        array = np.memmap(marker, dtype="u1", mode="r", shape=(nz*r, ny*r, nx*r))
    # Keep only the support and a small number of fine planes in memory.
    support = np.empty((nz, ny, nx), dtype="u1")
    records, gas, mixed = [], 0, 0
    block = max(1, 16 * 1024**2 // (nx*ny*r**3))
    for low in range(0, nz, block):
        high = min(nz, low+block)
        a = (array[low*r:high*r] if marker else
             slab(blocks, nx*r, ny*r, low*r, high*r))
        if a.max() > 1:
            raise ValueError("expected a binary mask with fluid=1 and solid=0")
        bits = a.reshape(-1, r, ny, r, nx, r).transpose(0, 2, 4, 1, 3, 5)
        counts = bits.sum(axis=(3, 4, 5), dtype="u1")
        gas += int(counts.sum())
        support[low:high] = counts > 0
        k, j, i = np.where((counts > 0) & (counts < r**3))
        if not len(i):
            continue
        if any(ind.min() == 0 or ind.max() == count-1 for ind, count in
               ((i, nx), (j, ny), (k+low, nz))):
            raise ValueError("a physical boundary needs a finer base grid")
        data = bits[k, j, i].reshape(-1, r**3)
        words = np.packbits(data, axis=1, bitorder="little").view("u1" if r == 2 else "<u8")
        mixed += len(i)
        records.extend(f"{x} {y} {z} {int(w):016x}\n"
                       for x, y, z, w in zip(i, j, k+low, words.flat))
    if gas == 0 or gas == nx*ny*nz*r**3:
        raise ValueError("the mask has no gas or no solid")
    files = {"fluid.d": support.tobytes()}
    spec = {"type": "no_slip", "file": "fluid.d"}
    if mixed:
        header = f"HUNDUN_SUBCELLS 1 {nx} {ny} {nz} {r} {mixed}\n"
        files["subcells.d"] = (header+"".join(records)).encode("ascii")
        if len(files["subcells.d"]) > 64 * 1024**2:
            raise ValueError("sparse geometry exceeds solver input limit")
        spec["subcells"] = "subcells.d"
    report = dict(mesh=mesh, obstacles=spec, input_blocks=len(blocks), ratio=r,
                  support_cells=int(support.sum()), mixed_parents=mixed, wet_children=gas,
                  fluid_volume_m3=math.prod(mesh["length_m"])*gas/(nx*ny*nz*r**3),
                  sha256={key: hashlib.sha256(buf).hexdigest() for key, buf in files.items()})
    target.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        (target / name).write_bytes(data)
    (target / "geometry.json").write_text(json.dumps(report, indent=2)+"\n", encoding="ascii")
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("setup", type=Path, help="combustor JSON with cells, length_m and optional origin_m")
    p.add_argument("target", type=Path, help="new geometry directory")
    p.add_argument("--ratio", type=int, choices=(2, 4), default=2)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--marker", type=Path, help="x-fastest finest binary mask, one byte per cell")
    source.add_argument("--runtime", type=Path, help="COAST runtime_mesh directory, local axes and blocks")
    args = p.parse_args()
    config = json.loads(args.setup.read_text(encoding="utf-8-sig"))
    summary = convert(config["mesh"], args.ratio, args.target,
                      runtime=args.runtime, marker=args.marker)
    print(json.dumps(summary))
