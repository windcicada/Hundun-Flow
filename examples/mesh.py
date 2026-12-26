# SPDX-License-Identifier: Apache-2.0
"""Reconstruct the LES grids from static coordinates, masks and interface lists."""
import hashlib
import json
import re
from itertools import repeat

import numpy as np


def lines(path):
    with path.open(encoding="ascii") as stream:
        for row in stream:
            yield row.strip()


def partition(source, target):
    """The same transfer shape is shared by many pairs of MPI ranks."""
    rows = lines(source / "partition.txt")
    templates = [next(rows).split() for _ in range(int(next(rows)))]
    with (target / "config").open("x", encoding="ascii") as stream:
        for row in rows:
            if not row.startswith("links "):
                print(row, file=stream)
                continue
            for _ in range(int(row.split()[1])):
                src, dst, idx = next(rows).split()
                t = templates[int(idx)]
                print(*t[:2], src, "->", dst, ":", *t[2:8], "->", *t[8:], file=stream)


def expand(row):
    for item in row.split():
        n, mark, value = item.partition("*")
        if mark:
            yield from repeat(value, int(n))
        else:
            yield n


def vertices(source, blocks):
    shapes = {i: (k, j, l) for _, _, coords, _ in blocks for k, j, l, i in coords}
    arrays = []
    for chunk in sorted(source.glob("v[0-9][0-9][0-9].txt")):
        for row in lines(chunk):
            ref, order, text = row.split(maxsplit=2)
            # In v*.txt a bare *N denotes N zero differences. The differences
            # are signed integers in the bit representation of binary32.
            text = re.sub(r"\*(\d+)", lambda m: "0 " * int(m[1]), text)
            shape = shapes[len(arrays)]
            a = np.fromstring(text, dtype=np.int32, sep=" ").reshape(shape)
            if order != "-":
                for axis in reversed(order):
                    np.cumsum(a, axis=int(axis), dtype=np.int32, out=a)
            # Adjacent sectors can share an oriented coordinate template.
            # Add the stored residual even when sectors look symmetric.
            if ref != "-":
                base, swap, flip, sign = map(int, ref.split(","))
                b = arrays[base]
                if swap:
                    b = b.transpose(1, 0, 2)
                if flip & 1:
                    b = b[::-1]
                if flip & 2:
                    b = b[:, ::-1]
                a += (b if sign == 1 else -b).view(np.int32)
            arrays.append(a.view(np.float32))
    if len(shapes) != len(arrays):
        raise ValueError("incomplete grid")
    return arrays


def curve(source, target, ranks):
    blocks = [json.loads(row) for row in lines(source / "blocks.txt")]
    if len(blocks) != ranks:
        raise ValueError("wrong block count")
    axes = vertices(source, blocks)
    markers = [list(expand(row)) for row in lines(source / "faces.txt")]
    sides = ["NORTH", "SOUTH", "EAST", "WEST", "RIGHT", "LEFT"]
    for rank, (dims, scale, coords, faces) in enumerate(blocks):
        with (target / f"grid_vv.{rank:03}").open("x", encoding="ascii") as stream:
            print("geometry file for domain:", rank, file=stream)
            print(*dims, file=stream)
            print(*scale, file=stream)
            shape = tuple(n + 1 for n in reversed(dims))
            for k, j, i, idx in coords:
                # Orthogonal sectors may use the same sequence along different axes.
                y = np.broadcast_to(axes[idx].reshape(k, j, i), shape)
                # Nine significant digits preserve the float32 coordinates.
                np.savetxt(stream, y.reshape(-1, shape[-1]), fmt="%.9g")
            count = 0
            for side, idx in zip(sides, faces):
                print(side, file=stream)
                print(" ".join(markers[idx]), file=stream)
                count += len(markers[idx])
            # Legacy neutral grid metadata. The inlet law is in the deck.
            stream.write("0 0 0\n" * (count + 1))


def immersed(source, target, ranks):
    target.mkdir()
    axes = (source / "axes.txt").read_text(encoding="ascii")
    (target / "axes.dat").write_bytes(axes.encode("ascii"))
    grid = tuple(map(int, axes.split()[3:6]))
    sha = hashlib.sha256(axes.encode("ascii")).hexdigest()
    with (target / "mesh_identity.txt").open("x", encoding="ascii") as f:
        print("COAST_RUNTIME_MESH_IDENTITY 1", file=f)
        print("mesh_source runtime_conformal", file=f)
        print("decomp_role generated_compatibility_bridge", file=f)
        print("ranks", ranks, file=f)
        print("grid", *grid, file=f)
        print("partition_alignment strict_aligned", file=f)
        print("nonmatching_interfaces false", file=f)
        print("marker_mode retained_authoritative_runtime_marker", file=f)
        print("axes_sha256", sha, file=f)
    for name in ["block", "patch_labels", "opening_labels", "cad_face_labels"]:
        rows = list(lines(source / (name + ".txt")))
        if len(rows) != ranks:
            raise ValueError("missing immersed blocks")
        for rank, row in enumerate(rows):
            path = target / f"{name}_{rank:03}.dat"
            with path.open("x", encoding="ascii") as stream:
                print("COAST_RUNTIME_" + name.upper(), " ".join(expand(row)), file=stream)


def write(folder, output, ranks, ibm):
    source = folder / "grid"
    target = output / "Decomp"
    target.mkdir()
    partition(source, target)
    if ibm:
        immersed(source, output / "runtime_mesh", ranks)
    else:
        curve(source, target, ranks)
