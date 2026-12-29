# SPDX-License-Identifier: Apache-2.0
"""Explicit rectangular joins between conformal, logically structured blocks."""
from dataclasses import dataclass
from itertools import permutations, product

import numpy as np

SIDES = ("i-", "i+", "j-", "j+", "k-", "k+")


@dataclass
class Panel:
    rank: int
    side: int
    shape: tuple
    bounds: dict
    nodes: np.ndarray

    @property
    def normal(self):
        return self.side // 2

    @property
    def winding(self):
        # Increasing tangential axes give -j on an i,k panel.
        return (-1 if self.normal == 1 else 1) * (1 if self.side % 2 else -1)


def take_panel(rank, spec, xyz, tags):
    """Claim the requested faces once. Windows use owned cell indices."""
    side = SIDES.index(spec["side"])
    axis, high = divmod(side, 2)
    shape = tuple(n-1 for n in xyz.shape[:3])
    axes = [d for d in range(3) if d != axis]
    n, m = (shape[d] for d in axes)
    w = spec.get("window", [0, 0, n, m])
    if (not isinstance(w, list) or len(w) != 4 or any(type(i) is not int for i in w)
            or not (0 <= w[0] < w[2] <= n and 0 <= w[1] < w[3] <= m)):
        raise ValueError(f"invalid interface window on block {rank} {SIDES[side]}")
    if shape[axis] < 2:
        raise ValueError(f"block {rank} needs two donor layers on {SIDES[side]}")
    patch = tags[side][w[0]:w[2], w[1]:w[3]]
    if np.any(patch):
        raise ValueError(f"interface overlaps a marked or already claimed face on block {rank}")
    patch[:] = -100
    bounds = {a: (w[i], w[i+2]) for i, a in enumerate(axes)}
    index = tuple(slice(bounds[d][0], bounds[d][1]+1) if d != axis
                  else (-1 if high else 0) for d in range(3))
    # Do not retain a reference to the volume of a finished partition.
    return Panel(rank, side, shape, bounds, xyz[index].copy())


def orientation(a, b):
    """Return a signed mapping of all three logical axes of a onto b."""
    source, target = list(a.bounds), list(b.bounds)
    found = []
    for order in permutations((0, 1)):
        nodes = b.nodes.transpose(*order, 2)
        if nodes.shape != a.nodes.shape:
            continue
        for sign in product((1, -1), repeat=2):
            if not np.array_equal(a.nodes, nodes[::sign[0], ::sign[1]]):
                continue
            determinant = (1 if order[0] == 0 else -1) * sign[0] * sign[1]
            if a.winding * determinant != -b.winding:
                raise ValueError("joined panels must have opposing outward winding")
            perm = {a.normal: b.normal}
            reverse = {}
            for i, axis in enumerate(source):
                perm[axis] = target[order[i]]
                reverse[axis] = sign[i] < 0
            found.append((perm, reverse))
    if len(found) != 1:
        raise ValueError(f"need one exact vertex match for {a.rank}/{SIDES[a.side]} "
                         f"and {b.rank}/{SIDES[b.side]}, found {len(found)}")
    return found[0]


def transfers(a, b, depth):
    """Encode recv bounds in sender order, splitting unsupported permutations."""
    perm, reverse = orientation(a, b)
    # The original reader accepts ijk and an ikj swap when j or k
    # has extent one. For other turns, keep each common axis as one
    # run and split only the moving axes. No interpolation or renumbering.
    swap = perm[0] == 0 and perm[1] == 2 and a.normal in (1, 2)
    label = "ikj" if swap else "ijk"
    spans = []
    for axis in range(3):
        other = perm[axis]
        if axis == a.normal:
            spans.append([(a.shape[axis]+1-h if a.side % 2 else 2+h,
                           b.shape[other]+2+h if b.side % 2 else 1-h, 0, 1)
                          for h in range(depth)])
            continue
        start, end = a.bounds[axis]
        lo, hi = b.bounds[other]
        src = start+2
        dst, stride = (hi+1, -1) if reverse[axis] else (lo+2, 1)
        if axis == other or swap:
            spans.append([(src, dst, end-start-1, stride)])
        else:
            spans.append([(src+t, dst+t*stride, 0, 1) for t in range(end-start)])
    for row in product(*spans):
        send, receive = [], [None]*6
        for axis, (src, dst, length, sign) in enumerate(row):
            send.extend((src, src+length))
            d = axis if swap else perm[axis]
            receive[2*d:2*d+2] = [dst, dst+sign*length]
        yield send, receive, label


def write_config(path, shapes, pairs):
    counts = []
    with path.open("x", encoding="ascii", newline="\n") as out:
        for depth in (1, 2):
            print(f"Globals: {len(shapes)} : **** **** **** 0 {depth} 1", file=out)
            for rank, shape in enumerate(shapes):
                print("Domains:", rank, ":", *(v for n in shape for v in (2, n+1)), file=out)
            count = 0
            for left, right in pairs:
                for a, b in ((left, right), (right, left)):
                    for src, dst, label in transfers(a, b, depth):
                        print("Updates: 1", a.rank, "->", b.rank, ":", *src, "->", *dst, label, file=out)
                        count += 1
            print("Done:", file=out)
            counts.append(count)
    return counts
