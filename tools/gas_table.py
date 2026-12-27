# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

"""Prepare the native CUDA ideal-gas image in phase order (no JIT or KinetiX).

The loader matches the mechanism digest, phase and ordered names against those
of the state provider. The packed little-endian layout is device_gas_detail.hpp.
"""
import hashlib
from pathlib import Path
import struct

import gas_codegen


def encode(gas, digest):
    import cantera as ct

    if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
        raise ValueError("expected a lower-case mechanism SHA256")
    index, species, terms, reactions, scatter, grouped = gas_codegen.tables(gas)
    names = [digest, gas.name, *index]
    if any(not s or "\0" in s for s in names):
        raise ValueError("invalid phase or species name")

    image = bytearray(struct.pack("<8s4i2d", b"HFGAS001", len(species), len(reactions),
                                  len(terms), len(scatter), ct.gas_constant, gas.reference_pressure))
    for weight, mid, low, high in species:
        image.extend(struct.pack("<16d", weight, mid, *low, *high))
    kinds = ("plain", "third", "lindemann", "troe")
    for kind, rev, forward, sf, reverse, sr, net, bath, default, high, low, troe in reactions:
        image.extend(struct.pack("<12i11d", kinds.index(kind), rev, sf, sr, *forward, *reverse,
                                 *net, *bath, default, *high, *(low or (0.,) * 3),
                                 *troe, *([0.] * (4 - len(troe)))))
    for i, factor in terms:
        image.extend(struct.pack("<i4xd", i, factor))
    ranges = []
    first = 0
    for entries in grouped:
        for i, factor in entries:
            image.extend(struct.pack("<i4xd", i, factor))
        ranges.append((first, first + len(entries)))
        first += len(entries)
    if first != len(scatter):
        raise ValueError("inconsistent species reduction table")
    for span in ranges:
        image.extend(struct.pack("<2i", *span))
    image.extend(("\0".join(names) + "\0").encode("utf-8"))
    return bytes(image)


def main():
    import argparse
    import cantera as ct

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("phase")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    path = args.mechanism.resolve(strict=True)
    gas = ct.Solution(str(path), args.phase)
    data = encode(gas, hashlib.sha256(path.read_bytes()).hexdigest())
    with args.output.open("xb") as file:
        file.write(data)


if __name__ == "__main__":
    main()
