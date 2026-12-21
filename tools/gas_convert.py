# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

"""Strict, one-time CHEMKIN import for the generated gas path."""
import argparse
import json
from pathlib import Path
import tempfile

import cantera as ct
from cantera import ck2yaml

from gas_cache import digest
from gas_codegen import generate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reactions", type=Path)
    parser.add_argument("--thermo", type=Path)
    parser.add_argument("--transport", type=Path)
    parser.add_argument("--phase", required=True)
    parser.add_argument("--out", required=True, type=Path, help="new directory for the validated phase")
    args = parser.parse_args()
    sources = {key: path for key, path in vars(args).items()
               if key in ("reactions", "thermo", "transport") and path}
    hashes = {k: digest(v.read_bytes()) for k, v in sources.items()}
    if args.out.exists():
        raise FileExistsError(args.out)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        folder = Path(tmp) / "converted"
        folder.mkdir()
        yaml = folder / "mechanism.yaml"
        ck2yaml.convert(str(args.reactions), thermo_file=str(args.thermo) if args.thermo else None,
                        transport_file=str(args.transport) if args.transport else None,
                        phase_name=args.phase, out_name=str(yaml), quiet=True, permissive=False)
        gas = ct.Solution(str(yaml), args.phase)
        generate(gas)  # Reject unsupported pressure laws, reaction orders and thermodynamics.
        if any(digest(v.read_bytes()) != hashes[k] for k, v in sources.items()):
            raise ValueError("input changed during conversion")
        report = {"cantera": ct.__version__, "phase": gas.name, "species": gas.species_names,
                  "sources": {k: {"file": v.name, "sha256": hashes[k]} for k, v in sources.items()},
                  "mechanism_sha256": digest(yaml.read_bytes()),
                  "reactions": [{"equation": r.equation, "orders": r.orders, "type": r.reaction_type,
                                 "duplicate": r.duplicate} for r in gas.reactions()]}
        (folder / "source.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        folder.rename(args.out)
    print(args.out / yaml.name)


if __name__ == "__main__":
    main()
