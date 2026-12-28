# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

"""Convert a linked COAST input JSON to a structured Hundun SI case.

Physical arrays and paths are left in place. Keep both inputs in the same
case directory. No implicit chemistry or mesh conversion is performed.
"""
import argparse
import json
from pathlib import Path


def distinct(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"repeated input key {key}")
        result[key] = value
    return result


def convert(source):
    data = dict(source)
    if data.pop("format") != "coast-jl4-iem":
        raise ValueError("expected a linked case JSON")
    values = dict(data.pop("input"))

    def take(keys):
        return {name: values.pop(name) for name in keys.split()}

    result = {
        "schema_version": 1, "units": "SI",
        "mesh": {"kind": "partitioned", **take("load_bal geodir")},
        "flow": take("compressible rhoair rhojet visco pressure sigma length"),
        "solver": {"coupling": "coast", **take("itnum")},
        "boundaries": {"data_file": "boundary_conditions.d"},
        "time": take("lstep tlast texec cflmin cflmax cfl_ok"),
        "turbulence": take("sgs_viscosity dyn_restart_stress cs0"),
        "thermophysics": take("fuel mechanism co2_content h2_content chemkin_format"),
        "reaction": take("burn solver pdf fields noise_reduction species_output "
                         "radiate ignite mixing cd_mode cd"),
        "restart": take("resdir statdir form read_restart write_restart restart_regrid_replace_mesh "
                        "stepsave stepplot turbstat turbread statistics_start_step reserved nskip "
                        "read_pdf write_pdf read_heat_release_rate phase_averaging "
                        "restart_phase_averaging frequency start_time"),
        "schemes": take(" ".join(f"{v}_cycles {v}_tol" for v in ("u","v","w","dp","z","h","pdf"))),
    }
    if "variant" in values:
        result["reaction"]["variant"] = values.pop("variant")
    if values or set(data) & result.keys():
        raise ValueError("unmapped or ambiguous input keys")
    result.update(data)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.input.resolve().parent != args.output.resolve().parent:
        parser.error("output must be beside the input to preserve resource paths")
    converted = convert(json.loads(args.input.read_text(encoding="utf-8"), object_pairs_hook=distinct))
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(converted, stream, indent=2, allow_nan=False)
        stream.write("\n")
