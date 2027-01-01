# SPDX-License-Identifier: Apache-2.0
"""Report prepared SI combustor inputs before launching MPI. No VTK or Cantera needed."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

if __package__:
    from .combustor_record import check_inputs, digest, inlet_fuels
else:
    from combustor_record import check_inputs, digest, inlet_fuels


def opening_groups(meta, side, face):
    """Aggregate disjoint physical openings, never adding a side total to its windows."""
    patches = [p for p in meta.get("inlet_patches", []) if p["side"] == side and not p.get("internal")]
    metered = "target_kg_s" in face
    field = "target_kg_s" if metered else "velocity_reference_in_kg_s"
    groups = defaultdict(list)
    for p in patches:
        groups[p.get("zone"), p["stream"]].append(p)
    if not patches or (not metered and face.get("background_active", True)):
        background = {k: face[k] - math.fsum(p[k] for p in patches)
                      for k in ("area_m2", field)}
        if background["area_m2"] > 0:
            groups[0, face["stream"]].append(background)
    rows = [dict(side=side, zone=z, stream=stream,
                 **{k: math.fsum(p[k] for p in members) for k in ("area_m2", field)})
            for (z, stream), members in groups.items()]
    for k in ("area_m2", field):
        if not math.isclose(math.fsum(p[k] for p in rows), face[k], rel_tol=1.e-10):
            raise ValueError(f"prepared inlet windows do not cover {side} {k}")
    return rows


def inspect(case):
    read = lambda name: json.loads((case / name).read_bytes())
    m = read("material.json")
    if check_inputs(case, m, ()) != "matched":
        raise ValueError(f"missing physical input receipt in {case}")
    # The field reader checks these when loading the actual arrays. Here no
    # result is required, so verify the same assets with streaming hashes.
    files = read("case_inputs.json")["files"]
    for key in ("mechanism.yaml", "axes.dat", "fluid.d"):
        if key in files and digest(case / key) != files[key]:
            raise ValueError(f"physical input changed: {key}")
    run = read("run.json")
    if m["grid"].get("type") == "grid_vv":
        chamber = m["grid"]
        # Early multiblock material records omitted LES. The verified
        # native deck is the input actually read by the solver.
        deck = read("supersonic.json")
        chamber["scheme"] = deck["scheme"]
        chamber["mask"] = next(name for name in ("cell_masks", "stl_z_mm", "all_fluid")
                               if name in deck["blocks"])
        if "internal_faces" in deck["blocks"]:
            chamber["internal_face_lists"] = len(deck["blocks"]["markers"])
        if "turbulence" in deck:
            m.setdefault("turbulence", deck["turbulence"])
        opening = [dict(zone=z["name"], **z) for z in m["boundaries"]["zones"]
                   if z["type"] == "inlet"]
    else:
        chamber, opening = cartesian(case, m, files)
    return report(case, m, run, chamber, opening)


def cartesian(case, m, files):
    grid = m["grid"]
    nx, ny, nz = grid["cells"]
    chamber = dict(cells=grid["cells"], fluid_cells=m.get("fluid", {}).get("cells", nx*ny*nz))
    if (case / "source_mesh.json").is_file():
        source = json.loads((case / "source_mesh.json").read_bytes())
        if source.get("material_sha256") != files["material.json"]:
            raise ValueError("source mesh report belongs to another preparation")
        if "cartesian" in source:
            info = source["cartesian"]
            if (info["errors"] or info["cells"] != chamber["cells"]
                    or info["fluid_cells"] != chamber["fluid_cells"]
                    or info["grid_sha256"] != digest(case / "computational.vti")):
                raise ValueError("embedded mesh differs from its accepted geometry report")
            for key in ("volume_m3", "openings", "boundary_groups"):
                if key in info:
                    chamber[key] = info[key]
            chamber["internal_area_m2"] = info["wall_facets"].get("wet_area_m2")
        if "inlet_labels" in source:
            chamber["internal_inlets"] = source["inlet_labels"]["zones"]
        if "wall_labels" in source:
            chamber["wall_zones"] = source["wall_labels"]["zones"]
    opening = []
    for side, boundary in m["boundaries"].items():
        if boundary["type"] == "inlet":
            opening.extend(opening_groups(m, side, boundary))
        elif "inlet_area_m2" in boundary:
            if not math.isclose(boundary["inlet_area_m2"] + boundary["wall_area_m2"],
                                boundary["area_m2"], rel_tol=1.e-10):
                raise ValueError(f"wall and feed area disagree at {side}")
            opening.extend(opening_groups(m, side, dict(boundary, area_m2=boundary["inlet_area_m2"])))
    internal = defaultdict(list)
    for p in m.get("inlet_patches", []):
        if p.get("internal"):
            internal[p["zone"], p["stream"]].append(p)
    for (zone, stream), members in internal.items():
        opening.append(dict(side="internal", zone=zone, stream=stream,
                            **{k: math.fsum(p[k] for p in members) for k in ("area_m2", "target_kg_s")}))
    return chamber, opening


def report(case, m, run, chamber, opening):
    result = dict(solver=m["solver"], directory=str(case), output=str((case / run["output"]).resolve()),
                  physical_files="matched", grid=chamber,
                  gas_inlet_fuels=inlet_fuels(m), inlet_groups=opening)
    for key in ("phase", "species", "closure", "mechanism_sha256", "transport", "species_diffusion",
                "reconstruction", "pressure", "turbulence", "chemistry", "chemistry_distribution", "chemistry_integrator", "reactor", "mixing", "chemistry_solver", "startup", "initial_field", "boundaries",
                "internal_walls", "spray", "premixes", "reaction_fuels"):
        if key in m:
            result[key] = m[key]
    return result


def display(info):
    g, start = info["grid"], info["startup"]
    print(info["directory"], info["solver"], "verified physical files, output", info["output"])
    print("  gas", info["phase"], len(info["species"]), "species, closure", info["closure"],
          "chemistry", info["chemistry"], "transport", info["transport"],
          "diffusion", info.get("species_diffusion", {}).get("model", "unspecified"),
          "turbulence", info.get("turbulence", {}).get("model", "none"))
    if g.get("type") == "grid_vv":
        print("  grid_vv partitions", g["partitions"], "scheme", g["scheme"],
              "reconstruction", info.get("reconstruction", "constant"), "mask", g["mask"], "active areas and gas inventory at startup")
        for p in info["inlet_groups"]:
            prescribed = (f"{p['target_kg_s']:.8g} kg/s" if "target_kg_s" in p else "state")
            print("  zone", p["zone"], p["stream"], "markers", p["markers"], prescribed)
        for wall in info["boundaries"].get("walls", []):
            print("  wall", wall["name"], "markers", wall["markers"], wall["type"],
                  f'{wall["temperature_k"]} K' if "temperature_k" in wall else "adiabatic")
        print("  gas inlet fuels", *info["gas_inlet_fuels"])
        if "spray" in info:
            s = info["spray"]
            print("  spray", s["injectors"], "injectors", s["vapor"], s["evaporation"],
                  s["breakup"], start["liquid_feed_kg_s"], "kg/s")
            if s.get("reversible"):
                print("  reversible transfer, positive into the gas")
        return
    print("  grid", *g["cells"], "fluid cells", g["fluid_cells"],
          f"V={start['fluid_volume_m3']:.7g} m3")
    if "volume_m3" in g:
        print(f"  gas volume change {g['volume_m3']['relative_error']:+.3%}")
        for side, data in g["openings"].items():
            print(f"  {side} opening area change {data['area_m2']['relative_error']:+.3%}",
                  "blocked links", data.get("blocked_links", "not recorded"))
        for k, row in g.get("boundary_groups", {}).get("regions", {}).items():
            if "inlet_zone" in row:
                code = f"internal inlet {row['inlet_zone']}"
            elif "wall_zone" in row:
                code = f"wall {row['wall_zone']}"
            else:
                code = row["side"]
            if "zone" in row:
                code += f" zone {row['zone']}"
            print(f"  group {k} -> {code} area change {row['area_m2']['relative_error']:+.3%}")
    for p in info["inlet_groups"]:
        field = "target_kg_s" if "target_kg_s" in p else "velocity_reference_in_kg_s"
        print(f"  {p['side']} zone {p['zone']} {p['stream']} {p['area_m2']:.7g} m2 {field}={p[field]:.8g}")
    for w in info.get("internal_walls", []):
        print(f"  wall {w['zone']} {w['temperature_k']} K {w['faces']} faces {w['area_m2']:.7g} m2")
    print("  gas inlet fuels", *info["gas_inlet_fuels"])
    if "spray" in info:
        s = info["spray"]
        print("  spray", s["injectors"], "injectors", s["vapor"], s["evaporation"])
    print("  before time integration (kg/s)",
          *(f"{k}={start[k+'_kg_s']:.8g}" for k in
            ("metered_in", "velocity_reference_in", "initial_outlet", "liquid_feed")))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", type=Path, help="directory made by hundun prepare")
    cli.add_argument("--json", action="store_true", help="emit a machine-readable summary")
    args = cli.parse_args()
    try:
        report = inspect(args.case)
        if args.json:
            print(json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2))
        else:
            display(report)
    except (KeyError, OSError, TypeError, ValueError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
