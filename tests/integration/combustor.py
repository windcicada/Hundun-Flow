# SPDX-License-Identifier: Apache-2.0
"""One open three-dimensional flame deck, two native discretizations."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess


def inputs(solver, name):
    mix = dict(stream="premix", pressure_pa=101325., temperature_k=1450.,
               velocity_m_s=[12., 0., 0.])
    air = dict(stream="air", pressure_pa=101325., temperature_k=750.,
               velocity_m_s=[-2., 0., 0.])
    return dict(
        units="SI", solver=solver,
        mechanism=dict(file=name, phase="ohmech", closure="N2"),
        mesh=dict(cells=[8, 4, 4], length_m=[.008, .004, .004]),
        streams=dict(
            premix=dict(basis="mole", composition=dict(H2=2., O2=1., N2=3.76),
                        combustibles=["H2"]),
            air=dict(basis="mass", composition=dict(O2=23.2, N2=76.8))),
        initial=mix,
        boundaries={"x-": dict(type="inlet", state=mix),
                    "x+": dict(type="pressure_outlet", backflow=air),
                    **{side: dict(type="periodic") for side in ["y-", "y+", "z-", "z+"]}},
        transport=dict(model="mixture", species_diffusion="constant_schmidt",
                       molecular_schmidt=.71, turbulent_schmidt=.9),
        run=dict(output="../" + solver + "-out", steps=2, max_dt=1.e-7,
                 restart_interval=1, output_interval=1))


def prepare(exe, work, deck):
    name = deck["solver"]
    path = work / (name + ".json")
    path.write_text(json.dumps(deck))
    target = work / name
    subprocess.run([exe, "prepare", path, "--output", target], check=True)
    return target


def check(exe, work, mechanism, *, mixture_averaged=False, cold_wall=False):
    work.mkdir(exist_ok=False)
    shutil.copyfile(mechanism, work / "hydrogen.yaml")
    source = inputs("pressure", "hydrogen.yaml")
    source.pop("solver")
    source["run"]["output"] = {"pressure": "../pressure-out", "density": "../density-out"}
    source["initial_regions"] = [dict(lo_m=[.003, .001, .001], hi_m=[.005, .003, .003],
                                      stream="air", temperature_k=1650.)]
    source["chemistry"] = dict(relative_tolerance=1.e-10, absolute_tolerance=1.e-16,
                               maximum_internal_steps=8000)
    if mixture_averaged:
        source["transport"] = dict(model="mixture", species_diffusion="mixture_averaged",
                                   turbulent_schmidt=.9)
    if cold_wall:
        # The 1450 K feed gives a negative reflected T at this cold wall.
        # The reservoir is at rest. Only supplied inlet velocities must point in.
        source["boundaries"]["x+"]["backflow"].pop("velocity_m_s")
        source["boundaries"]["y-"] = dict(type="no_slip", temperature_k=550.)
        source["boundaries"]["y+"] = dict(type="no_slip")
        source["run"]["diagnostics_interval"] = 1
    setup = work / "setup.json"
    setup.write_text(json.dumps(source))
    for solver, output in source["run"]["output"].items():
        target = work / solver
        subprocess.run([exe, "prepare", setup, "--output", target, "--solver", solver], check=True)
        assert json.loads((target / "run.json").read_text())["output"] == output
        manifest = json.loads((target / "material.json").read_text())
        names = manifest["species"]
        assert manifest["chemistry_solver"] == source["chemistry"]
        assert manifest["transport"] == "mixture"
        expected_transport = ({"model": "mixture_averaged"} if mixture_averaged else
                              {"model": "constant_schmidt", "molecular_schmidt": .71})
        assert manifest["species_diffusion"] == expected_transport
        zone, = manifest["initial_regions"]
        assert zone["lower"] == [3, 1, 1] and zone["upper"] == [5, 3, 3]
        assert math.isclose(zone["fluid_volume_m3"], 8.e-9, rel_tol=1.e-6)
        state = manifest["startup"]
        added = (zone["density_kg_m3"] - state["density_kg_m3"]) * zone["fluid_volume_m3"]
        assert math.isclose(state["gas_mass_kg"], state["density_kg_m3"] * state["fluid_volume_m3"]
                            + added, rel_tol=1.e-12)
        assert len(names) == 10 and names[-1] == "N2"
        assert manifest["grid"]["cells"] == source["mesh"]["cells"]
        species = manifest["visit"]["mass_fractions"]
        assert species["N2"] == (None if solver == "pressure" else "Y_N2")
        assert species["H2"] == ("H2" if solver == "pressure" else "Y_H2")
        weights = dict(zip(names, manifest["molecular_weights_kg_kmol"]))
        demand = dict(zip(names, manifest["oxygen_demand_kmol_atoms_kg"]))
        assert demand["N2"] == 0.
        assert math.isclose(demand["H2"] * weights["H2"], 1., rel_tol=1e-14)
        assert math.isclose(demand["O2"] * weights["O2"], -2., rel_tol=1e-14)
        fuel = 2 * weights["H2"]
        expected = fuel / (fuel + weights["O2"] + 3.76 * weights["N2"])
        assert math.isclose(manifest["streams"]["premix"]["H2"], expected, rel_tol=1e-14)
        assert math.isclose(manifest["streams"]["air"]["O2"], .232, rel_tol=1e-14)
        assert manifest["mechanism_sha256"] == hashlib.sha256(mechanism.read_bytes()).hexdigest()
        if solver == "pressure":
            case = json.loads((target / "case.json").read_text())
            assert case["time"]["scheme"] == "cn_be"
            assert case["reaction"]["chemistry_solver"] == source["chemistry"]
            marker = "species_diffusion mixture_averaged"
            assert (marker in (target / "thermophysics.d").read_text()) == mixture_averaged
            if not mixture_averaged:
                assert all(q["molecular_schmidt"] == .71 and q["turbulent_schmidt"] == .9
                           for q in case["transported_scalars"])
            run = json.loads((target / "run.json").read_text())
            initial = dict(zip(names[:-1], run["initial_state"][5:]))
            record, = run["initial_regions"]
            assert record[:7] == [3, 1, 1, 5, 3, 3, 1650.]
            hot = dict(zip(names[:-1], record[7:]))
            inlet = {v["stable_name"]: v["value"] for v in case["boundaries"]["x_min"]["scalars"]}
            air = {v["stable_name"]: v["backflow_value"] for v in case["boundaries"]["x_max"]["scalars"]}
        else:
            case = json.loads((target / "supersonic.json").read_text())
            assert case["transport"] == ({"model": "mixture"} if mixture_averaged else
                                         {"model": "mixture", "schmidt": .71})
            control = case["chemistry"]
            assert [control[key] for key in ("rtol", "atol", "max_steps")] == [1.e-10, 1.e-16, 8000]
            initial = case["initial"]["mass_fractions"]
            record, = case["regions"]
            assert record["state"]["temperature_k"] == 1650.
            hot = record["state"]["mass_fractions"]
            inlet = case["boundaries"]["x-"]["state"]["mass_fractions"]
            air = case["boundaries"]["x+"]["state"]["mass_fractions"]
        v = (case["boundaries"]["x_max"]["backflow_velocity"] if solver == "pressure"
             else case["boundaries"]["x+"]["state"]["velocity_m_s"])
        assert v == ([0., 0., 0.] if cold_wall else [-2., 0., 0.])
        if cold_wall:
            for side in ("y-", "y+"):
                assert manifest["boundaries"][side] == source["boundaries"][side]
            faces = case["boundaries"]
            if solver == "pressure":
                assert faces["y_min"]["thermal_kind"] == "isothermal_wall"
                assert faces["y_min"]["temperature"] == 550.
                assert faces["y_max"]["thermal_kind"] == "adiabatic_wall"
            else:
                assert all(faces[k] == source["boundaries"][k] for k in ("y-", "y+"))
        assert hot == air
        assert initial == inlet
        assert math.isclose(inlet["H2"], expected, rel_tol=1e-14)
        assert math.isclose(air["O2"], .232, rel_tol=1e-14)
        print("PREPARED", solver, names, expected, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--mixture-averaged", action="store_true")
    parser.add_argument("--cold-wall", action="store_true")
    args = parser.parse_args()
    check(args.exe.resolve(), args.work.resolve(), args.mechanism.resolve(),
          mixture_averaged=args.mixture_averaged, cold_wall=args.cold_wall)
