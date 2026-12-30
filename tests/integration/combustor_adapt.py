# SPDX-License-Identifier: Apache-2.0
"""Regrid a reacting channel after an engineering-input restart (CPU AMReX)."""
import argparse
import csv
import json
import re
from pathlib import Path
import shutil
import subprocess

from combustor import inputs


def table(path):
    with path.open(newline="") as data:
        return list(csv.DictReader(data))


def check_corrections(trace, rows):
    # Only fully rebuilt fluxes may reach the stage ledger. Count inner
    # passes separately from the nonlinear evaluations in pressure.csv.
    pattern = r"AMR pressure_coupling stage=(\d+) full=(\d+) inner=(\d+) accepted=(\d+)"
    counts = [tuple(map(int, m)) for m in re.findall(pattern, trace)]
    assert len(counts) == 3 * len(rows)
    for i, row in enumerate(rows):
        initial, first, last = counts[3*i:3*i+3]
        assert initial == (0, 1, 0, 1)
        for s, (stage, full, inner, accepted) in enumerate((first, last), start=1):
            assert stage == s and full >= 1 and inner >= 1 and accepted
        assert int(row["updates"]) == sum(first[1:3] + last[1:3])
        assert max(float(row[k]) for k in
                   ("conserved_relative", "velocity_over_sound", "eos_relative")) <= 2.e-12
        assert float(row["cg_true_relative"]) <= 1.e-9


def check_pdf(live, resumed, mixed_exit=False):
    samples = table(live / "pdf.csv")
    assert len(samples) == 8 and samples[4:] == table(resumed / "pdf.csv")
    for key in ("pdf_projection.csv", "pdf_remap.csv"):
        expected = [x for x in table(live / key) if int(x["step"]) > 4]
        if key == "pdf_remap.csv" and not expected and not (resumed / key).exists():
            # This file is created only by an actual topology change.
            revision = next(x["revision"] for x in table(live / "regrid.csv") if x["step"] == "4")
            assert all(x["revision"] == revision for x in table(resumed / "regrid.csv"))
        else:
            assert expected == table(resumed / key)
    assert any(int(x["cross_level"]) > 0 and int(x["continued"]) > 0 for x in samples)
    assert any(float(x["mixed_kg"]) < float(x["forced_kg"]) for x in samples)
    assert all(float(x["root_error"]) < 1e-11 for x in samples)
    if not mixed_exit:
        assert all(int(x["unresolved"]) == 0 for x in samples)


def check_opening(live, trace, thermal=False):
    # Each group is one accepted GKC step in this zero-retry test.
    stages = [dict(item.split("=") for item in line.split()[2:])
              for line in trace.splitlines() if line.startswith("AMR pdf_opening ")]
    # The reacting two-temperature outlet intentionally includes a
    # non-real TCR branch. These cells must be counted as IEM fallback.
    fallback = [dict(item.split("=") for item in line.split()[2:])
                for line in trace.splitlines() if line.startswith("AMR pdf_fallback ")]
    expected = [(8, 16)] if thermal else [(7, 8), (8, 8)]
    assert [(int(f["step"]), int(f["negative"])) for f in fallback] == expected
    assert all(int(f[key]) == 0 for f in fallback
               for key in ("opposite", "inadmissible", "fold", "other"))
    assert [int(r["unresolved"]) for r in table(live / "pdf.csv")] == [
        dict(expected).get(step, 0) for step in range(1, 9)]
    at_exit = [r for r in table(live / "ports.csv") if r["face"] == "x+"]
    assert len(at_exit) == 8 and len(stages) == 3 * len(at_exit)
    at_inlet = [r for r in table(live / "ports.csv") if r["face"] == "x-"]
    assert len(at_inlet) == len(at_exit)
    for j, row in enumerate(at_inlet):
        assert row["step"] == at_exit[j]["step"]
        for stage in stages[3*j:3*j+3]:
            assert abs(float(stage["supply_kg_s"]) / float(row["in_kg_s"]) - 1.) < 1.e-11
    if thermal:
        carried = [dict(item.split("=") for item in line.split()[2:])
                   for line in trace.splitlines() if line.startswith("AMR thermal_opening ")]
        assert [int(g["stage"]) for g in carried] == [0, 1, 2] * len(at_exit)
        # Absolute contributions on leaf ports. Inflow and return flow
        # have no reserve. Count only the interior donor once in rho E.
        assert max(float(g["carried_abs_W"]) for g in carried) > 1.e-5
        assert all(0. <= float(g["error_abs_W"]) < 1.e-12 for g in carried)
    w = 1. / (2. * 2.**.5)
    for j, row in enumerate(at_exit):
        group = stages[3*j:3*j+3]
        assert [int(g["stage"]) for g in group] == [0, 1, 2]
        for rate, key in (("out_kg_s", "out_kg_s"), ("exterior_kg_s", "in_kg_s")):
            total = sum(b * float(g[rate]) for b, g in zip((w, w, 1.-2.*w), group))
            assert total > 0. and abs(total / float(row[key]) - 1.) < 1.e-11
    # The departing cold premix carries the initial +/- hydrogen spread.
    # The external air and the mass inlet carry zero deviations.
    hydrogen = 4.032 / (4.032 + 31.998 + 3.76*28.014)
    spread = float(stages[0]["sample_tv_kg_s"]) / float(stages[0]["out_kg_s"])
    assert abs(spread / (.01 * hydrogen) - 1.) < 1.e-9


def mist(deck, tab=False):
    # The first regrid refines 24--26 mm across the injection point.
    deck["spray"] = dict(
        grid="amr", evaporation="abramzon_sirignano", seed=42,
        liquid=dict(vapor="H2O", density_kg_m3=990., heat_capacity_j_kg_k=4180.,
                    tension_n_m=.07, viscosity_pa_s=.00055, reference_k=320.,
                    latent_j_kg=2.4e6, saturation_pa=10500., temperature_range_k=[300.,450.]),
        maximum_local_parcels=128, max_cfl=.45,
        injectors=[dict(id=7, origin_m=[.025987, .00125, .00125], axis=[1., 0., 0.],
                        cone_half_angle_rad=0., speed_m_per_s=30., mass_flow_rate_kg_per_s=8.e-6,
                        represented_mass_per_parcel_kg=5.e-13, droplet_diameter_m=8.e-6,
                        temperature_k=320.)])
    if tab:
        deck["spray"].update(breakup="tab", maximum_local_segments=8192)
        nozzle = deck["spray"]["injectors"][0]
        nozzle.update(origin_m=[.0256, .00125, .00125], speed_m_per_s=790.)


def check_drops(live, resumed, tab=False):
    history = table(live / "spray.csv")
    assert history[20:] == table(resumed / "spray.csv")
    mass = [r for r in history if r["quantity"] == "density"]
    assert len(mass) == 8 and int(mass[3]["fine"]) == 0
    assert int(mass[4]["fine"]) == int(mass[4]["parcels"]) > 0
    assert 0 < int(mass[-1]["fine"]) < int(mass[-1]["parcels"])
    assert int(mass[-1]["migrations"]) and float(mass[-1]["to_gas"]) > 0
    if tab:
        rows = [r for rank in range(2) for r in table(live / f"drops8_{rank}.csv")]
        assert len({(r["id_high"], r["id_low"]) for r in rows}) == len(rows)
        daughters = [r for r in rows if int(r["generation"]) == 1]
        assert len(daughters) == 2 * int(mass[-1]["split"]) > 0
        # Children have left the protected strip. They retain the age of
        # their parent, including the fraction of the step after breakup.
        start = [0.] + [float(r["time_s"]) for r in mass[:-1]]
        for child in daughters:
            assert int(child["level"]) == 0 and float(child["x_m"]) >= .026
            assert abs(float(child["deformation"])) > 1.e-15
            born = float(mass[-1]["time_s"]) - float(child["age_s"])
            assert min(abs(t - born) for t in start) < 1.e-18
    for r in history:
        tol = 1.e-15 if r["quantity"] == "energy" else 1.e-20
        assert abs(float(r["total_error"])) < tol
    for name in ("drops", "feeds"):
        for rank in range(2):
            path = f"{name}8_{rank}.csv"
            assert table(live / path) == table(resumed / path)


def run(exe, work, mechanism, launcher, solver="density", pdf=False, thermal=False,
        spray=False, tab=False, pasr=False, hybrid=False, band=False, isentropic=False, nested=False):
    work.mkdir(exist_ok=False)
    shutil.copyfile(mechanism, work / "hydrogen.yaml")
    deck = inputs(solver, "hydrogen.yaml")
    if solver == "pressure":
        deck["pressure"] = dict(time_integrator="gkc")
        if hybrid:
            deck["pressure"]["flux"] = "hybrid"
        deck["run"]["diagnostics_interval"] = 1
    deck["mesh"] = dict(cells=[32, 4, 4], length_m=[.032, .004, .004])
    deck["initial_regions"] = [dict(lo_m=[.016, 0, 0], hi_m=[.020, .004, .004],
                                    stream="air", temperature_k=1000.)]
    if pdf or pasr:
        deck["initial_regions"][0]["hi_m"] = [.020, .002, .003]
        deck["turbulence"] = dict(model="vreman")
    if pasr:
        deck["chemistry"] = dict(model="pasr_algebraic_v1", c_z=1.)
    if pdf:
        deck["pdf"] = dict(fields=4, model="reactant_root_v1", seed=476,
                           fuel="H2", oxidizer="O2", c_phi="dynamic", pair_spread=.01,
                           initial_branch="lower", weak_kg_m3_s=1.e-12)
    deck["run"].update(steps=8, max_dt=8.e-8, restart_interval=4, output_interval=4)
    # Overlapping boxes form one upstream strip. A separate strip must
    # survive regrids downstream without refining the whole interval.
    adapt = dict(interval=1, hold=0, refine=.004, coarsen=.002, species_scale={"OH": 2.e-5})
    if band:
        # Whole-plane metering is emitted as a named inlet patch. Match
        # the initial mixture mass flux, including the two transverse widths.
        mw = (2*2.016 + 31.998 + 3.76*28.014)/6.76
        feed = 101325.*mw*12.*.004**2/(8314.46261815324*1450.)
        deck["boundaries"]["x-"]["state"] = dict(
            stream="premix", temperature_k=1450., direction=[1., 0., 0.],
            mass_flow_rate_kg_per_s=feed)
        deck["pressure"]["resolve_frequency_hz"] = 250000.
        if nested:
            deck["pressure"]["coupling"] = "nested"
        deck["run"]["max_dt"] = 2.e-7
        adapt["interval"] = 2
        if pdf:
            # The same outlet pressure induces backflow on the hot half
            # and outflow on the colder, higher-impedance half.
            deck["boundaries"]["x+"]["backflow"]["pressure_pa"] = 103525.
            if isentropic:
                deck["boundaries"]["x+"]["response"] = "isentropic"
            deck["initial_regions"].append(dict(lo_m=[.030, 0, 0], hi_m=[.032, .002, .004],
                                                stream="premix", temperature_k=750.))
    strips = [(2, 4), (3, 6), (30, 32)]
    deck["amr"] = dict(block_cells=4, adapt=adapt,
                       fine=[dict(lo_m=[lo/1000, 0, 0], hi_m=[hi/1000, .004, .004], keep=True)
                             for lo, hi in strips])
    if spray:
        mist(deck, tab)
    if thermal:
        deck["amr"]["thermal_moment"] = True
    (work / "setup.json").write_text(json.dumps(deck))

    def launch(name, *args):
        with (work / (name + ".log")).open("w") as log:
            subprocess.run([launcher, "-n", "2", str(exe), *args], cwd=work,
                           check=True, stdout=log, stderr=subprocess.STDOUT)

    launch("direct", "start", "setup.json", "--case", solver,
           *(["--trace-stages"] if band and (pdf or nested) else []))
    prepared = json.loads((work / solver / "supersonic.json").read_text())
    if solver == "pressure":
        assert prepared["solver"] == "pressure" and prepared["time_integrator"] == "gkc"
        assert prepared.get("pressure_flux") == deck["pressure"].get("flux")
        assert prepared.get("pressure_coupling") == deck["pressure"].get("coupling")
    if pasr:
        assert prepared["chemistry"]["model"] == "pasr_algebraic_v1"
        assert prepared["chemistry"]["c_z"] == 1.
    else:
        assert prepared["chemistry"]["model"] == "constant_volume"
    native = prepared["amr"]
    assert native["adapt"] == adapt
    assert native.get("pdf") == deck.get("pdf")
    assert native.get("thermal_moment", False) == thermal
    assert native["fine"] == [dict(lower=[a, 0, 0], upper=[b, 4, 4], keep=True)
                              for a, b in strips]
    # At start each parent has eight children. Don't pay twice for the overlap.
    assert "fine_cells=768 " in (work / "direct.log").read_text()
    live = work / (solver + "-out")
    resumed = work / "continued"
    launch("resume", "run", solver, "--restart", f"{solver}-out/Restart/s4",
           "--output", "continued", "--steps", "4", "--max-dt", str(deck["run"]["max_dt"]),
           "--output-interval", "4", "--restart-interval", "4",
           *(["--diagnostics-interval", "1"] if solver == "pressure" else []))
    if spray:
        check_drops(live, resumed, tab)
    if pdf:
        check_pdf(live, resumed, band)
    if pasr:
        chemical = table(live / "chemistry.csv")
        assert len(chemical) == 8 and chemical[4:] == table(resumed / "chemistry.csv")
        assert all(0 < float(c["reacting_mass_kg"]) < float(c["sampled_mass_kg"])
                   and float(c["max_element_error"]) < 1.e-12 for c in chemical)
        assert any(float(c["heat_estimate_J"]) != float(c["complete_heat_estimate_J"])
                   for c in chemical)
        assert "eddy_viscosity_Pa_s" in (live / "plt8/Header").read_text()
    if solver == "pressure":
        full = table(live / "pressure.csv")
        assert len(full) == 8 and full[4:] == table(resumed / "pressure.csv")
        if nested:
            check_corrections((work / "direct.log").read_text(), full)
        assert all(float(row["eos_relative"]) <= 2.e-12 for row in full)
        if band:
            assert max(float(row["peak_cfl"]) for row in full) > 1.
            assert all(int(row["halvings"]) == 0 for row in full)
            metered = [r for r in table(live / "ports.csv") if r["face"] == "x-"]
            assert len(metered) == len(full)
            assert all(int(r["patch"]) == 1 and abs(float(r["in_kg_s"])/feed - 1.) < 1.e-12
                       for r in metered)
            if pdf:
                check_opening(live, (work / "direct.log").read_text(), thermal)
        if thermal and pdf:
            # At regrid the unused material trace alternated between feasible
            # and infeasible, changing the upwind energy flux every sweep.
            assert all(int(row["halvings"]) == 0 for row in full[4:])
        assert all(abs(float(row["error"])) < 1.e-15 for row in table(live / "balance.csv"))
        assert sum(int(row["active_half_steps"]) for row in table(live / "chemistry.csv")) > 0
    first = table(live / "regrid.csv")
    second = table(resumed / "regrid.csv")
    interval = adapt["interval"]
    assert [int(r["step"]) for r in first] == list(range(0, 9, interval))
    assert [int(r["step"]) for r in second] == list(range(4 + interval, 9, interval))
    # The resolved inlet changes coverage at step 2. Other cases must
    # still change it after restart.
    assert len({r["coverage"] for r in (first if band else first[4:])}) > 1
    for a, b in zip(first[4//interval + 1:], second):
        for key in ("time_s", "coverage", "blocks", "revision"):
            assert a[key] == b[key], (key, a[key], b[key])
    for folder in (live, resumed):
        assert (folder / "plt8/Hundun").is_file()
        assert (folder / "Restart/s8/manifest").is_file()
        boxes = (folder / "Restart/s8/State_1_H").read_text().split("FabOnDisk:")[0]
        present = set()
        for a, b in re.findall(r"\(\(([\d,]+)\) \(([\d,]+)\) \(0,0,0\)\)", boxes):
            lo, hi = (list(map(int, values.split(","))) for values in (a, b))
            for x in range(lo[0], hi[0] + 1):
                for y in range(lo[1], hi[1] + 1):
                    for z in range(lo[2], hi[2] + 1):
                        assert (x, y, z) not in present
                        present.add((x, y, z))
        assert all((x, y, z) in present for a, b in strips for x in range(2*a, 2*b)
                   for y in range(8) for z in range(8))
        assert len(present) < 32*4*4*8
    states = sorted((live / "Restart/s8").glob("State_*_D_*"))
    assert states and any(p.name.startswith("State_1_") for p in states)
    for state in states:
        assert state.read_bytes() == (resumed / "Restart/s8" / state.name).read_bytes()
    print("matched", len(states), "AMReX state files across regrid and restart")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("mechanism", type=Path)
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--solver", choices=("pressure", "density"), default="density")
    parser.add_argument("--nested", action="store_true", help="reuse the last complete transport in pressure corrections")
    parser.add_argument("--band", action="store_true", help="use a metered inlet and a pressure frequency target")
    parser.add_argument("--isentropic", action="store_true", help="use the fixed static outlet in the PDF opening check")
    parser.add_argument("--hybrid", action="store_true", help="blend physical interior wave fluxes")
    parser.add_argument("--pasr", action="store_true", help="include LES and the PaSR reactor")
    parser.add_argument("--pdf", action="store_true", help="include LES and four dynamic TCR samples")
    parser.add_argument("--thermal", action="store_true", help="transport signed thermal energy")
    parser.add_argument("--spray", action="store_true", help="test point spray through a regrid")
    parser.add_argument("--tab", action="store_true", help="include TAB breakup of the spray")
    args = parser.parse_args()
    if args.tab:
        args.spray = True
    if args.band and (args.solver != "pressure" or not (args.pasr or args.pdf) or
                      args.hybrid or args.spray):
        parser.error("--band in this test uses pressure with --pasr or --pdf")
    if args.nested and not (args.band and args.pasr):
        parser.error("--nested in this test requires --band --pasr")
    if args.isentropic and not (args.band and args.pdf and args.thermal):
        parser.error("--isentropic in this test requires --band --pdf --thermal")
    if args.hybrid and args.solver != "pressure":
        parser.error("--hybrid requires --solver pressure")
    if args.pasr and (args.thermal or args.pdf):
        parser.error("--pasr requires a single temperature without --pdf")
    if args.spray and not (args.pdf or args.pasr):
        parser.error("--spray in this test requires --pdf or --pasr")
    run(args.exe.resolve(), args.work.resolve(), args.mechanism.resolve(), args.launcher,
        args.solver, args.pdf, args.thermal, args.spray, args.tab, args.pasr, args.hybrid, args.band,
        args.isentropic, args.nested)
