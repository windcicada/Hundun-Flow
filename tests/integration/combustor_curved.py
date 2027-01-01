# SPDX-License-Identifier: Apache-2.0
"""Three conforming, warped blocks with a split join and a four-face port.

Indices start at zero. A face key is (rank, i, j, k, side) for the owner
cell, with side ordered -i, +i, -j, +j, -k, +k. Coordinates are in metres.
"""

from collections import Counter, defaultdict
import json
from math import fsum, sqrt
from pathlib import Path
import sys


H = 2.0 ** -12
SHAPES = ((4, 3, 7), (4, 3, 2), (4, 2, 3))
ZONES = ("ZoneIM", "ZoneIP", "ZoneJM", "ZoneJP", "ZoneKM", "ZoneKP")


def _indices(shape):
    for k in range(shape[2]):
        for j in range(shape[1]):
            for i in range(shape[0]):
                yield i, j, k


def _logical(rank, i, j, k):
    # B rotates its local j,k axes to -K,+J. C starts above the gap.
    return ((i, j, k), (i, k - 2, 3 - j), (i, j - 2, k + 4))[rank]


def point(rank, i, j, k):
    """Physical vertex, or cell centre for half-integer local indices."""
    x, y, z = _logical(rank, i, j, k)
    return H * (x + z / 4), H * (y + x * z / 64), H * z


def corners(rank, i, j, k, side):
    """Four ordered physical points with outward winding."""
    axis, high = divmod(side, 2)
    base = [i, j, k]
    base[axis] += high
    a, b = (axis + 1) % 3, (axis + 2) % 3
    if not high:
        a, b = b, a
    ring = []
    for u, v in ((0, 0), (1, 0), (1, 1), (0, 1)):
        q = base.copy()
        q[a] += u
        q[b] += v
        ring.append(point(rank, *q))
    return tuple(ring)


def area_vector(rank, i, j, k, side):
    """Integrated outward normal, using analytic cofactors of the map."""
    axis, high = divmod(side, 2)
    x, _, z = _logical(rank, i + 0.5, j + 0.5, k + 0.5)
    # The +J cofactor is affine on its patch, the other two are constant.
    normals = ((1, 0, -0.25), (-z / 64, 1, z / 256 - x / 64), (0, 0, 1))
    direction = (1, -3, 2)[axis] if rank == 1 else axis + 1
    sign = 1 if high == (direction > 0) else -1
    return tuple(sign * H**2 * a for a in normals[abs(direction) - 1])


def connections():
    """Both directions of the 24 inter-block pairs, from index maps."""
    links = {}
    for i in range(4):
        for k in range(3):
            links[0, i, 0, k, 2] = (1, i, 2 - k, 1, 5)
            links[0, i, 0, k + 4, 2] = (2, i, 1, k, 3)
    return {**links, **{b: a for a, b in links.items()}}


def exterior():
    """Map the 178 unpaired physical faces to their integer zone labels."""
    zones = {}
    links = connections()
    for rank, shape in enumerate(SHAPES):
        for q in _indices(shape):
            for side in range(6):
                axis, high = divmod(side, 2)
                face = (rank, *q, side)
                if q[axis] != (shape[axis] - 1 if high else 0) or face in links:
                    continue
                if rank == 0 and axis == 1:
                    zones[face] = -7 if high else -5
                else:
                    zones[face] = 10 + 6 * rank + side
    return zones


def totals():
    """Exact counts and volume, plus sums of vector areas and their norms."""
    zones = exterior()
    vectors = defaultdict(list)
    for face, code in zones.items():
        vectors[code].append(area_vector(*face))
    return {
        "cells": 132,
        "volume_m3": 132 * H**3,
        "interfaces": 24,
        "exterior_faces": 178,
        "markers": dict(Counter(zones.values())),
        "area_m2": {c: fsum(sqrt(x*x + y*y + z*z) for x, y, z in v)
                    for c, v in vectors.items()},
        "area_vector_m2": {c: tuple(fsum(a) for a in zip(*v))
                           for c, v in vectors.items()},
    }


def generate(root):
    """Write three legacy ASCII STRUCTURED_GRID pieces, i varying fastest."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    zones = exterior()
    paths = []
    for rank, shape in enumerate(SHAPES):
        path = root / f"block{rank}.vtk"
        dims = tuple(n + 1 for n in shape)
        cells = list(_indices(shape))
        with path.open("w", encoding="ascii", newline="\n") as f:
            print("# vtk DataFile Version 3.0", file=f)
            print(f"Curved block {rank}, SI\nASCII\nDATASET STRUCTURED_GRID", file=f)
            print("DIMENSIONS", *dims, file=f)
            print("POINTS", dims[0] * dims[1] * dims[2], "double", file=f)
            for q in _indices(dims):
                print(*point(rank, *q), file=f)
            print("CELL_DATA", len(cells), file=f)
            print("SCALARS FluidMask unsigned_char 1\nLOOKUP_TABLE default", file=f)
            print(*([1] * len(cells)), file=f)
            for side, name in enumerate(ZONES):
                print("SCALARS", name, "int 1\nLOOKUP_TABLE default", file=f)
                print(*(zones.get((rank, *q, side), 0) for q in cells), file=f)
        paths.append(path)
    return tuple(paths)


def descriptor():
    return dict(length_unit="m", fluid_field="FluidMask",
                faces=dict(zip(("i-", "i+", "j-", "j+", "k-", "k+"), ZONES)),
                blocks=[dict(file=f"block{r}.vtk") for r in range(3)],
                interfaces=[
                    [dict(block=0, side="j-", window=[0, 0, 4, 3]), dict(block=1, side="k+")],
                    [dict(block=0, side="j-", window=[0, 4, 4, 7]), dict(block=2, side="j+")]])


def chamber(mechanism, reverse):
    """Use the GRI30 N2 caloric curve and O2 as a backflow tracer."""
    air = dict(basis="mass", composition={"O2": .23, "N2": .77})
    streams = dict(gas=dict(basis="mass", composition={"N2": 1.}))
    initial = dict(stream="gas", temperature_k=800., pressure_pa=101325., velocity_m_s=[0., 0., 0.])
    feed = dict(stream="gas", temperature_k=800., mass_flow_rate_kg_per_s=2.e-6, direction="normal")
    back = dict(stream="gas", pressure_pa=101175., temperature_k=800.)
    if reverse:
        streams["plenum"] = air
        back = dict(stream="plenum", pressure_pa=101475., temperature_k=500.)
    zones = [dict(name="inlet", type="inlet", markers=[-5], state=feed),
             dict(name="outlet", type="pressure_outlet", response="isentropic", markers=[-7], backflow=back)]
    return dict(units="SI", solver="density", mesh=dict(decomp="Decomp", cell_masks="Decomp"),
                mechanism=dict(file=str(mechanism.resolve()), phase="gri30", closure="N2"),
                initial=initial, streams=streams, boundaries=dict(remainder="slip", zones=zones),
                chemistry=dict(model="none"), transport=dict(model="inviscid"),
                run=dict(output="../result", steps=2, max_dt=1.e-8, diagnostics_interval=1,
                         restart_interval=1, output_interval=1))


def inspect(case, run, reverse=False):
    import csv
    from combustor_fields import inventory

    def rows(stem):
        with (run / (stem+".csv")).open() as f:
            return list(csv.DictReader(f))

    def check_points(indices, data):
        r = data["partition"]
        assert data["cell_shape"] == SHAPES[r]
        for q, pos in zip(zip(*indices), data["xyz_m"]):
            assert tuple(pos) == point(r, *(v+.5 for v in q))

    expected = totals()
    result = inventory(case, run, step=2, on_piece=check_points, ports_run=run)
    assert result["input_check"] == "matched" and result["cells"] == expected["cells"]
    assert result["volume_m3"] == expected["volume_m3"]
    ports = rows("ports")
    assert len(ports) == 6
    for port in ports:
        face = port["face"]
        if face == "walls":
            assert float(port["net_in_kg_s"]) == 0
            continue
        area = expected["area_m2"][-5 if face == "inlet" else -7]
        assert abs(float(port["area_m2"])-area) < 1.e-19
        if face == "inlet":
            assert abs(float(port["net_in_kg_s"])-2.e-6) < 1.e-18
        else:
            assert float(port["net_in_kg_s"]) * (1 if reverse else -1) > 0.
    start = {r["quantity"]: float(r["initial"]) for r in rows("balance")}
    events = rows("port_exchange")
    trace = [r for r in events if r["face"] == "outlet"]
    zone = json.loads((case / "material.json").read_bytes())["boundaries"]["zones"][1]
    far = zone.get("response") == "characteristic"
    if far or zone.get("response") == "isentropic":
        # Small static-pressure jump: u=(p_i-p_b)/(rho_i*c_i). Use
        # the exterior density on admission. The first step spans only
        # 0.023 cell acoustic times and must not scale u by the local CFL.
        rho = 101325. * 28.014 / (8314.46261815324 * 800.)
        r = 8314.46261815324 * (.23/31.998 + .77/28.014)
        donor = 101475. / (500. * r) if reverse else rho
        estimate = expected["area_m2"][-7] * 150. / 568.308142 * donor / rho
        enthalpy = 206509. if reverse else 536777.
        if far:
            # Weak two-sided reference at rest. Check both impedances,
            # the pressure load and dh = dp/rho on the selected isentrope.
            native = json.loads((case / "supersonic.json").read_bytes())["boundaries"]["zones"][1]
            assert native["type"] == zone["type"] == "pressure_outlet" and native["response"] == "characteristic"
            assert native["state"]["velocity_m_s"] == [0., 0., 0.]
            ci = 568.308142
            ce = 446.744306 if reverse else ci
            remote = donor if reverse else rho * 101175. / 101325.
            speed = (-150. if reverse else 150.) / (rho * ci + remote * ce)
            estimate = expected["area_m2"][-7] * donor * abs(speed)
            enthalpy = 206509.362 + ce * speed if reverse else 537128.984 - ci * speed
            traction = -float(trace[0]["y_N"]) / expected["area_vector_m2"][-7][1]
            assert abs(traction - (101325. - rho * ci * speed)) < 3.
        assert abs(abs(float(trace[0]["mass_kg_s"]))/estimate - 1) < .005
        for row in trace:
            mass = float(row["mass_kg_s"])
            assert abs(float(row["Y_O2_kg_s"])/mass - (.23 if reverse else 0.)) < 1.e-12
            h0 = float(row["energy_W"])/mass
            assert abs(h0 - enthalpy) < 10.
        admitted = fsum(float(r["dt_s"])*float(r["Y_O2_kg_s"]) for r in trace)
        assert abs(admitted-result["species"]["O2"]["mass_kg"]) < 1.e-23
    final = [result["mass_kg"], *result["momentum_kg_m_s"], result["total_energy_j"]]
    keys = ["mass", "momentum_x", "momentum_y", "momentum_z", "energy"]
    errors = []
    for key, col, val in zip(keys, ("mass_kg_s", "x_N", "y_N", "z_N", "energy_W"), final):
        delta = fsum(float(r["dt_s"])*float(r[col]) for r in events)
        error = val-start[key]-delta
        assert abs(error) < (1.e-17 if key == "energy" else 1.e-22)
        errors.append(error)
    print("PASS", result["solver"], "curved port balance", *errors)


if __name__ == "__main__":
    if sys.argv[1] in ("check", "check-reverse"):
        inspect(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[1] == "check-reverse")
    else:
        root = Path(sys.argv[1])
        generate(root)
        (root / "mesh.json").write_text(json.dumps(descriptor(), indent=2), encoding="utf-8")
        if len(sys.argv) > 2:
            for name in ("drain", "admit"):
                setup = chamber(Path(sys.argv[2]), name == "admit")
                if sys.argv[3:] == ["--characteristic"]:
                    setup["boundaries"]["zones"][1]["response"] = "characteristic"
                    setup["pressure"] = dict(time_integrator="imex")
                (root / f"{name}.json").write_text(json.dumps(setup, indent=2), encoding="utf-8")
