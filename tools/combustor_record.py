# SPDX-License-Identifier: Apache-2.0
"""Physical input records shared by preparation checks and field readers."""
import hashlib
import json


def enthalpy_state(meta):
    """Block and AMReX pressure solvers both use conservative total energy."""
    return (meta["solver"] == "pressure" and meta["grid"].get("type") != "grid_vv"
            and meta.get("field_output") != "amr_view")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def inlet_windows(patch):
    """Disjoint half-open spans, in ascending tangential coordinates."""
    if "rows" not in patch:
        yield patch["window"]
        return
    for j, lo, hi in patch["rows"]:
        yield lo, j, hi, j+1


def inlet_fuels(meta):
    boundary = meta["boundaries"]
    faces = boundary["zones"] if meta["grid"].get("type") == "grid_vv" else boundary.values()
    used = {face["stream"] for face in faces
            if face["type"] == "inlet" and face.get("background_active", True)}
    used.update(p["stream"] for p in meta.get("inlet_patches", []))
    return sorted({k for stream in used for k in meta["combustibles"].get(stream, [])})


def check_reactor(deck, meta):
    model = "pasr_algebraic_v1"
    chemical = deck.get("chemistry", {})
    if chemical.get("integrator") != meta.get("chemistry_integrator"):
        raise ValueError("chemistry integrator mismatch")
    if chemical.get("distribution") != meta.get("chemistry_distribution"):
        raise ValueError("chemistry distribution mismatch")
    if chemical.get("model") == model or meta.get("chemistry") == model:
        if (chemical.get("model") != meta.get("chemistry") or meta.get("reactor") != "constant_volume" or
                not chemical.get("c_z", 0) > 0 or chemical["c_z"] != meta.get("mixing", {}).get("c_z") or
                chemical.get("max_mixing_step_s") != meta.get("mixing", {}).get("max_mixing_step_s")):
            raise ValueError("PaSR closure mismatch")


def check_blocks(case, meta):
    """Bind external geometry to the recorded native inputs, in rank order."""
    deck = json.loads((case / "supersonic.json").read_bytes())
    expected = ("pressure", "pressure_correction") if meta["solver"] == "pressure" else ("all_speed", "hllc")
    if (deck["solver"], deck["scheme"]) != expected:
        raise ValueError("block solver differs from prepared material")
    if deck.get("reconstruction", "constant") != meta.get("reconstruction", "constant"):
        raise ValueError("block face reconstruction mismatch")
    if deck.get("time_integrator") != meta.get("pressure", {}).get("time_integrator"):
        raise ValueError("block pressure time integrator mismatch")
    if deck.get("pressure_coupling") != meta.get("pressure", {}).get("coupling"):
        raise ValueError("block pressure coupling mismatch")
    if deck.get("pressure_flux") != meta.get("pressure", {}).get("flux"):
        raise ValueError("block pressure flux mismatch")
    if deck.get("resolve_frequency_hz") != meta.get("pressure", {}).get("resolve_frequency_hz"):
        raise ValueError("block pressure frequency band mismatch")
    # Older block inputs omit both records. Compare effective controls,
    # including defaults when only a subset was set by the case.
    controls = {"nonlinear_tolerance": 1e-10, "linear_relative_tolerance": 1e-9,
                "linear_absolute_tolerance": 1e-30, "linear_policy": "fixed"}
    native, pressure = deck.get("pressure_tolerances", {}), meta.get("pressure", {})
    if "local_opening_step" in deck or "local_opening_step" in pressure:
        if (deck["solver"] != "pressure" or deck.get("time_integrator") != "imex"
                or "pressure_flux" in deck or "flux" in pressure):
            raise ValueError("local_opening_step requires non-hybrid IMEX pressure blocks")
        local = deck.get("local_opening_step", False)
        saved = pressure.get("local_opening_step", False)
        if not (isinstance(local, bool) and saved is local or local == saved == "passive"):
            raise ValueError("block local_opening_step mismatch")
    if "wall_trace" in deck or "wall_trace" in pressure:
        if (deck["solver"] != "pressure" or deck.get("time_integrator") != "imex"
                or "pressure_flux" in deck or "flux" in pressure):
            raise ValueError("wall_trace requires non-hybrid IMEX pressure blocks")
        if deck.get("wall_trace") != "acoustic" or pressure.get("wall_trace") != "acoustic":
            raise ValueError("block wall_trace mismatch")
    if not isinstance(native, dict) or set(native) - controls.keys():
        raise ValueError("invalid block pressure tolerances")
    if ("pressure_tolerances" in deck or any(k in pressure for k in controls)) and (
            deck["solver"] != "pressure" or deck.get("time_integrator") != "imex"):
        raise ValueError("pressure tolerances require IMEX pressure blocks")
    if any(native.get(k, v) != pressure.get(k, v) for k, v in controls.items()):
        raise ValueError("block pressure tolerances mismatch")
    if deck.get("pressure_coupling") == "receiver":
        transport = deck.get("transport")
        if (deck["solver"] != "pressure" or deck.get("time_integrator") != "imex"
                or "pressure_flux" in deck or "flux" in pressure or "spray" in deck or "spray" in meta
                or not isinstance(transport, dict) or transport.get("model") != "mixture"
                or meta.get("transport") != "mixture"
                or all(native.get(k, v) == v for k, v in controls.items())):
            raise ValueError("receiver requires gas-only IMEX pressure blocks with transport, "
                             "non-default pressure controls and no hybrid flux")
    if "imex_table" in deck or "imex_table" in pressure:
        if deck.get("imex_table") != "segmented" or pressure.get("imex_table") != "segmented":
            raise ValueError("block imex_table mismatch")
        if (deck.get("pressure_coupling") != "receiver" or deck.get("reconstruction") != "linear"
                or deck.get("local_opening_step") != "passive" or deck.get("wall_trace") != "acoustic"):
            raise ValueError("segmented requires linear IMEX receiver blocks with passive openings and acoustic walls")
        diffusion = meta.get("species_diffusion", {})
        sc = deck["transport"].get("schmidt")
        if (not deck.get("pdf") or deck.get("chemistry", {}).get("model") != "constant_volume"
                or meta.get("chemistry") != "constant_volume" or diffusion.get("model") != "constant_schmidt"
                or not (type(sc) in (int, float) and sc > 0 and sc == diffusion.get("molecular_schmidt"))):
            raise ValueError("segmented requires reacting gas with PDF and matching constant Schmidt diffusion")

    def outlets(record):
        return [(z["name"], z["response"]) for z in record["boundaries"]["zones"]
                if "response" in z]

    if outlets(deck) != outlets(meta):
        raise ValueError("block outlet response mismatch")
    check_reactor(deck, meta)
    if deck.get("pdf") != meta.get("pdf"):
        raise ValueError("block stochastic-field configuration mismatch")
    spray, prepared = deck.get("spray", {}), meta.get("spray", {})
    reversible = spray.get("reversible", False)
    if (not isinstance(reversible, bool) or prepared.get("reversible", False) is not reversible or
            (reversible and any(s.get("evaporation", "abramzon_sirignano") != "abramzon_sirignano"
                                for s in (spray, prepared)))):
        raise ValueError("block spray phase transfer mismatch")
    mesh = deck["blocks"]
    root = case / mesh["decomp"]
    if len(mesh["vertices"]) != meta["grid"]["partitions"]:
        raise ValueError("block count differs from prepared grid")
    files = [(root / "config", mesh["config"])]
    files.extend((root / f"grid_vv.{i:03d}", sha) for i, sha in enumerate(mesh["vertices"]))
    if "stl_z_mm" in mesh:
        files.append((case / mesh["stl_z_mm"], mesh["stl"]))
    elif "cell_masks" in mesh:
        if len(mesh["fluid"]) != len(mesh["vertices"]):
            raise ValueError("one fluid mask per partition is required")
        masks = case / mesh["cell_masks"]
        files.extend((masks / f"fluid.{i:03d}", sha) for i, sha in enumerate(mesh["fluid"]))
        if "internal_faces" in mesh:
            if len(mesh["markers"]) != len(mesh["vertices"]):
                raise ValueError("one internal face list per partition is required")
            internal = case / mesh["internal_faces"]
            files.extend((internal / f"internal.{i:03d}", sha) for i, sha in enumerate(mesh["markers"]))
    data = deck["initial"].get("cell_data")
    if data is not None:
        initial = meta.get("initial_field", {})
        if (initial.get("type") != "cell_data" or initial.get("species") != data["species"]
                or initial.get("check_conserved") != data["check_conserved"]
                or len(data["sha256"]) != len(mesh["vertices"])):
            raise ValueError("initial cell data differ from the prepared field layout")
        files.extend((root / f"gas.{i:03d}", sha) for i, sha in enumerate(data["sha256"]))
    for path, expected in files:
        if digest(path) != expected:
            raise ValueError(f"partitioned grid input changed: {path}")


def check_inputs(case, meta, folders):
    """Check physical provenance, not the schedule or native restart history."""
    receipt = "case_inputs.json"
    prepared = case / receipt
    raw = prepared.read_bytes() if prepared.is_file() else None
    missing = False
    for folder in set(f for f in folders if f is not None):
        path = folder / receipt
        if not path.exists():
            missing = True
        elif path.read_bytes() != raw:
            raise ValueError(f"{folder}: physical inputs do not match the prepared case")
    if raw is None:
        return "unrecorded"
    record = json.loads(raw)
    files = record.get("files", {})
    if record.get("schema") != 1 or not isinstance(files, dict):
        raise ValueError("unsupported case input record")
    # Inventory also checks the material's grid, mask and mechanism against
    # their files. Avoid hashing these potentially large inputs twice.
    known = {"mechanism.yaml": meta["mechanism_sha256"]}
    if "axes_sha256" in meta["grid"]:
        known["axes.dat"] = meta["grid"]["axes_sha256"]
    if "fluid" in meta:
        known["fluid.d"] = meta["fluid"]["sha256"]
    blocks = meta["grid"].get("type") == "grid_vv"
    if not blocks and (meta.get("pressure") or {}).get("coupling") == "receiver":
        raise ValueError("receiver requires fixed blocks")
    if not blocks and "wall_trace" in (meta.get("pressure") or {}):
        raise ValueError("wall_trace requires fixed blocks")
    if not blocks and "imex_table" in (meta.get("pressure") or {}):
        raise ValueError("imex_table requires fixed blocks")
    if "initial_field" in meta and not blocks:
        known["initial.gas"] = digest(case / "initial.gas")
        if known["initial.gas"] != meta["initial_field"]["sha256"]:
            raise ValueError("gas field differs from the prepared source")
    other = {"material.json"}
    if "internal_walls" in meta:
        other.add("walls.d")
    if any(p.get("internal") for p in meta.get("inlet_patches", [])):
        other.add("inlets.d")
    if enthalpy_state(meta):
        other.update(("case.json", "thermophysics.d"))
    else:
        other.add("supersonic.json")
    if "spray" in meta:
        other.add("liquid.asset")
    for name in other:
        known[name] = digest(case / name)
    if not enthalpy_state(meta):
        native = json.loads((case / "supersonic.json").read_text())
        if not blocks:
            if native.get("pressure_coupling") == "receiver":
                raise ValueError("receiver requires fixed blocks")
            if "wall_trace" in native:
                raise ValueError("wall_trace requires fixed blocks")
            if "imex_table" in native:
                raise ValueError("imex_table requires fixed blocks")

            def responses(source):
                return {side: face["response"] for side, face in source.get("boundaries", {}).items()
                        if isinstance(face, dict) and "response" in face}

            if responses(native) != responses(meta):
                raise ValueError("Cartesian outlet response mismatch")
        if native.get("sampling") != meta.get("sampling"):
            raise ValueError("gas sampling configuration mismatch")
    if files != known:
        raise ValueError("prepared physical files differ from case_inputs.json")
    if blocks:
        check_blocks(case, meta)
    elif meta.get("field_output") == "amr_view":
        deck = json.loads((case / "supersonic.json").read_text())
        check_reactor(deck, meta)
        if deck.get("amr", {}).get("profile", False) != meta.get("amr_profile", False):
            raise ValueError("AMR profiling configuration mismatch")
        if deck.get("amr", {}).get("thermal_moment", False) != meta.get("thermal_moment", False):
            raise ValueError("AMR thermal moment mismatch")
        if deck.get("amr", {}).get("pdf") != meta.get("pdf"):
            raise ValueError("AMR stochastic-field configuration mismatch")
        if meta["solver"] == "pressure" and (deck.get("solver") != "pressure" or not deck.get("amr")
                or deck.get("scheme") != "muscl" or deck.get("time_integrator") != "gkc"
                or meta.get("pressure", {}).get("scheme") != "muscl"
                or meta["pressure"].get("time_integrator") != "gkc"
                or meta["pressure"].get("coupling") != deck.get("pressure_coupling")
                or meta["pressure"].get("flux") != deck.get("pressure_flux")
                or meta["pressure"].get("resolve_frequency_hz") != deck.get("resolve_frequency_hz")):
            raise ValueError("AMR pressure integrator differs from prepared material")
    return "unrecorded" if missing else "matched"
