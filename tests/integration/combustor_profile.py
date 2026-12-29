# SPDX-License-Identifier: Apache-2.0
"""Read both CPU initial fields, including mass and equivalence-ratio blends."""
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from combustor import inputs


def check(exe, work, mechanism):
    work.mkdir()
    shutil.copyfile(mechanism, work / "gas.yaml")
    src = inputs("pressure", "gas.yaml")
    src.pop("solver")
    src["initial"] = dict(src["initial"], stream="air", temperature_k=750.)
    src["streams"]["fuel"] = dict(basis="mass", composition={"H2": 1.}, combustibles=["H2"])
    src["streams"]["pilot"] = dict(fuel_stream="fuel", oxidizer_stream="air", equivalence_ratio=.8)
    src["run"]["output"] = dict(pressure="../p-out", density="../d-out")
    src["run"]["diagnostics_interval"] = 1
    # A tilted ring and a spherical spot. No species slot or decomposition
    # enters the specification. The entire boundary remains unchanged.
    for blend, radius in (("equivalence_ratio", .001), ("mass_fraction", 0.)):
        profile = dict(temperature_k=1400., center_m=[.004, .002, .002], axis=[1., 2., 2.],
                       radius_m=radius, width_m=.0012, blend=blend, stream="pilot")
        src["initial_profile"] = profile
        path = work / (blend + ".json")
        path.write_text(json.dumps(src))
        files = []
        for solver in ("pressure", "density"):
            target = work / (blend + "-" + solver)
            subprocess.run([exe, "prepare", path, "--output", target, "--solver", solver], check=True)
            m = json.loads((target / "material.json").read_bytes())
            f = target / "initial.gas"
            files.append(f.read_bytes())
            names = m["species"]
            q = np.frombuffer(files[-1], dtype="<f8").reshape(4, 4, 8, len(names)+6)
            assert (q[..., 0] == 101325.).all() and (q[..., 2:5] == [12., 0., 0.]).all()
            xyz = (.5 + np.indices((4, 4, 8))[::-1].transpose(1, 2, 3, 0))*.001
            offset = xyz - profile["center_m"]
            axis = np.asarray(profile["axis"])/3.
            axial = offset @ axis
            radial = np.linalg.norm(np.cross(offset, axis), axis=-1)
            w = np.maximum(0., 1.-(axial**2+(radial-radius)**2)/.0024**2)**4
            np.testing.assert_allclose(q[..., 1], 750.+650.*w, rtol=2e-14)
            # 2 H2 + O2 at stoichiometry. Compute independently of premix parsing.
            mw = dict(zip(names, m["molecular_weights_kg_kmol"]))
            ratio = mw["O2"]/(2.*mw["H2"]*.232)
            z = w*.8/(ratio+(.8*w if radius else .8))
            np.testing.assert_allclose(q[..., 7+names.index("H2")], z, atol=2e-15)
            np.testing.assert_allclose(q[..., 7+names.index("O2")], .232*(1.-z), atol=2e-15)
            assert m["initial_field"]["active_cells"] == np.count_nonzero(w)
            np.testing.assert_allclose(m["startup"]["gas_mass_kg"], q[..., 5].sum()*1.e-9)
            np.testing.assert_allclose(m["initial_field"]["total_energy_j"], q[..., 6].sum()*1.e-9)
        assert files[0] == files[1]
        print(blend, "resolved cells", m["initial_field"]["active_cells"])


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), Path(sys.argv[2]), Path(sys.argv[3]))
