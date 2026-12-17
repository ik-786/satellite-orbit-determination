"""Checks the truth propagator of tests/orbit.py against scipy's DOP853 at tight tolerances.

    python dev/check_truth.py

For every hidden scenario it propagates the initial state to the prediction
times with both integrators and requires them to agree to 1e-4 km, far below
the smallest tolerance (0.15 km). Needs scipy (not used anywhere else).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
from cases import CASES  # noqa: E402
from orbit import accel, kepler_to_state, propagate, simulate  # noqa: E402


def rhs(_, s):
    return [s[3], s[4], s[5], *accel(s[0], s[1], s[2])]


def main() -> int:
    worst = 0.0
    for name, case in CASES.items():
        data, truth = simulate(case)
        s0 = kepler_to_state(*case["elements"])
        times = data["predict"]
        ref = solve_ivp(rhs, (0.0, times[-1]), s0, method="DOP853", rtol=1e-13, atol=1e-12, t_eval=times).y.T
        ours = np.array([s[:3] for s in propagate(s0, 0.0, times)])
        err = float(np.max(np.linalg.norm(ours - ref[:, :3], axis=1)))
        truth_err = float(np.max(np.linalg.norm(np.array(truth) - ref[:, :3], axis=1)))
        print(f"{name:26s} propagator vs DOP853 {err:.2e} km, stored truth vs DOP853 {truth_err:.2e} km")
        worst = max(worst, err, truth_err)
    return 0 if worst < 1e-4 else 1


if __name__ == "__main__":
    sys.exit(main())
