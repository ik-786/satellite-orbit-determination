"""Verifier for the orbit determination task.

Each hidden scenario is simulated here, at grading time, from its definition
and seed (tests/cases.py, tests/orbit.py), so no tracking file or answer is
stored anywhere the agent could see. /app/od.py gets only the tracking file.
Every predicted position must lie within the scenario's tolerance of the true
position, which is propagated with the same model to 1e-5 km.

The program runs inside sandbox.py: standard library and numpy only, no
subprocesses, no ctypes, no network.
"""

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cases import CASES  # noqa: E402
from orbit import simulate  # noqa: E402

APP = Path(os.environ.get("APP_DIR", "/app"))
PROGRAM = APP / "od.py"
TIME_LIMIT = 600


@pytest.mark.parametrize("name", list(CASES))
def test_prediction(name, tmp_path):
    assert PROGRAM.exists(), "/app/od.py does not exist"
    case = CASES[name]
    data, truth = simulate(case)
    tracking = tmp_path / "tracking.json"
    tracking.write_text(json.dumps(data))
    proc = subprocess.run([sys.executable, "-I", str(HERE / "sandbox.py"), str(PROGRAM), str(tracking)],
                          capture_output=True, text=True, timeout=TIME_LIMIT, cwd=tmp_path)
    assert proc.returncode == 0, f"od.py exited with {proc.returncode}: {proc.stderr[-1500:]}"
    try:
        positions = json.loads(proc.stdout)["positions"]
        assert len(positions) == len(truth)
        positions = [[float(v) for v in p] for p in positions]
        assert all(len(p) == 3 and all(math.isfinite(v) for v in p) for p in positions)
    except (ValueError, KeyError, TypeError, AssertionError):
        pytest.fail(f"stdout is not a JSON object with {len(truth)} finite positions: " + proc.stdout[:300])
    errors = [math.dist(p, q) for p, q in zip(positions, truth)]
    tol = case["tol_km"]
    worst = max(range(len(errors)), key=lambda k: errors[k])
    assert errors[worst] <= tol, (f"{name}: position at t = {data['predict'][worst]:.0f} s is {errors[worst]:.3f} km "
                                  f"from the truth (tolerance {tol} km); all errors: "
                                  + ", ".join(f"{e:.3f}" for e in errors))


def test_cases_present():
    assert len(CASES) >= 6
