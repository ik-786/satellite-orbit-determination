"""Writes the worked example shipped to the agent in environment/app/examples.

    python dev/make_example.py          # write the tracking file and the true positions
    python dev/make_example.py --check  # the reference solution must predict them within tolerance

The example scenario is not one of the hidden ones.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "solution"))
from cases import RADAR  # noqa: E402
from orbit import simulate  # noqa: E402

EXAMPLE = dict(
    elements=(6978.137, 0.0015, 97.8, 150.0, 90.0, 40.0), theta0_deg=210.0, seed=909,
    stations={"KIRUNA": dict(lat_deg=67.86, lon_deg=20.96, alt_km=0.40),
              "SANTIAGO": dict(lat_deg=-33.15, lon_deg=-70.67, alt_km=0.70)},
    sensors=[dict(station=s, kinds=("range", "az", "el"), sigma=RADAR, step_s=20.0) for s in ("KIRUNA", "SANTIAGO")],
    span_h=24.0, outliers=0.02, predict_h=(6, 24, 48), tol_km=0.2)

OUT = ROOT / "environment" / "app" / "examples"


def main() -> int:
    tracking, truth_file = OUT / "example_tracking.json", OUT / "example_truth.json"
    if "--check" in sys.argv:
        from od import determine, propagate
        data = json.loads(tracking.read_text())
        x, t0 = determine(data)
        got = propagate(x, t0, data["predict"], with_stm=False)
        want = json.loads(truth_file.read_text())["positions"]
        errors = [math.dist(g[:3], w) for g, w in zip(got, want)]
        print("errors km:", ", ".join(f"{e:.3f}" for e in errors))
        return 0 if max(errors) <= EXAMPLE["tol_km"] else 1
    OUT.mkdir(parents=True, exist_ok=True)
    data, truth = simulate(EXAMPLE)
    tracking.write_text(json.dumps(data, indent=0) + "\n")
    truth_file.write_text(json.dumps({"positions": [[round(v, 6) for v in p] for p in truth],
                                      "tolerance_km": EXAMPLE["tol_km"]}, indent=1) + "\n")
    print(f"wrote {len(data['observations'])} observations, {tracking.stat().st_size / 1e3:.0f} kB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
