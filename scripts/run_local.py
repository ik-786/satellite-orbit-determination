"""Runs the task's verifier on this machine, without Docker.

    python scripts/run_local.py --oracle          # reference program, expect reward 1
    python scripts/run_local.py --null            # no program, expect reward 0
    python scripts/run_local.py --wrong NAME      # reference with one plausible mistake, expect 0
    python scripts/run_local.py --solution FILE   # any candidate program
    python scripts/run_local.py --all             # all of the above, fails on any surprise
    python scripts/run_local.py --matrix          # prediction error of every program on every scenario

It mirrors the container layout in a scratch directory (APP_DIR, TESTS_DIR,
LOGS_DIR). Docker is the reference way to run the task; this is for fast
iteration and for CI.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "validation"))
import wrong_solvers  # noqa: E402

REFERENCE = ROOT / "solution" / "od.py"
WRONG = wrong_solvers.WRONG_SOLVERS


def variant(name: str) -> str:
    w = next(w for w in WRONG if w.name == name)
    return wrong_solvers.apply(REFERENCE.read_text(), [w])


def run(mode: str, name: str | None = None, candidate: Path | None = None, quiet: bool = False) -> int:
    with tempfile.TemporaryDirectory(prefix="od_") as tmp:
        tmp = Path(tmp)
        app, tests, logs = tmp / "app", tmp / "tests", tmp / "logs"
        shutil.copytree(ROOT / "environment" / "app", app)
        shutil.copytree(ROOT / "tests", tests)
        env = {**os.environ, "APP_DIR": str(app), "TESTS_DIR": str(tests), "LOGS_DIR": str(logs)}
        if mode == "oracle":
            subprocess.run(["bash", str(ROOT / "solution" / "solve.sh")], env=env, check=True)
        elif mode == "wrong":
            (app / "od.py").write_text(variant(name))
        elif mode == "candidate":
            shutil.copy(candidate, app / "od.py")
        proc = subprocess.run(["bash", str(tests / "test.sh")], env=env, capture_output=True, text=True)
        reward = int((logs / "reward.txt").read_text().strip())
        if not quiet:
            print(proc.stdout[-3000:])
        return reward


def matrix() -> int:
    """Largest prediction error (km) of every program on every scenario, run as scripts."""
    sys.path.insert(0, str(ROOT / "tests"))
    import json
    from cases import CASES
    from orbit import simulate
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        files = {}
        for name, case in CASES.items():
            data, truth = simulate(case)
            (tmp / f"{name}.json").write_text(json.dumps(data))
            files[name] = (tmp / f"{name}.json", truth, case["tol_km"])
        programs = [("reference", REFERENCE.read_text())] + [(f"`{w.name}`", variant(w.name)) for w in WRONG]
        print("| program | " + " | ".join(f"`{n}` (tol {files[n][2]})" for n in CASES) + " | fails |")
        print("|---|" + "---|" * (len(CASES) + 1))
        problems = 0
        for label, code in programs:
            prog = tmp / "od.py"
            prog.write_text(code)
            row, bad = [], 0
            for name, (path, truth, tol) in files.items():
                try:
                    p = subprocess.run([sys.executable, str(prog), str(path)], capture_output=True, text=True,
                                       timeout=900)
                    pos = json.loads(p.stdout)["positions"]
                    err = max(math.dist(a, b) for a, b in zip(pos, truth))
                    row.append(f"**{err:.3g}**" if err > tol else f"{err:.3g}")
                    bad += err > tol
                except subprocess.TimeoutExpired:
                    row.append("timeout")
                    bad += 1
                    continue
                except (ValueError, KeyError, TypeError):
                    row.append("crash")
                    bad += 1
            print(f"| {label} | " + " | ".join(row) + f" | {bad} |", flush=True)
            problems += (label == "reference" and bad > 0) or (label != "reference" and bad == 0)
    return 1 if problems else 0


def main() -> int:
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--oracle", action="store_true")
    g.add_argument("--null", action="store_true")
    g.add_argument("--wrong", choices=[w.name for w in WRONG])
    g.add_argument("--solution", type=Path)
    g.add_argument("--all", action="store_true")
    g.add_argument("--matrix", action="store_true")
    a = p.parse_args()
    if a.matrix:
        return matrix()
    if a.all:
        failures = 0
        checks = [("oracle", None, 1), ("null", None, 0)] + [("wrong", w.name, 0) for w in WRONG]
        for mode, name, want in checks:
            got = run(mode, name, quiet=True)
            label = mode if name is None else f"{mode} {name}"
            print(f"{label:34s} reward {got} (want {want})  {'ok' if got == want else 'UNEXPECTED'}", flush=True)
            failures += got != want
        return 1 if failures else 0
    if a.solution:
        reward = run("candidate", candidate=a.solution)
    else:
        reward = run("oracle" if a.oracle else "null" if a.null else "wrong", a.wrong)
    print(f"reward: {reward}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
