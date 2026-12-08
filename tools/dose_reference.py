#!/usr/bin/env python3
"""Independent dose reference and end-to-end budget/cap checker.

This script is deliberately independent of the C++ dose implementation:

  * it parses the one-cell dose fixtures with a small token reader;
  * it computes the exact over-temperature dose for the lumped one-cell
    exponential model by analytic crossing-time integration;
  * it drives the built thermal-replay binary on the same fixtures and checks
    the CSV reports, the refinement ladder and the confirmed/unconfirmed
    statuses under two finite compute caps.

Run (from the repository root), optionally against the ASan build:

    python3 -I tools/dose_reference.py
    THERMAL_REPLAY="$PWD/build-asan/thermal-replay" \
        ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 python3 -I tools/dose_reference.py

Only the Python standard library is used.
"""

from __future__ import annotations

import csv
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PULSE_PLAN = ROOT / "fixtures" / "dose_pulse.plan"
NOOVER_PLAN = ROOT / "fixtures" / "dose_noover.plan"
PROGRAM = Path(os.environ.get("THERMAL_REPLAY", ROOT / "build" / "thermal-replay"))


class CheckError(AssertionError):
    pass


def check(condition: bool, message: str) -> None:
    if not condition:
        raise CheckError(message)
    print(f"  ok: {message}")


# ---------------------------------------------------------------------------
# Minimal parser for the purpose-built one-cell dose fixtures.
# ---------------------------------------------------------------------------

def parse_one_cell_plan(path: Path) -> dict:
    tokens_by_line = []
    for raw in path.read_text().splitlines():
        line = raw.split("#", 1)[0].strip()
        if line:
            tokens_by_line.append(line.split())

    plan = {"phases": []}
    current_phase = None
    for tokens in tokens_by_line:
        kind = tokens[0]
        if kind == "mesh":
            nx, ny, width, height, depth = map(float, tokens[1:6])
            plan["grid"] = {"nx": int(nx), "ny": int(ny), "width": width,
                            "height": height, "depth": depth}
        elif kind == "step":
            plan["step_ms"] = int(tokens[1])
        elif kind == "zone":
            # zone name x0 x1 y0 y1 kx ky capacity initial limit
            plan["zone"] = {
                "name": tokens[1],
                "kx": float(tokens[6]), "ky": float(tokens[7]),
                "capacity": float(tokens[8]),
                "initial": float(tokens[9]), "limit": float(tokens[10]),
            }
        elif kind == "patch":
            plan.setdefault("patches", []).append(
                {"name": tokens[1], "side": tokens[2],
                 "begin": int(tokens[3]), "end": int(tokens[4])})
        elif kind == "phase":
            current_phase = {"name": tokens[1], "duration_ms": int(tokens[2]),
                              "power": {}, "edges": {}}
            plan["phases"].append(current_phase)
        elif kind == "power":
            assert current_phase is not None
            current_phase["power"][tokens[1]] = float(tokens[2])
        elif kind == "edge":
            assert current_phase is not None
            current_phase["edges"][tokens[1]] = tokens[2:]
        elif kind == "end":
            current_phase = None
        elif kind == "thermal-plan":
            assert tokens[1] == "1"
        else:
            raise CheckError(f"unexpected plan record: {kind}")
    return plan


# ---------------------------------------------------------------------------
# Analytic reference for the one-cell, single fixed-temperature wall case.
# ---------------------------------------------------------------------------

def segment_dose(t0: float, t_ss: float, tau: float, limit: float,
                duration_s: float) -> float:
    """Exact integral of max(T(t)-limit, 0) for T(t) = t_ss + (t0-t_ss)e^-."""
    excess_ss = t_ss - limit
    excess0 = t0 - t_ss

    def primitive(a: float, b: float) -> float:
        return (excess_ss * (b - a)
                + excess0 * tau * (math.exp(-a / tau) - math.exp(-b / tau)))

    cuts = [0.0, duration_s]
    if abs(t0 - t_ss) > 1e-300:
        ratio = (limit - t_ss) / (t0 - t_ss)
        if ratio > 0.0:
            root = -tau * math.log(ratio)
            if 0.0 < root < duration_s:
                cuts.append(root)
    cuts = sorted(set(cuts))
    total = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        mid = 0.5 * (a + b)
        temperature = t_ss + (t0 - t_ss) * math.exp(-mid / tau)
        if temperature > limit:
            total += primitive(a, b)
    return max(0.0, total)


def analytic_dose(plan: dict) -> list[float]:
    grid = plan["grid"]
    zone = plan["zone"]
    check(grid["nx"] == 1 and grid["ny"] == 1, "reference fixture is one cell")
    volume = grid["width"] * grid["height"] * grid["depth"]
    heat_capacity = zone["capacity"] * volume
    west = next(p for p in plan["patches"] if p["side"] == "west")
    area = grid["height"] * grid["depth"]  # west normal is x
    half_distance = grid["width"] / 2.0
    conductance = area * zone["kx"] / half_distance
    tau = heat_capacity / conductance
    limit = zone["limit"]

    temperature = zone["initial"]
    phase_doses = []
    for phase in plan["phases"]:
        duration_s = phase["duration_ms"] / 1000.0
        source_watts = phase["power"][zone["name"]] * volume
        west_law = phase["edges"][west["name"]]
        check(west_law[0] == "temperature", "west edge is a fixed temperature law")
        ambient = float(west_law[1])
        steady = ambient + source_watts / conductance
        dose = segment_dose(temperature, steady, tau, limit, duration_s)
        phase_doses.append(dose)
        temperature = steady + (temperature - steady) * math.exp(-duration_s / tau)
    return phase_doses


# ---------------------------------------------------------------------------
# CLI driving and CSV reading.
# ---------------------------------------------------------------------------

def run_replay(work: Path, plan_path: Path, name: str, *args: str) -> subprocess.CompletedProcess:
    output = work / name
    command = [str(PROGRAM), str(plan_path), "--output", str(output), *args]
    env = os.environ.copy()
    env.setdefault("ASAN_OPTIONS", "detect_leaks=0:halt_on_error=1")
    result = subprocess.run(command, text=True, capture_output=True, env=env, timeout=240)
    if result.returncode != 0:
        raise CheckError(f"replay {name} exited {result.returncode}:\n{result.stderr}")
    check(f"dose_verdict=" in result.stdout or "--dose-budget" not in args,
          f"{name} produced a verdict line")
    return result


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def main() -> int:
    if not PROGRAM.exists():
        print(f"binary not found: {PROGRAM}; build first or set THERMAL_REPLAY", file=sys.stderr)
        return 2
    print(f"independent dose reference against {PROGRAM}")
    pulse_plan = parse_one_cell_plan(PULSE_PLAN)
    noover_plan = parse_one_cell_plan(NOOVER_PLAN)
    pulse_exact = analytic_dose(pulse_plan)
    noover_exact = analytic_dose(noover_plan)
    print(f"  analytic pulse per-phase dose K*cell*s: {['%.6f' % d for d in pulse_exact]} "
          f"total={sum(pulse_exact):.6f}")
    print(f"  analytic no-over dose: {['%.3e' % d for d in noover_exact]}")
    check(all(d == 0.0 for d in noover_exact), "no-over analytic reference is exactly zero")

    with tempfile.TemporaryDirectory(prefix="dose-reference-") as tmp:
        work = Path(tmp)

        # --- Two finite-budget replays on the short pulse ------------------
        tight = run_replay(work, PULSE_PLAN, "tight",
                           "--dose-budget", "0.35", "--dose-compute-cap", "17")
        fine = run_replay(work, PULSE_PLAN, "fine",
                          "--dose-budget", "0.35", "--dose-compute-cap", "1000")
        deep = run_replay(work, PULSE_PLAN, "deep",
                          "--dose-budget", "0.35", "--dose-compute-cap", "100000",
                          "--dose-refine-levels", "5")
        noover = run_replay(work, NOOVER_PLAN, "noover",
                            "--dose-budget", "0", "--dose-compute-cap", "1000")

        tight_verdict = read_csv(work / "tight" / "dose.csv")
        fine_verdict = read_csv(work / "fine" / "dose.csv")
        deep_verdict = read_csv(work / "deep" / "dose.csv")
        noover_verdict = read_csv(work / "noover" / "dose.csv")
        tight_summary = read_csv(work / "tight" / "summary.csv")
        fine_summary = read_csv(work / "fine" / "summary.csv")
        ladder = read_csv(work / "deep" / "dose_ladder.csv")

        # Tight cap: every row explicitly unconfirmed with the cap reason.
        check(all(r["status"] == "unconfirmed"
                  and r["reason"] == "compute-cap-too-small"
                  for r in tight_verdict),
             "tight cap reports every pulse row unconfirmed with compute-cap-too-small")
        check("dose_verdict=unconfirmed" in tight.stdout, "tight stdout aggregates unconfirmed")

        # Adequate cap (default ladder to factor 16): rows confirmed and the
        # finest candidate matches the independent analytic reference.
        check(all(r["status"] == "confirmed" and r["reason"] == "within-budget"
                  for r in fine_verdict),
             "adequate cap confirms both pulse phase rows")
        fine_by_phase = {r["phase"]: r for r in fine_verdict}
        for phase_name, exact in zip(("pulse", "cool"), pulse_exact):
            row = fine_by_phase[phase_name]
            best = float(row["best_dose_K_cell_s"])
            check(abs(best - exact) < 0.16,
                  f"factor-16 {phase_name} dose {best:.5f} vs analytic {exact:.5f}")

        # Deep ladder (factor 32) tightens the independent-reference error.
        deep_by_phase = {r["phase"]: r for r in deep_verdict}
        for phase_name, exact, tol in (("pulse", pulse_exact[0], 0.09),
                                       ("cool", pulse_exact[1], 0.02)):
            best = float(deep_by_phase[phase_name]["best_dose_K_cell_s"])
            check(abs(best - exact) < tol,
                  f"factor-32 {phase_name} dose {best:.5f} vs analytic {exact:.5f} (tol {tol})")

        # Ladder convergence without touching the spatial mesh.
        for phase_name, exact in zip(("pulse", "cool"), pulse_exact):
            rows = [r for r in ladder if r["phase"] == phase_name]
            rows.sort(key=lambda r: int(r["level"]))
            doses = [float(r["dose_K_cell_s"]) for r in rows]
            factors = [int(r["factor"]) for r in rows]
            check(factors == [1, 2, 4, 8, 16, 32], f"{phase_name} ladder factors are time-only refinement")
            check(abs(doses[-1] - exact) < abs(doses[0] - exact),
                  f"{phase_name} temporal refinement moves dose toward the analytic reference")
            deltas = [abs(doses[i] - doses[i - 1]) for i in range(1, len(doses))]
            ratio = deltas[-2] / deltas[-1]
            check(1.7 < ratio < 2.1, f"{phase_name} last deltas halve (ratio {ratio:.2f})")

        # The authoritative ledger dose in summary.csv is identical across the
        # two budget-limited replays: confirmation never mixes with the value.
        def ledger_doses(rows):
            return {(r["phase"], r["zone"]): float(r["dose_K_cell_s"]) for r in rows}

        tight_ledger = ledger_doses(tight_summary)
        fine_ledger = ledger_doses(fine_summary)
        check(tight_ledger == fine_ledger,
              "official summary dose is the same in the tight and confirmed replays")
        coarse_total = sum(tight_ledger.values())
        check(abs(coarse_total - 14.35454) < 1e-4,
              f"committed coarse pulse total {coarse_total:.5f} matches the regression value")
        check(all(float(r["dose_K_cell_s"]) > 0 for r in tight_summary),
              "the integrated dose is nonzero even though the legacy end-step metric "
              "under-represents the short pulse")

        # No-over case: exactly zero everywhere and confirmed at budget zero.
        check(all(r["status"] == "confirmed" and float(r["dose_K_cell_s"]) == 0.0
                  and float(r["best_dose_K_cell_s"]) == 0.0
                  for r in noover_verdict),
             "no-over-temperature case is exactly zero and confirmed")
        noover_summary = read_csv(work / "noover" / "summary.csv")
        check(all(float(r["dose_K_cell_s"]) == 0.0 and float(r["cell_s_over"]) == 0.0
                  for r in noover_summary),
             "no-over summary dose and legacy cell_s_over are both zero")

        # The new summary column follows the legacy cell_s_over column and the
        # original columns keep their positions.
        header = list(tight_summary[0].keys())
        check(header[15] == "first_over_ms" and header[16] == "cell_s_over"
              and header[17] == "dose_K_cell_s" and header[18] == "max_iterations",
              "summary.csv keeps the legacy columns and inserts dose_K_cell_s after cell_s_over")

    print("\nAll independent dose reference checks passed.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except CheckError as error:
        print(f"\nDOSE REFERENCE CHECK FAILED: {error}", file=sys.stderr)
        sys.exit(1)
