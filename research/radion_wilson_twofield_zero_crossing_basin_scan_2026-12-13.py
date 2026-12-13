import csv
import importlib.util
import math
from pathlib import Path

import numpy as np

source = Path("research/radion_wilson_twofield_zero_crossing_physical_2026-12-13.py")
spec = importlib.util.spec_from_file_location("physical", source)
physical = importlib.util.module_from_spec(spec)
spec.loader.exec_module(physical)

g4_values = (1e-8, math.sqrt(1e-15), 1e-7)
delta_values = np.linspace(-math.pi, math.pi, 8, endpoint=False)
speed_values = (-0.02, -0.01, 0.0, 0.01, 0.02)

rows = []

for g4 in g4_values:
    for delta in delta_values:
        for speed in speed_values:
            print(
                f"CASE g4={g4:.8e} "
                f"delta={delta:+.6f} speed={speed:+.4f}",
                flush=True,
            )
            try:
                row = physical.integrate_case(
                    float(g4), float(delta), float(speed)
                )
                if "theta_at_zero_unwrapped" in row:
                    theta = row["theta_at_zero_unwrapped"]
                    row["wrapped_distance_from_pi"] = abs(
                        math.atan2(
                            math.sin(theta - math.pi),
                            math.cos(theta - math.pi),
                        )
                    )
                else:
                    row["wrapped_distance_from_pi"] = float("nan")
            except Exception as exc:
                row = {
                    "g4": float(g4),
                    "initial_delta_theta": float(delta),
                    "initial_speed_ratio": float(speed),
                    "status": "exception",
                    "error": f"{type(exc).__name__}: {exc}",
                }
            rows.append(row)
            print("  status:", row["status"], flush=True)

out = Path(
    "research/data/"
    "radion_wilson_twofield_zero_crossing_basin_scan_2026-12-13.csv"
)
out.parent.mkdir(parents=True, exist_ok=True)

fields = sorted({key for row in rows for key in row})
with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=fields, lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

print("\n========== BASIN SCAN SUMMARY ==========")
print(f"total trajectories: {len(rows)}")

for g4 in g4_values:
    subset = [
        row for row in rows
        if row["g4"] == g4
        and row["status"] == "reached_first_zero"
    ]
    print(f"\ng4={g4:.8e}: {len(subset)}/40 reached first zero")

    if not subset:
        continue

    phases = np.array([
        row["theta_at_zero_wrapped"] for row in subset
    ])
    resultant = abs(np.mean(np.exp(1j * phases)))
    circular_spread = math.sqrt(
        max(0.0, -2.0 * math.log(max(resultant, 1e-300)))
    )

    print(f"  circular resultant = {resultant:.9e}")
    print(f"  circular spread = {circular_spread:.9e} rad")
    print(
        "  distance from pi = "
        f"{min(r['wrapped_distance_from_pi'] for r in subset):.9e}"
        " .. "
        f"{max(r['wrapped_distance_from_pi'] for r in subset):.9e} rad"
    )
    print(
        "  H at zero [GeV] = "
        f"{min(r['H_at_zero_GeV'] for r in subset):.9e}"
        " .. "
        f"{max(r['H_at_zero_GeV'] for r in subset):.9e}"
    )
    print(
        "  maximum Friedmann closure = "
        f"{max(r['max_friedmann_closure_residual'] for r in subset):.9e}"
    )
    print(
        "  maximum Raychaudhuri residual = "
        f"{max(r['max_raychaudhuri_relative_residual'] for r in subset):.9e}"
    )

failed = [r for r in rows if r["status"] != "reached_first_zero"]
print(f"\nnon-completed trajectories: {len(failed)}")
for row in failed[:10]:
    print(row)

print(f"\nCSV written: {out}")
print("No Git commit or push performed.")
