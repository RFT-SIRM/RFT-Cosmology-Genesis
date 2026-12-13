import csv
import math
from pathlib import Path

source = Path("research/data/radion_wilson_transverse_stability_profile_2026-12-12.csv")
out = Path("research/data/radion_wilson_h4_dynamical_significance_audit_2026-12-13.csv")

with source.open(encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f))

groups = {}
for r in rows:
    groups.setdefault(r["g4"], []).append(r)

assert len(groups) == 5
assert all(len(v) == 801 for v in groups.values())

for values in groups.values():
    values.sort(key=lambda r: float(r["N"]))

reference = groups["1e-08"]
for g, values in groups.items():
    for a, b in zip(reference, values):
        assert abs(float(a["N"]) - float(b["N"])) < 1e-12
        assert abs(float(a["x"]) - float(b["x"])) < 1e-10
        assert abs(float(a["phase_fraction"]) - float(b["phase_fraction"])) < 1e-13

def crossing(values, column, target):
    y0 = float(values[0][column])
    if y0 <= target:
        return 0.0, float(values[0]["x"])

    for i in range(1, len(values)):
        y1 = float(values[i][column])
        if y1 <= target:
            n0 = float(values[i-1]["N"])
            n1 = float(values[i]["N"])
            x0 = float(values[i-1]["x"])
            x1 = float(values[i]["x"])
            f = (math.log(target) - math.log(y0)) / (
                math.log(y1) - math.log(y0)
            )
            return n0 + f*(n1-n0), x0 + f*(x1-x0)
        y0 = y1

    return None, None

audit = []

for target in (1e-2, 1e-3, 1e-4, 1e-6, 1e-10, 1e-20, 1e-40):
    n, x = crossing(reference, "phase_fraction", target)
    assert n is not None
    audit.append({
        "diagnostic": "phase_fraction_crossing",
        "g4": "coupling_independent",
        "threshold": target,
        "N": n,
        "x": x,
        "value": target,
    })

for g4, values in sorted(groups.items(), key=lambda item: float(item[0])):
    n, x = crossing(values, "mtheta_over_H", 1.0)
    audit.append({
        "diagnostic": "mtheta_over_H_crossing",
        "g4": g4,
        "threshold": 1.0,
        "N": n,
        "x": x,
        "value": float(values[-1]["mtheta_over_H"]),
    })

with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=["diagnostic", "g4", "threshold", "N", "x", "value"],
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(audit)

print("========== PHASE-BARRIER CROSSINGS ==========")
for r in audit:
    if r["diagnostic"] == "phase_fraction_crossing":
        print(
            f"fraction <= {r['threshold']:.0e}: "
            f"N={r['N']:.9f}, x={r['x']:.9f}"
        )

print("\n========== ANGULAR MASS CROSSINGS ==========")
for r in audit:
    if r["diagnostic"] == "mtheta_over_H_crossing":
        print(
            f"g4={r['g4']}: N(mtheta/H <= 1)="
            f"{r['N']:.9f}; final mtheta/H={r['value']:.9e}"
        )

print("\nInitial phase fraction:", reference[0]["phase_fraction"])
print("Final phase fraction:", reference[-1]["phase_fraction"])
print("Initial N:", reference[0]["N"])
print("Final N:", reference[-1]["N"])
print("PASS: phase fraction is coupling-independent on the sampled background.")
print(f"CSV written: {out}")
