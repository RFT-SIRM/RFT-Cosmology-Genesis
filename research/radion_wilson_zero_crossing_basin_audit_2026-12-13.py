import csv
import math
from pathlib import Path

source = Path(
    "research/data/"
    "radion_wilson_twofield_zero_crossing_basin_scan_2026-12-13.csv"
)

with source.open(encoding="utf-8", newline="") as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 120

def key(g, d, s):
    return (format(g, ".12g"), round(d, 12), round(s, 12))

index = {}
for i, r in enumerate(rows):
    k = key(
        float(r["g4"]),
        float(r["initial_delta_theta"]),
        float(r["initial_speed_ratio"]),
    )
    assert k not in index
    index[k] = i

pairs = []
for i, r in enumerate(rows):
    g = float(r["g4"])
    d = float(r["initial_delta_theta"])
    s = float(r["initial_speed_ratio"])

    partner_d = (
        -math.pi if abs(abs(d) - math.pi) < 1e-9 else -d
    )
    partner = index.get(key(g, partner_d, -s))

    assert partner is not None
    if partner >= i:
        pairs.append((i, partner))

assert len(pairs) == 63

def residuals(group_pairs):
    phase = []
    z = []
    h = []
    x = []

    for i, j in group_pairs:
        a, b = rows[i], rows[j]

        ta = float(a["theta_at_zero_wrapped"])
        tb = float(b["theta_at_zero_wrapped"])
        phase.append(abs(math.atan2(math.sin(ta + tb), math.cos(ta + tb))))

        z.append(abs(float(a["Z_at_zero"]) + float(b["Z_at_zero"])))

        ha = float(a["H_at_zero_GeV"])
        hb = float(b["H_at_zero_GeV"])
        h.append(abs(ha - hb) / max(abs(ha), abs(hb), 1e-300))

        x.append(abs(float(a["x_at_zero"]) - float(b["x_at_zero"])))

    return max(phase), max(z), max(h), max(x)

summary = []

for g4 in sorted({float(r["g4"]) for r in rows}):
    group = [r for r in rows if float(r["g4"]) == g4]
    group_pairs = [
        (i, j) for i, j in pairs
        if float(rows[i]["g4"]) == g4
    ]

    assert len(group) == 40
    assert len(group_pairs) == 21
    assert all(r["status"] == "reached_first_zero" for r in group)
    assert all(float(r["H_at_zero_GeV"]) > 0 for r in group)

    phases = [
        float(r["theta_at_zero_wrapped"]) for r in group
    ]
    resultant = abs(
        sum(complex(math.cos(t), math.sin(t)) for t in phases)
        / len(phases)
    )
    circular_spread = math.sqrt(
        max(0.0, -2.0 * math.log(max(resultant, 1e-300)))
    )

    phase_err, z_err, h_err, x_err = residuals(group_pairs)

    closure = max(
        float(r["max_friedmann_closure_residual"]) for r in group
    )
    ray = max(
        float(r["max_raychaudhuri_relative_residual"]) for r in group
    )

    assert phase_err < 2e-6
    assert z_err < 2e-6
    assert h_err < 2e-6
    assert x_err < 2e-6
    assert closure < 2e-12
    assert ray < 2e-7

    summary.append({
        "g4": g4,
        "trajectories": len(group),
        "reflection_pairs": len(group_pairs),
        "all_reached_first_zero": True,
        "all_H_positive": True,
        "circular_resultant": resultant,
        "circular_spread_rad": circular_spread,
        "max_reflection_phase_residual_rad": phase_err,
        "max_reflection_Z_sum": z_err,
        "max_reflection_relative_H_mismatch": h_err,
        "max_reflection_x_mismatch": x_err,
        "max_friedmann_closure": closure,
        "max_raychaudhuri_residual": ray,
        "minimum_H_at_zero_GeV": min(
            float(r["H_at_zero_GeV"]) for r in group
        ),
        "maximum_H_at_zero_GeV": max(
            float(r["H_at_zero_GeV"]) for r in group
        ),
    })

out = Path(
    "research/data/"
    "radion_wilson_zero_crossing_basin_audit_2026-12-13.csv"
)

with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(summary[0]),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(summary)

print("PASS: 120 trajectories")
print("PASS: 63 reflection pairs")
print("PASS: all trajectories reached V=0 with H>0")

for r in summary:
    print(
        f"g4={r['g4']:.8e} "
        f"R={r['circular_resultant']:.9e} "
        f"spread={r['circular_spread_rad']:.9e} "
        f"phase_sym={r['max_reflection_phase_residual_rad']:.3e} "
        f"Friedmann={r['max_friedmann_closure']:.3e} "
        f"Raychaudhuri={r['max_raychaudhuri_residual']:.3e}"
    )

print("PASS: all reflection and constraint audits")
print(f"CSV written: {out}")
