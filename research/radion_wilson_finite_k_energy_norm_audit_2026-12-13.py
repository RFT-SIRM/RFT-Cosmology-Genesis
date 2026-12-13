import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

DATA = Path("research/data")
SOURCE = DATA / "radion_wilson_finite_k_transverse_profile_2026-12-13.csv"

SUMMARY_OUT = DATA / "radion_wilson_finite_k_energy_norm_summary_2026-12-13.csv"
PROFILE_OUT = DATA / "radion_wilson_finite_k_energy_norm_profile_2026-12-13.csv"
REPORT_OUT = Path("research/issue11_finite_k_energy_norm_audit_2026-12-13.md")

with SOURCE.open(newline="", encoding="utf-8") as f:
    source_rows = list(csv.DictReader(f))

assert len(source_rows) == 20 * 3201, (
    f"Expected {20 * 3201} finite-k profile rows, got {len(source_rows)}"
)

required = [
    "g4",
    "k_over_aH_final_target",
    "N",
    "H_GeV",
    "k_over_aH",
    "entropy_frequency2_over_H2",
    "epsilon_H",
    "entropy_transfer_matrix_11",
    "entropy_transfer_matrix_12",
    "entropy_transfer_matrix_21",
    "entropy_transfer_matrix_22",
]
missing = [x for x in required if x not in source_rows[0]]
assert not missing, f"Missing finite-k profile fields: {missing}"

groups = defaultdict(list)
for row in source_rows:
    key = (
        float(row["g4"]),
        float(row["k_over_aH_final_target"]),
    )
    groups[key].append(row)

assert len(groups) == 20

summary_rows = []
energy_profile_rows = []

# Existing independent k=0 energy audit values in the research archive.
# These check the normalization and the energy convention.
prior_final_reference = {
    (1e-8, 0.0): 5.761613707280854e-05,
    (1e-7, 0.0): 1.9159696096826198e-05,
}

for key in sorted(groups):
    g4, k_target = key
    rows = sorted(groups[key], key=lambda r: float(r["N"]))
    assert len(rows) == 3201, (key, len(rows))

    N = np.array([float(r["N"]) for r in rows])
    H = np.array([float(r["H_GeV"]) for r in rows])
    K = np.array([float(r["k_over_aH"]) for r in rows])
    epsilon = np.array([float(r["epsilon_H"]) for r in rows])
    frequency2 = np.array([
        float(r["entropy_frequency2_over_H2"]) for r in rows
    ])

    assert np.all(np.diff(N) > 0.0)
    assert np.all(H > 0.0)
    assert np.all(np.isfinite(H))
    assert np.all(frequency2 > 0.0), (
        f"Non-positive oscillator frequency squared for {key}: "
        f"{np.min(frequency2)}"
    )

    H0 = float(H[0])
    W = np.sqrt(frequency2)
    W0 = float(W[0])

    energy_sigma_max = np.empty(len(rows))
    energy_sigma_min = np.empty(len(rows))
    energy_gain_max = np.empty(len(rows))
    energy_gain_min = np.empty(len(rows))

    canonical_sigma_max = np.empty(len(rows))
    canonical_sigma_min = np.empty(len(rows))
    canonical_determinant = np.empty(len(rows))

    reduced_frequency2 = (
        frequency2 - 2.25 + 1.5 * epsilon
    )

    initial_energy_inverse = np.diag([1.0 / W0, 1.0])
    canonical_initial_inverse = np.array([
        [1.0, 0.0],
        [-1.5, 1.0],
    ])

    for i, row in enumerate(rows):
        transfer_Q = np.array([
            [
                float(row["entropy_transfer_matrix_11"]),
                float(row["entropy_transfer_matrix_12"]),
            ],
            [
                float(row["entropy_transfer_matrix_21"]),
                float(row["entropy_transfer_matrix_22"]),
            ],
        ])

        # Instantaneous physical energy-density metric:
        # E = 1/2 H^2 (Q_N^2 + W^2 Q^2).
        energy_metric = np.diag([float(W[i]), 1.0])
        energy_transfer = (
            energy_metric @ transfer_Q @ initial_energy_inverse
        )

        sv = np.linalg.svd(energy_transfer, compute_uv=False)
        energy_sigma_max[i] = sv[0]
        energy_sigma_min[i] = sv[-1]

        hubble_ratio = float(H[i] / H0)
        energy_gain_max[i] = hubble_ratio * sv[0]
        energy_gain_min[i] = hubble_ratio * sv[-1]

        # Canonical variable v = a^(3/2) Q and momentum p_v = dv/dt.
        # The second component is scaled by the fixed reference H0.
        a_ratio_32 = math.exp(1.5 * float(N[i] - N[0]))
        C = a_ratio_32 * np.array([
            [1.0, 0.0],
            [1.5 * hubble_ratio, hubble_ratio],
        ])

        canonical_transfer = (
            C @ transfer_Q @ canonical_initial_inverse
        )
        canonical_sv = np.linalg.svd(
            canonical_transfer,
            compute_uv=False,
        )
        canonical_sigma_max[i] = canonical_sv[0]
        canonical_sigma_min[i] = canonical_sv[-1]
        canonical_determinant[i] = np.linalg.det(canonical_transfer)

        energy_profile_rows.append({
            "g4": g4,
            "K_end_target": k_target,
            "N": float(N[i]),
            "H_over_H0": hubble_ratio,
            "K": float(K[i]),
            "frequency2_over_H2": float(frequency2[i]),
            "frequency_over_H": float(W[i]),
            "epsilon_H": float(epsilon[i]),
            "reduced_frequency2_over_H2": float(reduced_frequency2[i]),
            "energy_transfer_sigma_max": float(sv[0]),
            "energy_transfer_sigma_min": float(sv[-1]),
            "sqrt_physical_energy_density_gain_max": float(energy_gain_max[i]),
            "sqrt_physical_energy_density_gain_min": float(energy_gain_min[i]),
            "canonical_v_transfer_sigma_max": float(canonical_sv[0]),
            "canonical_v_transfer_sigma_min": float(canonical_sv[-1]),
            "canonical_v_transfer_determinant": float(
                canonical_determinant[i]
            ),
        })

    assert abs(energy_gain_max[0] - 1.0) < 2e-8, (
        key, energy_gain_max[0]
    )
    assert abs(canonical_determinant[0] - 1.0) < 2e-8

    i_peak = int(np.argmax(energy_gain_max))
    post_cut = np.flatnonzero(N >= 0.05)
    assert len(post_cut) > 0
    i_post = int(post_cut[np.argmax(energy_gain_max[post_cut])])

    i_canonical_peak = int(np.argmax(canonical_sigma_max))

    growth_indices = np.flatnonzero(
        (N > N[0] + 1e-12)
        & (energy_gain_max > 1.0 + 1e-6)
    )
    first_growth_N = (
        float(N[growth_indices[0]])
        if len(growth_indices)
        else float("nan")
    )

    det_residual = float(
        np.max(np.abs(canonical_determinant - 1.0))
    )
    assert det_residual <= 2e-6, (key, det_residual)

    summary = {
        "g4": g4,
        "K_end_target": k_target,
        "grid_points": len(rows),
        "initial_frequency_over_H": W0,
        "min_frequency2_over_H2": float(np.min(frequency2)),
        "min_reduced_frequency2_over_H2": float(np.min(reduced_frequency2)),
        "max_reduced_frequency2_over_H2": float(np.max(reduced_frequency2)),
        "fraction_reduced_frequency2_negative": float(
            np.mean(reduced_frequency2 < 0.0)
        ),
        "max_sqrt_physical_energy_density_gain": float(
            energy_gain_max[i_peak]
        ),
        "N_at_max_energy_gain": float(N[i_peak]),
        "K_at_max_energy_gain": float(K[i_peak]),
        "max_energy_gain_after_N_0p05": float(
            energy_gain_max[i_post]
        ),
        "N_at_max_energy_gain_after_N_0p05": float(N[i_post]),
        "final_sqrt_physical_energy_density_gain": float(
            energy_gain_max[-1]
        ),
        "minimum_energy_gain": float(np.min(energy_gain_min)),
        "first_N_energy_gain_above_1_plus_1e-6": first_growth_N,
        "max_coordinate_sigma_Q": max(
            float(r["entropy_transfer_standard_basis_max_singular"])
            for r in rows
        ),
        "max_canonical_v_squeeze": float(
            canonical_sigma_max[i_canonical_peak]
        ),
        "N_at_max_canonical_v_squeeze": float(
            N[i_canonical_peak]
        ),
        "canonical_v_final_sigma_max": float(canonical_sigma_max[-1]),
        "canonical_v_final_sigma_min": float(canonical_sigma_min[-1]),
        "canonical_v_max_abs_det_minus_1": det_residual,
    }
    summary_rows.append(summary)

# Compare final k=0 energy gains with the previously archived independent audit.
reference_errors = []
for key, expected in prior_final_reference.items():
    actual_row = next(
        r for r in summary_rows
        if float(r["g4"]) == key[0] and float(r["K_end_target"]) == key[1]
    )
    actual = float(actual_row["final_sqrt_physical_energy_density_gain"])
    relative = abs(actual - expected) / expected
    reference_errors.append(relative)
    print(
        f"Prior energy cross-check g4={key[0]:.1e}: "
        f"new={actual:.12e}, archived={expected:.12e}, rel={relative:.3e}"
    )

max_reference_error = max(reference_errors)
if max_reference_error > 5e-3:
    raise ArithmeticError(
        "Independent prior energy audit mismatch: "
        f"{max_reference_error}"
    )

# All computed quantities must be finite.
for row in summary_rows:
    for name, value in row.items():
        if isinstance(value, float) and math.isfinite(value) is False:
            if name != "first_N_energy_gain_above_1_plus_1e-6":
                raise ArithmeticError(f"Non-finite summary field: {name}={value}")

for row in energy_profile_rows:
    for name, value in row.items():
        if isinstance(value, float) and not math.isfinite(value):
            raise ArithmeticError(f"Non-finite energy profile field: {name}={value}")

with SUMMARY_OUT.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(summary_rows[0].keys()),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(summary_rows)

with PROFILE_OUT.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(energy_profile_rows[0].keys()),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(energy_profile_rows)

lines = [
    "# Finite-k transverse-mode energy and canonical transfer audit",
    "",
    "**Date:** 2026-12-13",
    "**Scope:** classical isolated entropy-mode equation on the straight `theta = pi` background.",
    "",
    "## Energy norm",
    "",
    "The quadratic physical energy density of the canonical entropy oscillator is",
    "",
    "`E_s = 1/2 * H^2 * (Q_{s,N}^2 + W^2 Q_s^2)`,",
    "",
    "where",
    "",
    "`W^2 = k^2/(a^2 H^2) + m_s^2/H^2`.",
    "",
    "For the transfer matrix `T_Q` in the standard initial coordinates `(Q_s, Q_{s,N})`,",
    "the maximum square-root energy-density gain is",
    "",
    "`G_E = (H/H0) * sigma_max(D(N) T_Q D(0)^(-1))`,",
    "",
    "`D(N) = diag(W(N), 1)`.",
    "",
    "This is an instantaneous classical energy-density norm. It is not a quantum-vacuum",
    "normalization and is not an asymptotic stability theorem.",
    "",
    "## Resolution and cross-checks",
    "",
    f"- Coupling/K trajectories: {len(summary_rows)}.",
    f"- Samples per trajectory: 3201.",
    f"- Total energy-profile samples: {len(energy_profile_rows)}.",
    f"- Maximum relative discrepancy against the archived k=0 energy audit: `{max_reference_error:.6e}`.",
    "",
    "The archived k=0 endpoint values for `g4=1e-8` and `g4=1e-7` are reproduced",
    "as an independent normalization check.",
    "",
    "## Finite-k results",
    "",
    "| g4 | K_end | max energy gain | N at max | max after N=0.05 | final energy gain |",
    "|---:|---:|---:|---:|---:|---:|",
]

for r in summary_rows:
    lines.append(
        f"| `{float(r['g4']):.1e}` "
        f"| `{float(r['K_end_target']):g}` "
        f"| {float(r['max_sqrt_physical_energy_density_gain']):.8e} "
        f"| {float(r['N_at_max_energy_gain']):.6f} "
        f"| {float(r['max_energy_gain_after_N_0p05']):.8e} "
        f"| {float(r['final_sqrt_physical_energy_density_gain']):.8e} |"
    )

lines += [
    "",
    "## Canonical variable",
    "",
    "The frictionless variable `v = a^(3/2) Q_s` obeys",
    "",
    "`v_ddot + Omega_v^2 v = 0`,",
    "",
    "with",
    "",
    "`Omega_v^2/H^2 = W^2 - 9/4 + 3 epsilon_H/2`.",
    "",
    "The transfer matrix in `(v, v_dot/H0)` is checked to have determinant one.",
    "This verifies preservation of the canonical two-dimensional symplectic area.",
    "Its singular values describe squeezing in the stated fixed reference scaling.",
    "",
    "| g4 | K_end | min Omega_v^2/H^2 | fraction of samples with Omega_v^2 < 0 | max canonical squeeze |",
    "|---:|---:|---:|---:|---:|",
]

for r in summary_rows:
    lines.append(
        f"| `{float(r['g4']):.1e}` "
        f"| `{float(r['K_end_target']):g}` "
        f"| {float(r['min_reduced_frequency2_over_H2']):.8e} "
        f"| {float(r['fraction_reduced_frequency2_negative']):.6f} "
        f"| {float(r['max_canonical_v_squeeze']):.8e} |"
    )

lines += [
    "",
    "## Limits",
    "",
    "This calculation uses the already derived linear entropy-mode equation and the",
    "prescribed `r=0.005` background. It does not include metric/adiabatic/radiation",
    "perturbation coupling, higher KK fluctuations, a quantum initial state, or a",
    "Boltzmann/CMB calculation. A negative `Omega_v^2` after removal of friction is",
    "not, by itself, a tachyonic instability of the original damped equation.",
    "",
    "The finite grid and finite integration interval do not establish global or",
    "asymptotic stability.",
    "",
    "## Artifacts",
    "",
    "- `research/radion_wilson_finite_k_transverse_2026-12-13.py`",
    "- `research/radion_wilson_finite_k_energy_norm_audit_2026-12-13.py`",
    "- `research/data/radion_wilson_finite_k_transverse_profile_2026-12-13.csv`",
    "- `research/data/radion_wilson_finite_k_energy_norm_summary_2026-12-13.csv`",
    "- `research/data/radion_wilson_finite_k_energy_norm_profile_2026-12-13.csv`",
]

REPORT_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")

print("\nENERGY-NORM AUDIT PASSED")
print("Trajectories:", len(summary_rows))
print("Energy profile samples:", len(energy_profile_rows))
print("Prior k=0 energy cross-check relative error:", max_reference_error)
print("Maximum canonical determinant residual:", max(
    float(r["canonical_v_max_abs_det_minus_1"]) for r in summary_rows
))
print("\nENERGY GAIN RESULTS")
for r in summary_rows:
    print(
        f"g4={float(r['g4']):.1e} "
        f"K={float(r['K_end_target']):g} "
        f"max_gain={float(r['max_sqrt_physical_energy_density_gain']):.8e} "
        f"N_peak={float(r['N_at_max_energy_gain']):.6f} "
        f"post_0.05={float(r['max_energy_gain_after_N_0p05']):.8e} "
        f"final={float(r['final_sqrt_physical_energy_density_gain']):.8e} "
        f"max_v_squeeze={float(r['max_canonical_v_squeeze']):.8e}"
    )

print("\nFiles written:")
print(SUMMARY_OUT)
print(PROFILE_OUT)
print(REPORT_OUT)
