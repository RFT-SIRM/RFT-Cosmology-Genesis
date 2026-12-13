import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

SOURCE = Path("research/radion_wilson_transverse_stability_2026-12-12.py")
spec = importlib.util.spec_from_file_location("transverse_reference", SOURCE)
transverse = importlib.util.module_from_spec(spec)
if spec is None or spec.loader is None:
    raise RuntimeError("Cannot load the established transverse-mode solver.")
spec.loader.exec_module(transverse)

R = transverse.R
G4_VALUES = transverse.G4_VALUES
K_END_TARGETS = (0.0, 0.1, 1.0, 10.0)
AMP = transverse.INITIAL_AMPLITUDE
GRID_SIZE = max(3201, transverse.GRID_SIZE)
RTOL = 1e-9
ATOL = 1e-13

background, x_lower, x_upper, u_lower, u_upper = (
    transverse.prepare_background()
)
u_grid = np.linspace(u_lower, u_upper, GRID_SIZE)
bg_rows = [
    transverse.background_at(float(u), background)
    for u in u_grid
]

N_grid = np.array([b["N"] for b in bg_rows], dtype=float)
X_grid = np.array([b["X"] for b in bg_rows], dtype=float)

if not np.all(np.diff(N_grid) > 0):
    raise ArithmeticError("Background e-fold coordinate is not increasing.")
if np.any(X_grid <= 0):
    raise ArithmeticError("The chosen background is not monotonically expanding.")

def hubble(b):
    w, *_ = transverse.frw.W_data(b["x"], R)
    potential = transverse.frw.POTENTIAL_SCALE * w
    value = potential / (
        3.0 * transverse.frw.M4**2 * b["Y"]**2
    )
    if not math.isfinite(value) or value <= 0:
        raise ArithmeticError("Non-positive H^2 on the reference background.")
    return math.sqrt(value)

H_grid = np.array([hubble(b) for b in bg_rows], dtype=float)
N0 = float(N_grid[0])
N1 = float(N_grid[-1])
H0 = float(H_grid[0])
H1 = float(H_grid[-1])
min_du_dN = float(np.min(2.0 * X_grid))

# Convert the two integrated entropy solutions to the standard
# initial coordinates (Q_s, Q_{s,N}).
ENTROPY_INITIAL_BASIS_INVERSE = np.array([
    [1.0, 0.0],
    [2.0 * float(bg_rows[0]["X"]), 1.0],
], dtype=float)

# High-resolution independent quadrature for the Liouville determinant.
WRONSKIAN_REFINEMENT = 10
u_w_grid = np.linspace(
    u_lower,
    u_upper,
    (GRID_SIZE - 1) * WRONSKIAN_REFINEMENT + 1,
)
bg_w_rows = [
    transverse.background_at(float(u), background)
    for u in u_w_grid
]
N_w_grid = np.array([b["N"] for b in bg_w_rows], dtype=float)
gamma_w_grid = np.array(
    [3.0 - b["epsilon_H"] for b in bg_w_rows],
    dtype=float,
)

if not np.all(np.diff(N_w_grid) > 0.0):
    raise ArithmeticError("Liouville quadrature grid is not increasing.")

if not np.allclose(
    N_w_grid[::WRONSKIAN_REFINEMENT],
    N_grid,
    rtol=0.0,
    atol=1e-12,
):
    raise ArithmeticError("Liouville grid does not align with output grid.")

damping_integral_w = np.concatenate((
    np.array([0.0]),
    np.cumsum(
        0.5
        * (gamma_w_grid[1:] + gamma_w_grid[:-1])
        * np.diff(N_w_grid)
    ),
))
WRONSKIAN_EXPECTED_DETERMINANT_GRID = np.exp(
    -damping_integral_w[::WRONSKIAN_REFINEMENT]
)

if len(WRONSKIAN_EXPECTED_DETERMINANT_GRID) != GRID_SIZE:
    raise ArithmeticError("Unexpected Liouville determinant grid size.")

initial_state = np.array([
    AMP, 0.0, AMP, -2.0 * float(bg_rows[0]["X"]) * AMP,
    0.0, AMP, 0.0, AMP,
], dtype=float)

def mode_coefficients(u, g4, kappa_initial):
    b = transverse.background_at(float(u), background)
    H = hubble(b)
    k_ratio = (
        kappa_initial
        * math.exp(-(b["N"] - N0))
        * H0 / H
    )
    angular_mass = (g4 * b["A"])**2
    entropy_mass = angular_mass + b["geometry_term"]

    return (
        b, H, k_ratio, angular_mass, entropy_mass,
        3.0 - 4.0 * b["X"] - b["epsilon_H"],
        3.0 - b["epsilon_H"],
        2.0 * b["X"],
    )

def integrate_mode(g4, kappa_initial, max_step, rtol=RTOL, atol=ATOL):
    def rhs(u, state):
        (
            b, H, k_ratio, angular_mass, entropy_mass,
            theta_friction, entropy_friction, du_dN,
        ) = mode_coefficients(u, g4, kappa_initial)

        k2 = k_ratio**2
        derivative = np.zeros(8, dtype=float)

        for offset in (0, 4):
            theta = state[offset]
            theta_n = state[offset + 1]
            Q = state[offset + 2]
            Q_n = state[offset + 3]

            derivative[offset] = theta_n / du_dN
            derivative[offset + 1] = (
                -theta_friction * theta_n
                - (angular_mass + k2) * theta
            ) / du_dN

            derivative[offset + 2] = Q_n / du_dN
            derivative[offset + 3] = (
                -entropy_friction * Q_n
                - (entropy_mass + k2) * Q
            ) / du_dN

        return derivative

    solution = solve_ivp(
        rhs,
        (float(u_grid[0]), float(u_grid[-1])),
        initial_state,
        method="DOP853",
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        dense_output=True,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    states = solution.sol(u_grid)
    return solution, states

def transfer_singular_value(states, first, second, initial_basis_inverse=None):
    matrix = np.array([
        [states[first, -1], states[second, -1]],
        [states[first + 1, -1], states[second + 1, -1]],
    ]) / AMP
    if initial_basis_inverse is not None:
        matrix = matrix @ initial_basis_inverse
    return float(np.linalg.svd(matrix, compute_uv=False)[0])

def first_horizon_crossing(k_values):
    if not np.any(k_values >= 1.0):
        return float("nan")
    indices = np.flatnonzero(k_values >= 1.0)
    i = int(indices[0])
    if i == 0:
        return N0
    left = math.log(float(k_values[i - 1]))
    right = math.log(float(k_values[i]))
    if right == left:
        return float(N_grid[i])
    fraction = -left / (right - left)
    return float(N_grid[i - 1] + fraction * (N_grid[i] - N_grid[i - 1]))

summary_rows = []
profile_rows = []
max_zero_mode_residual = 0.0

print("FINITE-K RADION-WILSON TRANSVERSE PERTURBATIONS")
print(f"r = {R}")
print(f"x interval = [{x_lower:.9f}, {x_upper:.9f}]")
print(f"N interval = [{N0:.9f}, {N1:.9f}]")
print(f"H interval = [{H0:.9e}, {H1:.9e}] GeV")
print("k/(aH) targets at final time:", K_END_TARGETS)

for g4 in G4_VALUES:
    reference_states = transverse.integrate_transverse(
        g4, background, u_grid, x_lower
    )

    for k_end_target in K_END_TARGETS:
        if k_end_target == 0:
            kappa_initial = 0.0
            max_k = 0.0
            max_step = transverse.MAX_STEP
        else:
            kappa_initial = (
                k_end_target
                * math.exp(N1 - N0)
                * H1 / H0
            )
            k_grid = (
                kappa_initial
                * np.exp(-(N_grid - N0))
                * H0 / H_grid
            )
            max_k = float(np.max(k_grid))
            max_step = min(
                transverse.MAX_STEP,
                0.1 * min_du_dN / max(max_k, 1e-12),
            )

        solution, states = integrate_mode(
            float(g4), float(kappa_initial), float(max_step)
        )

        convergence_relative = float("nan")
        if k_end_target == 10.0:
            refined_solution, refined_states = integrate_mode(
                float(g4),
                float(kappa_initial),
                float(max_step) / 2.0,
                rtol=RTOL / 10.0,
                atol=ATOL / 10.0,
            )
            convergence_relative = float(
                np.max(np.abs(states - refined_states))
                / max(AMP, float(np.max(np.abs(refined_states))))
            )
            print(
                f"  high-k refinement residual = {convergence_relative:.6e}",
                flush=True,
            )
            if (
                not np.isfinite(convergence_relative)
                or convergence_relative > 2e-6
            ):
                raise ArithmeticError(
                    f"K_end=10 convergence failed for g4={g4}: "
                    f"{convergence_relative}"
                )

        identity_errors = []
        for i, b in enumerate(bg_rows):
            scale = x_lower / b["x"]
            X = b["X"]
            for offset in (0, 4):
                theta = states[offset, i]
                theta_n = states[offset + 1, i]
                Q = states[offset + 2, i]
                Q_n = states[offset + 3, i]
                identity_errors.append(abs(Q - scale * theta))
                identity_errors.append(
                    abs(Q_n - scale * (theta_n - 2.0 * X * theta))
                )

        identity_scale = max(
            AMP, float(np.max(np.abs(states)))
        )
        identity_relative = max(identity_errors) / identity_scale

        # Fundamental matrix in the standard initial entropy basis.
        entropy_sigma_max_profile = np.empty(GRID_SIZE, dtype=float)
        entropy_sigma_min_profile = np.empty(GRID_SIZE, dtype=float)
        entropy_determinant_profile = np.empty(GRID_SIZE, dtype=float)
        entropy_transfer_matrix_profile = np.empty(
            (GRID_SIZE, 2, 2), dtype=float
        )

        for i in range(GRID_SIZE):
            fundamental = np.array([
                [states[2, i], states[6, i]],
                [states[3, i], states[7, i]],
            ], dtype=float) / AMP

            transfer = fundamental @ ENTROPY_INITIAL_BASIS_INVERSE
            singular_values = np.linalg.svd(
                transfer,
                compute_uv=False,
            )

            entropy_sigma_max_profile[i] = singular_values[0]
            entropy_sigma_min_profile[i] = singular_values[-1]
            entropy_determinant_profile[i] = np.linalg.det(transfer)
            entropy_transfer_matrix_profile[i, :, :] = transfer

        expected_det = WRONSKIAN_EXPECTED_DETERMINANT_GRID
        wronskian_relative_profile = (
            np.abs(entropy_determinant_profile - expected_det)
            / np.maximum(np.abs(expected_det), 1e-300)
        )
        wronskian_max_relative_residual = float(
            np.max(wronskian_relative_profile)
        )

        if (
            not np.isfinite(wronskian_max_relative_residual)
            or wronskian_max_relative_residual > 2e-6
        ):
            raise ArithmeticError(
                "Wronskian-Liouville identity failed: "
                f"{wronskian_max_relative_residual}"
            )

        k_profile = np.zeros(GRID_SIZE)
        angular_frequency = np.zeros(GRID_SIZE)
        entropy_frequency = np.zeros(GRID_SIZE)

        for i, u in enumerate(u_grid):
            b, H, k_ratio, angular_mass, entropy_mass, *_ = (
                mode_coefficients(float(u), float(g4), float(kappa_initial))
            )
            k_profile[i] = k_ratio
            angular_frequency[i] = k_ratio**2 + angular_mass
            entropy_frequency[i] = k_ratio**2 + entropy_mass

            profile_rows.append({
                "g4": g4,
                "k_over_aH_final_target": k_end_target,
                "N": b["N"],
                "x": b["x"],
                "H_GeV": H,
                "k_over_aH": k_ratio,
                "angular_frequency2_over_H2": angular_frequency[i],
                "entropy_frequency2_over_H2": entropy_frequency[i],
                "epsilon_H": float(b["epsilon_H"]),
                "entropy_transfer_matrix_11":
                    float(entropy_transfer_matrix_profile[i, 0, 0]),
                "entropy_transfer_matrix_12":
                    float(entropy_transfer_matrix_profile[i, 0, 1]),
                "entropy_transfer_matrix_21":
                    float(entropy_transfer_matrix_profile[i, 1, 0]),
                "entropy_transfer_matrix_22":
                    float(entropy_transfer_matrix_profile[i, 1, 1]),
                "entropy_transfer_standard_basis_max_singular":
                    float(entropy_sigma_max_profile[i]),
                "entropy_transfer_standard_basis_min_singular":
                    float(entropy_sigma_min_profile[i]),
                "entropy_transfer_standard_basis_determinant":
                    float(entropy_determinant_profile[i]),
                "entropy_transfer_wronskian_expected_determinant":
                    float(expected_det[i]),
                "entropy_transfer_wronskian_relative_residual":
                    float(wronskian_relative_profile[i]),
            })

        zero_mode_residual = float("nan")
        if k_end_target == 0:
            zero_mode_residual = float(
                np.max(np.abs(states - reference_states))
                / max(AMP, float(np.max(np.abs(reference_states))))
            )
            max_zero_mode_residual = max(
                max_zero_mode_residual, zero_mode_residual
            )
            if zero_mode_residual > 2e-6:
                raise ArithmeticError(
                    f"k=0 does not reproduce the old solver: {zero_mode_residual}"
                )

        row = {
            "g4": g4,
            "k_over_aH_final_target": k_end_target,
            "k_over_aH_initial": float(k_profile[0]),
            "k_over_aH_final": float(k_profile[-1]),
            "k_over_aH_max": float(np.max(k_profile)),
            "first_horizon_crossing_N": first_horizon_crossing(k_profile),
            "max_abs_theta_basis1_over_initial": float(
                np.max(np.abs(states[0])) / AMP
            ),
            "final_theta_basis1_over_initial": float(states[0, -1] / AMP),
            "max_abs_theta_basis2_over_initial": float(
                np.max(np.abs(states[4])) / AMP
            ),
            "final_theta_basis2_over_initial": float(states[4, -1] / AMP),
            "angular_transfer_max_singular": transfer_singular_value(
                states, 0, 4
            ),
            "max_abs_Q_basis1_over_initial": float(
                np.max(np.abs(states[2])) / AMP
            ),
            "final_Q_basis1_over_initial": float(states[2, -1] / AMP),
            "max_abs_Q_basis2_over_initial": float(
                np.max(np.abs(states[6])) / AMP
            ),
            "final_Q_basis2_over_initial": float(states[6, -1] / AMP),
            "entropy_transfer_standard_basis_max_singular":
                float(entropy_sigma_max_profile[-1]),
            "entropy_transfer_standard_basis_min_singular":
                float(entropy_sigma_min_profile[-1]),
            "entropy_transfer_standard_basis_determinant":
                float(entropy_determinant_profile[-1]),
            "entropy_transfer_standard_basis_max_sigma_over_interval":
                float(np.max(entropy_sigma_max_profile)),
            "entropy_transfer_standard_basis_min_sigma_over_interval":
                float(np.min(entropy_sigma_min_profile)),
            "entropy_transfer_wronskian_expected_determinant":
                float(expected_det[-1]),
            "entropy_transfer_wronskian_max_relative_residual":
                wronskian_max_relative_residual,
            "entropy_damping_min_3_minus_epsilon_H":
                float(np.min(gamma_w_grid)),
            "entropy_damping_max_3_minus_epsilon_H":
                float(np.max(gamma_w_grid)),
            "K_end_10_refinement_relative_residual": convergence_relative,
            "min_angular_frequency2_over_H2": float(
                np.min(angular_frequency)
            ),
            "min_entropy_frequency2_over_H2": float(
                np.min(entropy_frequency)
            ),
            "Q_theta_identity_relative_residual": identity_relative,
            "k0_reference_relative_residual": zero_mode_residual,
            "solver_steps": len(solution.t),
            "solver_function_evaluations": solution.nfev,
            "max_step_u": max_step,
        }
        summary_rows.append(row)

        print(
            f"g4={g4:.1e} K_end={k_end_target:5.2g} "
            f"K_initial={k_profile[0]:.3e} "
            f"K_max={np.max(k_profile):.3e} "
            f"Q_transfer_std={row['entropy_transfer_standard_basis_max_singular']:.6e} "
            f"refine={convergence_relative:.3e} "
            f"k0_check={zero_mode_residual:.3e}",
            flush=True,
        )

        if identity_relative > 2e-6:
            raise ArithmeticError(
                f"Q=f_theta*delta_theta identity failed: {identity_relative}"
            )

out_dir = Path("research/data")
out_dir.mkdir(parents=True, exist_ok=True)

summary_path = out_dir / "radion_wilson_finite_k_transverse_summary_2026-12-13.csv"
profile_path = out_dir / "radion_wilson_finite_k_transverse_profile_2026-12-13.csv"

for path, rows in (
    (summary_path, summary_rows),
    (profile_path, profile_rows),
):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

print("\n========== FINITE-K SUMMARY ==========")
print("trajectories:", len(summary_rows))
print("k=0 reference max relative residual:", max_zero_mode_residual)
print(
    "maximum Q=f_theta*delta_theta residual:",
    max(r["Q_theta_identity_relative_residual"] for r in summary_rows),
)
print("maximum solver function evaluations:", max(
    r["solver_function_evaluations"] for r in summary_rows
))
print("summary CSV:", summary_path)
print("profile CSV:", profile_path)
print("No Git commit or push performed.")
print("Scope: linear transverse modes on the straight theta=pi background.")
print("Not included: metric/adiabatic/radiation perturbation coupling or quantum vacuum normalization.")
