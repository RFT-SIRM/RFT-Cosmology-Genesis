import csv
import math
from pathlib import Path

C3 = 0.837537
T_GAMMA_K = 2.7255
K_B_EV_K = 8.617333262e-5
HBAR_C_EV_M = 1.973269804e-7
MPC_M = 3.085677581491367e22

CHI_REC_MPC = 13894.151642738916
EPSILON = 0.01
THETA = math.pi
LEVELS = (1, 2, 3, 5, 10)

T_EV = T_GAMMA_K * K_B_EV_K
RHO_GAMMA_EV4 = math.pi**2 / 15.0 * T_EV**4


def invariant(level: int, theta: float) -> float:
    if level < 1:
        raise ValueError("Refinement level must be >= 1.")

    return (
        -16.0
        * (3.0 ** (level - 1) + 1.0)
        / (3.0 ** (level + 1) + 3.0)
        * math.sin(theta / 2.0) ** 2
    )


def casimir_density_ev4(side_m: float) -> float:
    if side_m <= 0:
        raise ValueError("Torus side length must be positive.")

    side_evinv = side_m / HBAR_C_EV_M
    return -C3 / side_evinv**4


def required_side_m(alpha: float) -> float:
    if alpha <= 0:
        raise ValueError("Target amplitude must be positive.")

    side_evinv = (
        C3 / (alpha * RHO_GAMMA_EV4)
    ) ** 0.25

    return side_evinv * HBAR_C_EV_M


def main() -> None:
    topology_bounds = {
        "Planck_2015_T3_99pct": 1.94 * CHI_REC_MPC,
        "circle_search_98.5pct_T3": 1.97 * CHI_REC_MPC,
    }

    rows = []
    print(f"T_gamma,0 = {T_GAMMA_K:.7f} K")
    print(f"rho_gamma,0 = {RHO_GAMMA_EV4:.12e} eV^4")
    print(f"Casimir coefficient C3 = {C3:.6f}")
    print(f"chi_rec = {CHI_REC_MPC:.9f} Mpc")

    for level in LEVELS:
        inv = invariant(level, THETA)
        q = 1.0 + EPSILON * inv
        alpha = abs(q - 1.0)
        side_required = required_side_m(alpha)

        print(
            f"\nm={level}: I={inv:.12f}, q={q:.12f}, "
            f"target fraction={alpha:.12e}, "
            f"L_required={side_required:.9e} m"
        )

        for bound_name, bound_mpc in topology_bounds.items():
            bound_m = bound_mpc * MPC_M
            rho_cas = abs(casimir_density_ev4(bound_m))
            fraction_gamma = rho_cas / RHO_GAMMA_EV4
            fraction_target = fraction_gamma / alpha

            rows.append({
                "level": level,
                "epsilon": EPSILON,
                "theta_rad": THETA,
                "invariant": inv,
                "q": q,
                "target_fraction_of_photons": alpha,
                "required_torus_side_m": side_required,
                "topology_bound": bound_name,
                "minimum_torus_side_Mpc": bound_mpc,
                "casimir_fraction_of_photon_density": fraction_gamma,
                "casimir_fraction_of_target": fraction_target,
                "identical_scalar_fields_needed": 1.0 / fraction_target,
                "length_gap_orders": math.log10(bound_m / side_required),
            })

    print("\nTOPOLOGY BOUNDS")
    for name, bound_mpc in topology_bounds.items():
        bound_m = bound_mpc * MPC_M
        rho_cas = abs(casimir_density_ev4(bound_m))
        fraction_gamma = rho_cas / RHO_GAMMA_EV4

        print(
            f"{name}: L_min={bound_mpc:.6f} Mpc, "
            f"|rho_C|/rho_gamma={fraction_gamma:.12e}"
        )

    output = Path(
        "research/data/casimir_t3_h4_amplitude_2026-12-12.csv"
    )
    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nCSV written: {output}")
    print("PASS: Casimir amplitude and topology scales calculated.")


if __name__ == "__main__":
    main()
