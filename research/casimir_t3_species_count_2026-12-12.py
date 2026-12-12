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
LEVEL = 1
THETA = math.pi

T_EV = T_GAMMA_K * K_B_EV_K
RHO_GAMMA = math.pi**2 / 15.0 * T_EV**4


def invariant(m: int, theta: float) -> float:
    if m < 1:
        raise ValueError("m must be >= 1")
    return (
        -16.0
        * (3.0 ** (m - 1) + 1.0)
        / (3.0 ** (m + 1) + 3.0)
        * math.sin(theta / 2.0) ** 2
    )


def casimir_density_abs(side_m: float) -> float:
    side_evinv = side_m / HBAR_C_EV_M
    return C3 / side_evinv**4


def main() -> None:
    inv = invariant(LEVEL, THETA)
    q = 1.0 + EPSILON * inv
    target_fraction = abs(q - 1.0)
    target_density = target_fraction * RHO_GAMMA

    required_side = (
        C3 / target_density
    ) ** 0.25 * HBAR_C_EV_M

    bounds = [
        ("Planck_2015_cubic_T3", 1.94 * CHI_REC_MPC),
        ("Petersen_circle_search_cubic_T3", 1.97 * CHI_REC_MPC),
    ]

    rows = []

    print(f"rho_gamma = {RHO_GAMMA:.12e} eV^4")
    print(f"I_m(theta) = {inv:.12f}")
    print(f"q = {q:.12f}")
    print(f"target fraction = {target_fraction:.12e}")
    print(f"target density = {target_density:.12e} eV^4")
    print(f"single-field matching side = {required_side:.12e} m")

    for name, side_mpc in bounds:
        side_m = side_mpc * MPC_M
        one_field = casimir_density_abs(side_m)
        fraction_gamma = one_field / RHO_GAMMA
        fraction_target = one_field / target_density
        required_fields = target_density / one_field
        length_ratio = side_m / required_side

        rows.append({
            "topology_bound": name,
            "chi_rec_Mpc": CHI_REC_MPC,
            "minimum_side_Mpc": side_mpc,
            "minimum_side_m": side_m,
            "single_scalar_abs_density_eV4": one_field,
            "single_scalar_fraction_of_photons": fraction_gamma,
            "target_fraction_of_photons": target_fraction,
            "single_scalar_fraction_of_target": fraction_target,
            "identical_real_periodic_scalars_required": required_fields,
            "length_ratio_bound_to_matching_length": length_ratio,
            "length_gap_orders": math.log10(length_ratio),
            "species_gap_orders": math.log10(required_fields),
        })

        print(f"\n{name}")
        print(f"L_min = {side_mpc:.9f} Mpc")
        print(f"|rho_C|/rho_gamma = {fraction_gamma:.12e}")
        print(f"|rho_C|/|rho_target| = {fraction_target:.12e}")
        print(f"N_required = {required_fields:.12e}")
        print(f"length ratio = {length_ratio:.12e}")
        print(f"length gap = {math.log10(length_ratio):.6f} orders")
        print(f"species gap = {math.log10(required_fields):.6f} orders")

    output = Path(
        "research/data/casimir_t3_species_count_2026-12-12.csv"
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
    print("PASS: single-field amplitude and multiplicity calculated.")


if __name__ == "__main__":
    main()
