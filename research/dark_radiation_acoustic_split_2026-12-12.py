import csv
import math
from pathlib import Path

from scipy.integrate import quad

H0 = 67.36
C_LIGHT = 299792.458
h = H0 / 100.0

OMEGA_B_H2 = 0.02237
OMEGA_C_H2 = 0.1200
N_EFF = 3.046
Z_STAR = 1089.92

OMEGA_B = OMEGA_B_H2 / h**2
OMEGA_M = (OMEGA_B_H2 + OMEGA_C_H2) / h**2
OMEGA_GAMMA = 2.469e-5 / h**2
OMEGA_NU = OMEGA_GAMMA * 0.22710731766 * N_EFF

LEVEL = 1
THETA = math.pi
EPSILON = 0.01


def invariant(level: int, theta: float) -> float:
    if level < 1:
        raise ValueError("The refinement level must be >= 1.")
    return (
        -16.0
        * (3.0 ** (level - 1) + 1.0)
        / (3.0 ** (level + 1) + 3.0)
        * math.sin(theta / 2.0) ** 2
    )


def e2(z: float, q_background: float) -> float:
    omega_lambda = (
        1.0 - OMEGA_M - OMEGA_NU
        - q_background * OMEGA_GAMMA
    )
    zp1 = 1.0 + z
    return (
        OMEGA_M * zp1**3
        + (OMEGA_NU + q_background * OMEGA_GAMMA) * zp1**4
        + omega_lambda
    )


def baryon_photon_ratio(z: float, q_photons: float) -> float:
    return (
        3.0 * OMEGA_B
        / (4.0 * q_photons * OMEGA_GAMMA * (1.0 + z))
    )


def calculate(q_background: float, q_photons: float) -> dict:
    def hubble(z: float) -> float:
        value = e2(z, q_background)
        if value <= 0:
            raise ValueError(f"Non-positive E^2 at z={z}: {value}")
        return H0 * math.sqrt(value)

    def sound_speed(z: float) -> float:
        ratio = baryon_photon_ratio(z, q_photons)
        return C_LIGHT / math.sqrt(3.0 * (1.0 + ratio))

    rs = quad(
        lambda z: sound_speed(z) / hubble(z),
        Z_STAR,
        math.inf,
        epsabs=1e-10,
        epsrel=1e-12,
        limit=500,
    )[0]

    chi = quad(
        lambda z: C_LIGHT / hubble(z),
        0.0,
        Z_STAR,
        epsabs=1e-9,
        epsrel=1e-12,
        limit=500,
    )[0]

    return {
        "r_s_Mpc": rs,
        "chi_Mpc": chi,
        "theta_s_rad": rs / chi,
        "R_zstar": baryon_photon_ratio(Z_STAR, q_photons),
    }


def main() -> None:
    inv = invariant(LEVEL, THETA)
    q = 1.0 + EPSILON * inv

    scenarios = [
        ("standard", 1.0, 1.0),
        ("pass1_q_in_H_and_R", q, q),
        ("weyl_background_q_in_H_only", q, 1.0),
    ]

    results = []
    for name, q_background, q_photons in scenarios:
        result = calculate(q_background, q_photons)
        result.update({
            "scenario": name,
            "q_background": q_background,
            "q_photons": q_photons,
        })
        results.append(result)

    baseline = results[0]
    for row in results:
        row["theta_s_shift_percent"] = (
            100.0
            * (row["theta_s_rad"] / baseline["theta_s_rad"] - 1.0)
        )

    pass1 = results[1]
    weyl = results[2]

    if not math.isclose(
        pass1["chi_Mpc"], weyl["chi_Mpc"],
        rel_tol=1e-12, abs_tol=1e-9
    ):
        raise ArithmeticError("The two modified-background distances differ.")

    if not math.isclose(
        weyl["R_zstar"], baseline["R_zstar"],
        rel_tol=1e-12, abs_tol=1e-12
    ):
        raise ArithmeticError("The Weyl-only baryon-photon ratio changed.")

    expected_pass1_R = baseline["R_zstar"] / q
    if not math.isclose(
        pass1["R_zstar"], expected_pass1_R,
        rel_tol=1e-12, abs_tol=1e-12
    ):
        raise ArithmeticError("The Pass-1 baryon-photon scaling is inconsistent.")

    if math.isclose(
        pass1["r_s_Mpc"], weyl["r_s_Mpc"],
        rel_tol=1e-12, abs_tol=1e-12
    ):
        raise ArithmeticError("The two acoustic sound horizons unexpectedly agree.")

    out = Path(
        "research/data/dark_radiation_acoustic_split_2026-12-12.csv"
    )
    out.parent.mkdir(parents=True, exist_ok=True)

    columns = [
        "scenario",
        "q_background",
        "q_photons",
        "r_s_Mpc",
        "chi_Mpc",
        "theta_s_rad",
        "theta_s_shift_percent",
        "R_zstar",
    ]

    with out.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(
            file, fieldnames=columns, lineterminator="\n"
        )
        writer.writeheader()
        for row in results:
            writer.writerow({key: row[key] for key in columns})

    print(f"level = {LEVEL}, theta = {THETA:.12f}")
    print(f"epsilon = {EPSILON:.8f}")
    print(f"I_m(theta) = {inv:.12f}")
    print(f"q = {q:.12f}")

    print("\nACOUSTIC COMPARISON")
    for row in results:
        print(
            f"{row['scenario']}: "
            f"r_s={row['r_s_Mpc']:.9f} Mpc, "
            f"chi={row['chi_Mpc']:.9f} Mpc, "
            f"theta_s={row['theta_s_rad']:.12f}, "
            f"shift={row['theta_s_shift_percent']:+.8f}%, "
            f"R_star={row['R_zstar']:.12f}"
        )

    difference = (
        weyl["theta_s_shift_percent"]
        - pass1["theta_s_shift_percent"]
    )
    print(
        "\nDifference in angular-scale shift "
        f"(Weyl minus Pass-1): {difference:+.8f} percentage points"
    )
    print(f"CSV written: {out}")
    print("PASS: same H(z), distinct baryon-photon sound speed.")


if __name__ == "__main__":
    main()
