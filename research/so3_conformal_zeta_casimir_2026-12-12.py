import csv
import cmath
import math
from fractions import Fraction
from pathlib import Path

RADIUS = 2.0
XI_4D = 1.0 / 6.0
THETA_GRID = tuple(k * math.pi / 32 for k in range(1, 33))


def conformal_shift():
    scalar_curvature = 6.0 / RADIUS**2
    return scalar_curvature, XI_4D * scalar_curvature


def abel_sum_closed(theta, regulator):
    x = theta / 2.0
    z = regulator * cmath.exp(1j * theta)
    generating_function = (
        cmath.exp(1j * x)
        * (1.0 + 6.0 * z + z**2)
        / (4.0 * (1.0 - z)**3)
    )
    return generating_function.imag


def abel_sum_direct(theta, regulator, terms=2000):
    return math.fsum(
        regulator**j
        * (j + 0.5)**2
        * math.sin((j + 0.5) * theta)
        for j in range(terms)
    )


def abel_sum_limit(theta):
    x = theta / 2.0
    sine = math.sin(x)
    return -(2.0 - sine**2) / (8.0 * sine**3)


def phase_dependent_zeta(theta):
    x = theta / 2.0
    sine_squared = math.sin(x)**2
    return (2.0 - sine_squared) / (4.0 * sine_squared**2)


def equivariant_zeta_at_minus_half(theta):
    return -7.0 / 240.0 + phase_dependent_zeta(theta)


def h4_profile(theta):
    return math.sin(theta / 2.0)**2


def main():
    scalar_curvature, shift = conformal_shift()

    if not math.isclose(scalar_curvature, 1.5, abs_tol=1e-14):
        raise ArithmeticError("Unexpected scalar curvature.")

    if not math.isclose(shift, 0.25, abs_tol=1e-14):
        raise ArithmeticError("Unexpected conformal operator shift.")

    exact_scalar_zeta = Fraction(-7, 240)
    exact_scalar_casimir_energy = Fraction(-7, 480)

    exact_phase_half_pi = Fraction(3, 2)
    exact_phase_pi = Fraction(1, 4)

    exact_equivariant_half_pi = Fraction(353, 240)
    exact_equivariant_pi = Fraction(53, 240)

    if not math.isclose(
        phase_dependent_zeta(math.pi / 2),
        float(exact_phase_half_pi),
        rel_tol=1e-13,
        abs_tol=1e-13,
    ):
        raise ArithmeticError("Exact pi/2 value mismatch.")

    if not math.isclose(
        phase_dependent_zeta(math.pi),
        float(exact_phase_pi),
        rel_tol=1e-13,
        abs_tol=1e-13,
    ):
        raise ArithmeticError("Exact pi value mismatch.")

    if not math.isclose(
        equivariant_zeta_at_minus_half(math.pi / 2),
        float(exact_equivariant_half_pi),
        rel_tol=1e-13,
        abs_tol=1e-13,
    ):
        raise ArithmeticError("Equivariant pi/2 value mismatch.")

    if not math.isclose(
        equivariant_zeta_at_minus_half(math.pi),
        float(exact_equivariant_pi),
        rel_tol=1e-13,
        abs_tol=1e-13,
    ):
        raise ArithmeticError("Equivariant pi value mismatch.")

    abel_checks = []
    for theta in (math.pi / 4, math.pi / 2, 3 * math.pi / 4, math.pi):
        direct = abel_sum_direct(theta, 0.8)
        generating = abel_sum_closed(theta, 0.8)

        if abs(direct - generating) > 2e-10:
            raise ArithmeticError("Abel series and generating function differ.")

        limit_value = abel_sum_limit(theta)
        regulated_value = abel_sum_closed(theta, 0.9999)

        abel_checks.append({
            "theta_over_pi": theta / math.pi,
            "direct_sum_at_r_0_8": direct,
            "generating_function_at_r_0_8": generating,
            "abel_limit": limit_value,
            "generating_function_at_r_0_9999": regulated_value,
            "difference_to_abel_limit_at_r_0_9999":
                abs(regulated_value - limit_value),
        })

    rows = []
    for theta in THETA_GRID:
        h4 = h4_profile(theta)
        phase = phase_dependent_zeta(theta)
        eq_zeta = equivariant_zeta_at_minus_half(theta)

        rows.append({
            "theta_over_pi": theta / math.pi,
            "h4_profile": h4,
            "phase_dependent_zeta": phase,
            "phase_zeta_normalized_at_pi": phase / float(exact_phase_pi),
            "equivariant_zeta_minus_half": eq_zeta,
            "equivariant_zeta_ratio_to_pi":
                eq_zeta / float(exact_equivariant_pi),
            "difference_normalized_phase_minus_h4":
                phase / float(exact_phase_pi) - h4,
        })

    output = Path(
        "research/data/so3_conformal_zeta_casimir_2026-12-12.csv"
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

    print(f"Spatial radius = {RADIUS}")
    print(f"Spatial scalar curvature = {scalar_curvature}")
    print(f"Four-dimensional conformal coupling = {XI_4D}")
    print(f"Conformal operator shift = {shift}")
    print(f"Conformal eigenvalue = (j + 1/2)^2")

    print("\nORDINARY SCALAR CASIMIR RESULT")
    print(f"zeta_P(-1/2) = {exact_scalar_zeta}")
    print(f"E_Casimir = {exact_scalar_casimir_energy}")

    print("\nEQUIVARIANT ANALYTIC CONTINUATION")
    print(f"phase(pi/2) = {exact_phase_half_pi}")
    print(f"phase(pi) = {exact_phase_pi}")
    print(f"Z_eq(-1/2, pi/2) = {exact_equivariant_half_pi}")
    print(f"Z_eq(-1/2, pi) = {exact_equivariant_pi}")
    print(
        "normalized phase ratio at pi/2 = "
        f"{float(exact_phase_half_pi / exact_phase_pi):.12f}"
    )
    print(f"H4(pi/2) = {h4_profile(math.pi / 2):.12f}")

    print("\nABEL-GENERATING-FUNCTION CHECKS")
    for row in abel_checks:
        print(
            f"theta/pi={row['theta_over_pi']:.3f}, "
            f"direct-vs-generating="
            f"{abs(row['direct_sum_at_r_0_8'] - row['generating_function_at_r_0_8']):.3e}, "
            f"Abel-limit={row['abel_limit']:.12e}"
        )

    print(f"\nCSV written: {output}")
    print("PASS: conformal shift, exact continuation and Abel checks.")


if __name__ == "__main__":
    main()
