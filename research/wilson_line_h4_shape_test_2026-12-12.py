import csv
import math
from pathlib import Path

LEVELS = (1, 2, 3, 5, 10)
ANGLES = tuple(k * math.pi / 8 for k in range(9))
N_TERMS = 150000


def invariant(m: int, theta: float) -> float:
    if m < 1:
        raise ValueError("m must be >= 1")
    return (
        -16.0
        * (3.0 ** (m - 1) + 1.0)
        / (3.0 ** (m + 1) + 3.0)
        * math.sin(theta / 2.0) ** 2
    )


def zeta5_partial() -> float:
    return math.fsum(1.0 / n**5 for n in range(1, N_TERMS + 1))


def wilson_difference(theta: float) -> float:
    return math.fsum(
        (1.0 - math.cos(n * theta)) / n**5
        for n in range(1, N_TERMS + 1)
    )


def main() -> None:
    z5 = zeta5_partial()
    f_pi_exact = 31.0 / 16.0 * z5
    f_half_pi_exact = 527.0 / 512.0 * z5

    half_pi_ratio = f_half_pi_exact / f_pi_exact
    exact_expected = 17.0 / 32.0

    if abs(half_pi_ratio - exact_expected) > 1e-14:
        raise ArithmeticError("Exact Wilson-line benchmark is inconsistent.")

    wilson_pi_numeric = wilson_difference(math.pi)
    if abs(wilson_pi_numeric / f_pi_exact - 1.0) > 1e-10:
        raise ArithmeticError("Numerical series failed at theta=pi.")

    wilson_values = {
        theta: wilson_difference(theta) / f_pi_exact
        for theta in ANGLES
    }

    rows = []
    max_difference = 0.0

    for m in LEVELS:
        endpoint = invariant(m, math.pi)

        for theta in ANGLES:
            h4 = invariant(m, theta) / endpoint
            w5 = wilson_values[theta]
            difference = w5 - h4

            max_difference = max(max_difference, abs(difference))

            rows.append({
                "level": m,
                "theta_over_pi": theta / math.pi,
                "h4_normalized": h4,
                "wilson_li5_normalized": w5,
                "wilson_minus_h4": difference,
                "h4_raw_invariant": invariant(m, theta),
            })

    half_pi_rows = [
        row for row in rows
        if abs(row["theta_over_pi"] - 0.5) < 1e-12
    ]

    for row in half_pi_rows:
        if abs(row["wilson_minus_h4"] - 1.0 / 32.0) > 1e-10:
            raise ArithmeticError("The theta=pi/2 shape mismatch failed.")

    output = Path(
        "research/data/wilson_line_h4_shape_2026-12-12.csv"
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

    print(f"zeta(5) = {z5:.15f}")
    print(f"F5(pi) = {f_pi_exact:.15f}")
    print(f"F5(pi/2)/F5(pi) = {half_pi_ratio:.15f}")
    print(f"H4(pi/2) = {0.5:.15f}")
    print(f"Exact shape difference = {1.0 / 32.0:.15f}")
    print(f"Maximum sampled shape difference = {max_difference:.12f}")

    print("\nLEVEL-DEPENDENT RAW H4 AMPLITUDES")
    for m in LEVELS:
        print(
            f"m={m:2d}: I_m(pi)={invariant(m, math.pi):.12f}"
        )

    print(f"\nCSV written: {output}")
    print("PASS: H4 and Li5 profiles compared over the phase interval.")


if __name__ == "__main__":
    main()
