import csv
from fractions import Fraction
from pathlib import Path


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2

    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2

    return True


def next_prime(n: int) -> int:
    candidate = n + 1
    while not is_prime(candidate):
        candidate += 1
    return candidate


def fourier_numerator(weights: dict[int, Fraction], k: int) -> Fraction:
    return sum(
        (
            coefficient * charge**5
            for charge, coefficient in weights.items()
            if k % charge == 0
        ),
        Fraction(0),
    )


def fourier_coefficient(weights: dict[int, Fraction], k: int) -> Fraction:
    return fourier_numerator(weights, k) / k**5


def cancellation_weights(max_charge: int) -> dict[int, Fraction]:
    weights = {1: Fraction(1)}

    for k in range(2, max_charge + 1):
        lower_modes = sum(
            (
                weights[r] * r**5
                for r in weights
                if k % r == 0
            ),
            Fraction(0),
        )
        weights[k] = -lower_modes / k**5

    return weights


def main() -> None:
    rows = []
    print("FINITE CHARGE CANCELLATION TEST")

    for max_charge in (1, 2, 3, 5, 10, 20):
        weights = cancellation_weights(max_charge)
        witness = next_prime(max_charge)

        first = fourier_coefficient(weights, 1)
        witness_coefficient = fourier_coefficient(weights, witness)

        if first != 1:
            raise ArithmeticError("The first harmonic was not preserved.")

        if witness_coefficient != Fraction(1, witness**5):
            raise ArithmeticError("The prime-harmonic proof failed.")

        for k in range(2, max_charge + 1):
            coefficient = fourier_coefficient(weights, k)
            if coefficient != 0:
                raise ArithmeticError(
                    f"Lower harmonic {k} was not cancelled."
                )

        for charge, weight in sorted(weights.items()):
            rows.append({
                "max_charge": max_charge,
                "charge": charge,
                "weight_numerator": weight.numerator,
                "weight_denominator": weight.denominator,
                "weight_decimal": float(weight),
                "witness_prime": witness,
                "first_harmonic": float(first),
                "witness_harmonic": float(witness_coefficient),
            })

        print(
            f"N={max_charge:2d}, prime witness={witness:2d}, "
            f"first harmonic={float(first):.12e}, "
            f"uncancelled harmonic={float(witness_coefficient):.12e}"
        )

    output = Path(
        "research/data/wilson_line_finite_charge_no_go_2026-12-12.csv"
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
    print("PASS: exact rational Fourier cancellation and prime witness.")


if __name__ == "__main__":
    main()
