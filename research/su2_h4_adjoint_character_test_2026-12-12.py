import csv
import math
from fractions import Fraction
from pathlib import Path


LEVELS = (1, 2, 3, 5, 10)
ANGLES = tuple(k * math.pi / 8 for k in range(9))
MAX_SPINS = (1, 2, 3, 5, 10, 20)


def h4_coefficient(m: int) -> Fraction:
    if m < 1:
        raise ValueError("The refinement level must be >= 1.")
    return Fraction(
        16 * (3 ** (m - 1) + 1),
        3 ** (m + 1) + 3,
    )


def adjoint_character(theta: float) -> float:
    return 1.0 + 2.0 * math.cos(theta)


def h4_profile(theta: float) -> float:
    return (3.0 - adjoint_character(theta)) / 4.0


def h4_invariant(m: int, theta: float) -> float:
    return -float(h4_coefficient(m)) * h4_profile(theta)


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


def cumulative_weights(max_spin: int) -> dict[int, Fraction]:
    cumulative = {1: Fraction(1)}

    for k in range(2, max_spin + 1):
        proper_divisors = sum(
            (
                cumulative[w] * w**5
                for w in range(1, k)
                if k % w == 0
            ),
            Fraction(0),
        )
        cumulative[k] = -proper_divisors / k**5

    return cumulative


def representation_weights(
    cumulative: dict[int, Fraction],
    max_spin: int,
) -> dict[int, Fraction]:
    extended = dict(cumulative)
    extended[max_spin + 1] = Fraction(0)

    coefficients = {
        j: extended[j] - extended[j + 1]
        for j in range(1, max_spin + 1)
    }

    for w in range(1, max_spin + 1):
        recovered = sum(
            (
                coefficients[j]
                for j in range(w, max_spin + 1)
            ),
            Fraction(0),
        )
        if recovered != cumulative[w]:
            raise ArithmeticError(
                f"Cumulative coefficient mismatch at weight {w}."
            )

    return coefficients


def fourier_coefficient(
    cumulative: dict[int, Fraction],
    k: int,
    max_spin: int,
) -> Fraction:
    numerator = sum(
        (
            cumulative[w] * w**5
            for w in range(1, max_spin + 1)
            if k % w == 0
        ),
        Fraction(0),
    )
    return 2 * numerator / k**5


def main() -> None:
    profile_rows = []

    for m in LEVELS:
        coefficient = h4_coefficient(m)

        for theta in ANGLES:
            chi = adjoint_character(theta)
            profile = (3.0 - chi) / 4.0
            direct = (
                -16.0
                * float(Fraction(
                    3 ** (m - 1) + 1,
                    3 ** (m + 1) + 3,
                ))
                * math.sin(theta / 2.0) ** 2
            )
            character_form = -float(coefficient) * profile

            if not math.isclose(
                direct, character_form,
                rel_tol=2e-14, abs_tol=2e-14
            ):
                raise ArithmeticError(
                    f"H4 character identity failed at m={m}, theta={theta}"
                )

            profile_rows.append({
                "level": m,
                "theta_over_pi": theta / math.pi,
                "chi_adjoint": chi,
                "normalized_h4_profile": profile,
                "h4_invariant_direct": direct,
                "h4_invariant_character_form": character_form,
                "identity_residual": direct - character_form,
            })

    profile_path = Path(
        "research/data/su2_h4_character_profile_2026-12-12.csv"
    )
    profile_path.parent.mkdir(parents=True, exist_ok=True)

    with profile_path.open(
        "w", encoding="utf-8", newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(profile_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(profile_rows)

    representation_rows = []

    print("SU(2) ADJOINT CHARACTER IDENTITY")
    print("chi_1(U(theta)) = 1 + 2 cos(theta)")
    print("H4(theta)/H4(pi) = (3 - chi_1(U(theta)))/4")

    for max_spin in MAX_SPINS:
        cumulative = cumulative_weights(max_spin)
        coefficients = representation_weights(
            cumulative, max_spin
        )
        witness = next_prime(max_spin)

        first = fourier_coefficient(
            cumulative, 1, max_spin
        )
        witness_coefficient = fourier_coefficient(
            cumulative, witness, max_spin
        )

        if first != 2:
            raise ArithmeticError("The first harmonic was not preserved.")

        for k in range(2, max_spin + 1):
            if fourier_coefficient(
                cumulative, k, max_spin
            ) != 0:
                raise ArithmeticError(
                    f"Failed to cancel harmonic {k}."
                )

        expected_witness = Fraction(2, witness**5)
        if witness_coefficient != expected_witness:
            raise ArithmeticError(
                "The prime-harmonic witness is inconsistent."
            )

        print(
            f"J={max_spin:2d}, prime={witness:2d}, "
            f"a1={float(first):.12e}, "
            f"a_prime={float(witness_coefficient):.12e}"
        )

        for spin, value in sorted(coefficients.items()):
            representation_rows.append({
                "max_spin": max_spin,
                "spin": spin,
                "coefficient_numerator": value.numerator,
                "coefficient_denominator": value.denominator,
                "coefficient_decimal": float(value),
                "prime_witness": witness,
                "first_harmonic_exact": str(first),
                "prime_harmonic_numerator": witness_coefficient.numerator,
                "prime_harmonic_denominator": witness_coefficient.denominator,
            })

    representation_path = Path(
        "research/data/su2_wilson_finite_rep_no_go_2026-12-12.csv"
    )

    with representation_path.open(
        "w", encoding="utf-8", newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(representation_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(representation_rows)

    print(f"\nProfile CSV: {profile_path}")
    print(f"Representation CSV: {representation_path}")
    print("PASS: exact H4 character identity and rational SU(2) Fourier test.")


if __name__ == "__main__":
    main()
