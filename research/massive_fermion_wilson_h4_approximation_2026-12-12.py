import csv
import math
from pathlib import Path

X_VALUES = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0)
TOLERANCES = (1e-2, 1e-3, 1e-4, 1e-5)
N_THETA = 2001
TAIL_EXPONENT = 50.0


def polynomial(y):
    return 1.0 + y + y * y / 3.0


def coefficient(n, x):
    return math.exp(-n * x) * polynomial(n * x) / n**5


def truncation_limit(x):
    return max(1, math.ceil(TAIL_EXPONENT / x))


def profile_bound(x):
    nmax = truncation_limit(x)
    a1 = coefficient(1, x)

    finite = math.fsum(
        n * n * coefficient(n, x) / a1
        for n in range(2, nmax + 1)
    )

    next_n = nmax + 1
    next_ratio = (
        next_n * next_n * coefficient(next_n, x) / a1
    )
    tail = next_ratio / (1.0 - math.exp(-x))

    return finite + tail, tail


def profile_tail_bound(x):
    nmax = truncation_limit(x)
    a1 = coefficient(1, x)
    next_n = nmax + 1

    next_ratio = coefficient(next_n, x) / a1
    sum_tail = next_ratio / (1.0 - math.exp(-x))

    return 2.0 * sum_tail


def profile_metrics(x):
    nmax = truncation_limit(x)
    weights = [
        coefficient(n, x)
        for n in range(1, nmax + 1)
    ]

    angles = [
        math.pi * k / (N_THETA - 1)
        for k in range(N_THETA)
    ]

    values = [
        math.fsum(
            weights[n - 1] * (1.0 - math.cos(n * theta))
            for n in range(1, nmax + 1)
        )
        for theta in angles
    ]

    denominator = values[-1]
    if denominator <= 0:
        raise ArithmeticError("F_x(pi) must be positive.")

    errors = [
        abs(
            values[k] / denominator
            - math.sin(angles[k] / 2.0) ** 2
        )
        for k in range(N_THETA)
    ]

    index = max(range(N_THETA), key=errors.__getitem__)

    bound, bound_tail = profile_bound(x)
    truncation = profile_tail_bound(x)

    max_error = errors[index]
    if max_error + truncation > bound + 2e-12:
        raise ArithmeticError(
            f"Uniform profile bound failed for x={x}."
        )

    a1 = coefficient(1, x)
    a2 = coefficient(2, x)

    return {
        "x": x,
        "nmax": nmax,
        "first_winding_amplitude": a1,
        "second_to_first_winding_ratio": a2 / a1,
        "F_x_at_pi": denominator,
        "maximum_grid_error": max_error,
        "theta_over_pi_at_max_error": angles[index] / math.pi,
        "error_at_pi_over_2": errors[(N_THETA - 1) // 2],
        "relative_error_at_pi_over_2": 2.0 * errors[(N_THETA - 1) // 2],
        "uniform_bound_B_x": bound,
        "uniform_bound_tail_after_nmax": bound_tail,
        "profile_truncation_error_bound": truncation,
        "maximum_error_plus_truncation": max_error + truncation,
    }


def find_threshold(tolerance):
    lo = 0.1
    hi = 20.0

    for _ in range(70):
        mid = (lo + hi) / 2.0
        bound, _ = profile_bound(mid)

        if bound <= tolerance:
            hi = mid
        else:
            lo = mid

    final_bound, _ = profile_bound(hi)
    return hi, final_bound


def main():
    rows = []

    print("MASSIVE 5D FERMION WILSON-LINE PROFILE")
    print("a_n(x) = exp(-n*x) * (1+n*x+(n*x)^2/3) / n^5")

    for x in X_VALUES:
        row = profile_metrics(x)
        rows.append(row)

        print(
            f"x={x:5.1f}  "
            f"grid_error={row['maximum_grid_error']:.12e}  "
            f"B_x={row['uniform_bound_B_x']:.12e}  "
            f"a1={row['first_winding_amplitude']:.12e}  "
            f"a2/a1={row['second_to_first_winding_ratio']:.12e}"
        )

    threshold_rows = []

    print("\nUNIFORM-BOUND ACCURACY THRESHOLDS")
    for tolerance in TOLERANCES:
        x_min, bound = find_threshold(tolerance)

        threshold_rows.append({
            "target_uniform_error": tolerance,
            "minimum_x": x_min,
            "verified_uniform_bound": bound,
            "first_winding_amplitude": coefficient(1, x_min),
        })

        print(
            f"tolerance={tolerance:.1e}  "
            f"x_min={x_min:.9f}  "
            f"B_x={bound:.12e}  "
            f"a1={coefficient(1, x_min):.12e}"
        )

    output = Path(
        "research/data/massive_fermion_wilson_h4_2026-12-12.csv"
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

    threshold_output = Path(
        "research/data/massive_fermion_wilson_h4_thresholds_2026-12-12.csv"
    )

    with threshold_output.open(
        "w", encoding="utf-8", newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(threshold_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(threshold_rows)

    print(f"\nProfile CSV written: {output}")
    print(f"Threshold CSV written: {threshold_output}")
    print("PASS: massive Wilson-line profile and uniform bounds.")


if __name__ == "__main__":
    main()
