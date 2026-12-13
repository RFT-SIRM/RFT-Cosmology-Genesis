import csv
import math
from pathlib import Path

ZETA5 = 1.0369277551433698852
C = math.sqrt(2.0 / 3.0)

MASS_RATIOS = (0.03, 0.02, 0.01, 0.005)
GAMMA_TOLERANCE = 0.01
H4_TOLERANCE = 1.0e-3
PHASE_FRACTION_THRESHOLDS = (1.0e-2, 1.0e-3, 1.0e-4)


def n_terms(x):
    if x <= 0.0:
        raise ValueError("Series argument must be positive.")
    return max(64, math.ceil(45.0 / x))


def series_triplet(x, theta):
    count = n_terms(x)

    potential_terms = []
    first_terms = []
    second_terms = []

    for n in range(1, count + 1):
        y = n * x
        e = math.exp(-y)
        cosine = math.cos(n * theta)

        potential_terms.append(
            e * (1.0 + y + y * y / 3.0) * cosine / n**5
        )

        first_terms.append(
            -x * (1.0 + y) * e * cosine / (3.0 * n**3)
        )

        second_terms.append(
            e * (y * y - y - 1.0) * cosine / (3.0 * n**3)
        )

    return (
        math.fsum(potential_terms),
        math.fsum(first_terms),
        math.fsum(second_terms),
    )


def potential_U(x, r):
    charged = series_triplet(x, math.pi)[0]
    neutral = series_triplet(r * x, 0.0)[0]
    return -2.0 * ZETA5 + charged + 4.0 * neutral


def potential_Ux(x, r):
    charged = series_triplet(x, math.pi)[1]
    neutral = series_triplet(r * x, 0.0)[1]
    return charged + 4.0 * r * neutral


def potential_Uxx(x, r):
    charged = series_triplet(x, math.pi)[2]
    neutral = series_triplet(r * x, 0.0)[2]
    return charged + 4.0 * r * r * neutral


def W(x, r):
    return potential_U(x, r) / x**6


def Wx(x, r):
    u = potential_U(x, r)
    ux = potential_Ux(x, r)
    return ux / x**6 - 6.0 * u / x**7


def Wxx(x, r):
    u = potential_U(x, r)
    ux = potential_Ux(x, r)
    uxx = potential_Uxx(x, r)
    return (
        uxx / x**6
        - 12.0 * ux / x**7
        + 42.0 * u / x**8
    )


def lambda_eff(x, r):
    value = W(x, r)
    if value <= 0.0:
        raise ValueError("lambda_eff requires a positive potential.")
    return -C * x * Wx(x, r) / value


def gamma_eff(x, r):
    value = W(x, r)
    first = Wx(x, r)
    second = Wxx(x, r)
    denominator = (x * first) ** 2

    if value <= 0.0 or denominator <= 0.0:
        raise ValueError("Gamma_eff requires V>0 and V_chi != 0.")

    return value * (x * first + x * x * second) / denominator


def h4_bound(x):
    a1 = math.exp(-x) * (1.0 + x + x * x / 3.0)

    terms = []
    count = n_terms(x)

    for n in range(2, count + 1):
        y = n * x
        an = math.exp(-y) * (1.0 + y + y * y / 3.0) / n**5
        terms.append(n * n * an / a1)

    next_n = count + 1
    next_y = next_n * x
    next_term = (
        next_n * next_n
        * math.exp(-next_y)
        * (1.0 + next_y + next_y * next_y / 3.0)
        / (next_n**5 * a1)
    )
    tail = next_term / (1.0 - math.exp(-x))

    return math.fsum(terms) + tail


def phase_barrier(x):
    p0 = series_triplet(x, 0.0)[0]
    ppi = series_triplet(x, math.pi)[0]
    return p0 - ppi


def phase_fraction(x, r):
    return phase_barrier(x) / potential_U(x, r)


def bisect(function, left, right, iterations=90):
    f_left = function(left)
    f_right = function(right)

    if f_left * f_right > 0.0:
        raise ArithmeticError(
            f"Root not bracketed: f({left})={f_left}, "
            f"f({right})={f_right}"
        )

    for _ in range(iterations):
        middle = 0.5 * (left + right)
        f_middle = function(middle)

        if f_left * f_middle <= 0.0:
            right = middle
            f_right = f_middle
        else:
            left = middle
            f_left = f_middle

    return 0.5 * (left + right)


def find_h4_threshold():
    return bisect(
        lambda x: h4_bound(x) - H4_TOLERANCE,
        1.0,
        20.0,
    )


def find_zero_of_potential(r):
    return bisect(
        lambda x: potential_U(x, r),
        1.0,
        5.0 / r,
    )


def tracker_diagnostic(x, r):
    lam = lambda_eff(x, r)
    gam = gamma_eff(x, r)
    omega = 4.0 / (lam * lam)

    return {
        "lambda_eff": lam,
        "lambda_squared": lam * lam,
        "Gamma_eff": gam,
        "tracker_Omega_scalar": omega,
        "tracker_scalar_to_radiation_ratio": omega / (1.0 - omega),
    }


def find_tracker_window(r, x_h4, x_zero):
    upper_scan = x_zero * (1.0 - 1.0e-5)
    count = 1200

    grid = [
        x_h4 + (upper_scan - x_h4) * i / (count - 1)
        for i in range(count)
    ]

    valid = []

    for x in grid:
        u = potential_U(x, r)

        if u <= 0.0:
            valid.append(False)
            continue

        lam = lambda_eff(x, r)
        gam = gamma_eff(x, r)

        valid.append(
            h4_bound(x) <= H4_TOLERANCE * (1.0 + 1.0e-10)
            and lam * lam > 4.0
            and abs(gam - 1.0) <= GAMMA_TOLERANCE
        )

    indices = [
        index for index, is_valid in enumerate(valid)
        if is_valid
    ]

    if not indices:
        return None

    first = indices[0]
    last = indices[-1]

    if any(not valid[index] for index in range(first, last + 1)):
        raise ArithmeticError(
            f"Tracker region is not contiguous for r={r}."
        )

    def gamma_condition(x):
        return abs(gamma_eff(x, r) - 1.0) - GAMMA_TOLERANCE

    if first == 0:
        x_lower = x_h4
    else:
        x_lower = bisect(
            gamma_condition,
            grid[first - 1],
            grid[first],
        )

    if last == count - 1:
        x_upper = grid[last]
    else:
        x_upper = bisect(
            gamma_condition,
            grid[last],
            grid[last + 1],
        )

    return x_lower, x_upper


def simpson(function, left, right, intervals=600):
    if intervals % 2:
        intervals += 1

    h = (right - left) / intervals
    values = [function(left + i * h) for i in range(intervals + 1)]

    total = values[0] + values[-1]

    total += 4.0 * math.fsum(
        values[i] for i in range(1, intervals, 2)
    )
    total += 2.0 * math.fsum(
        values[i] for i in range(2, intervals, 2)
    )

    return total * h / 3.0


def tracker_efolds(left, right, r):
    return simpson(
        lambda x: lambda_eff(x, r) / (4.0 * C * x),
        left,
        right,
    )


def find_phase_fraction_crossing(r, left, right, threshold):
    f_left = phase_fraction(left, r) - threshold
    f_right = phase_fraction(right, r) - threshold

    if f_left <= 0.0:
        return left

    if f_right >= 0.0:
        return None

    return bisect(
        lambda x: phase_fraction(x, r) - threshold,
        left,
        right,
    )


def main():
    x_h4 = find_h4_threshold()
    summary_rows = []
    phase_rows = []

    print("RADION RADIATION-TRACKER / H4 WINDOW")
    print(f"H4 uniform-bound threshold = {H4_TOLERANCE:.3e}")
    print(f"x_H4 = {x_h4:.12f}")
    print(f"Gamma tolerance = {GAMMA_TOLERANCE:.3%}")

    for r in MASS_RATIOS:
        x_zero = find_zero_of_potential(r)
        window = find_tracker_window(r, x_h4, x_zero)

        if window is None:
            raise ArithmeticError(
                f"No positive-potential tracker window for r={r}."
            )

        x_lower, x_upper = window

        lower = tracker_diagnostic(x_lower, r)
        upper = tracker_diagnostic(x_upper, r)

        n_efolds = tracker_efolds(x_lower, x_upper, r)

        phase_lower = phase_fraction(x_lower, r)
        phase_upper = phase_fraction(x_upper, r)

        row = {
            "neutral_to_charged_mass_ratio": r,
            "H4_threshold_x": x_h4,
            "positive_potential_zero_x": x_zero,
            "tracker_window_x_lower": x_lower,
            "tracker_window_x_upper": x_upper,
            "tracker_window_log_x_width":
                math.log(x_upper / x_lower),
            "quasi_tracker_efolds_estimate": n_efolds,
            "H4_bound_at_lower": h4_bound(x_lower),
            "H4_bound_at_upper": h4_bound(x_upper),
            "lambda_at_lower": lower["lambda_eff"],
            "lambda_at_upper": upper["lambda_eff"],
            "Gamma_at_lower": lower["Gamma_eff"],
            "Gamma_at_upper": upper["Gamma_eff"],
            "Omega_scalar_at_lower": lower["tracker_Omega_scalar"],
            "Omega_scalar_at_upper": upper["tracker_Omega_scalar"],
            "scalar_to_radiation_at_lower":
                lower["tracker_scalar_to_radiation_ratio"],
            "scalar_to_radiation_at_upper":
                upper["tracker_scalar_to_radiation_ratio"],
            "phase_barrier_over_U_at_lower": phase_lower,
            "phase_barrier_over_U_at_upper": phase_upper,
            "U_at_lower": potential_U(x_lower, r),
            "U_at_upper": potential_U(x_upper, r),
        }

        summary_rows.append(row)

        print(
            f"\nr={r:.4f}: "
            f"x_zero={x_zero:.6f}, "
            f"tracker=[{x_lower:.6f}, {x_upper:.6f}]"
        )
        print(
            f"  lambda=[{lower['lambda_eff']:.6f}, "
            f"{upper['lambda_eff']:.6f}], "
            f"Gamma=[{lower['Gamma_eff']:.6f}, "
            f"{upper['Gamma_eff']:.6f}]"
        )
        print(
            f"  Omega_scalar=[{lower['tracker_Omega_scalar']:.6f}, "
            f"{upper['tracker_Omega_scalar']:.6f}]"
        )
        print(
            f"  quasi-tracker e-fold estimate={n_efolds:.6f}"
        )
        print(
            f"  phase barrier/U=[{phase_lower:.6e}, "
            f"{phase_upper:.6e}]"
        )

        for threshold in PHASE_FRACTION_THRESHOLDS:
            crossing = find_phase_fraction_crossing(
                r, x_lower, x_upper, threshold
            )

            if crossing is None:
                duration = n_efolds
                crossing_x = ""
            else:
                duration = tracker_efolds(
                    x_lower, crossing, r
                )
                crossing_x = crossing

            phase_rows.append({
                "mass_ratio": r,
                "phase_fraction_threshold": threshold,
                "crossing_x": crossing_x,
                "quasi_tracker_efolds_above_threshold": duration,
            })

    output_dir = Path("research/data")
    output_dir.mkdir(parents=True, exist_ok=True)

    summary_path = (
        output_dir
        / "radion_radiation_tracker_h4_window_2026-12-12.csv"
    )

    with summary_path.open(
        "w", encoding="utf-8", newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(summary_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    phase_path = (
        output_dir
        / "radion_radiation_tracker_phase_amplitude_2026-12-12.csv"
    )

    with phase_path.open(
        "w", encoding="utf-8", newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(phase_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(phase_rows)

    print(f"\nSummary CSV: {summary_path}")
    print(f"Phase-amplitude CSV: {phase_path}")
    print(
        "\nPASS: positive potential, H4 accuracy and local "
        "radiation-tracker diagnostics."
    )
    print(
        "NOTE: the e-fold values are quasi-tracker estimates, "
        "not a numerical FRW integration."
    )


if __name__ == "__main__":
    main()
