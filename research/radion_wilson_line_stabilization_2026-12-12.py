import csv
import math
from pathlib import Path

ZETA5 = 1.0369277551433698852
M4 = 2.435e18
MPC_M = 3.085677581491367e22
HBAR_GEV_S = 6.582119569e-25
H0_KMS_MPC = 67.36

M5_CHARGED = 1.0e10
L = 3.0e-17
C1 = 1
C2 = 4

RATIOS = (1.0, 0.5, 0.3, 0.25)
N_SUM = 240
N_BOUND = 500


def coefficient(n, x):
    y = n * x
    return math.exp(-y) * (1.0 + y + y * y / 3.0) / n**5


def coefficient_x(n, x):
    y = n * x
    return -x * (1.0 + y) * math.exp(-y) / (3.0 * n**3)


def coefficient_xx(n, x):
    y = n * x
    return math.exp(-y) * (y * y - y - 1.0) / (3.0 * n**3)


def phase_potential(x, theta):
    return math.fsum(
        coefficient(n, x) * math.cos(n * theta)
        for n in range(1, N_SUM + 1)
    )


def phase_x(x, theta):
    return math.fsum(
        coefficient_x(n, x) * math.cos(n * theta)
        for n in range(1, N_SUM + 1)
    )


def phase_xx(x, theta):
    return math.fsum(
        coefficient_xx(n, x) * math.cos(n * theta)
        for n in range(1, N_SUM + 1)
    )


def phase_thetatheta(x, theta):
    return -math.fsum(
        n * n * coefficient(n, x) * math.cos(n * theta)
        for n in range(1, N_SUM + 1)
    )


def target_potential(x, r, theta=math.pi):
    return (
        -2.0 * ZETA5
        + C1 * phase_potential(x, theta)
        + C2 * phase_potential(r * x, 0.0)
    )


def target_x(x, r, theta=math.pi):
    return (
        C1 * phase_x(x, theta)
        + C2 * r * phase_x(r * x, 0.0)
    )


def target_xx(x, r, theta=math.pi):
    return (
        C1 * phase_xx(x, theta)
        + C2 * r * r * phase_xx(r * x, 0.0)
    )


def target_thetatheta(x, theta=math.pi):
    return C1 * phase_thetatheta(x, theta)


def stationarity(x, r):
    u = target_potential(x, r)
    ux = target_x(x, r)
    return x * ux - 6.0 * u


def bisect_root(function, lower, upper):
    f_lower = function(lower)
    f_upper = function(upper)

    if f_lower * f_upper >= 0.0:
        raise ArithmeticError(
            f"Root not bracketed: f({lower})={f_lower}, "
            f"f({upper})={f_upper}"
        )

    for _ in range(100):
        middle = (lower + upper) / 2.0
        f_middle = function(middle)

        if f_lower * f_middle <= 0.0:
            upper = middle
            f_upper = f_middle
        else:
            lower = middle
            f_lower = f_middle

    return (lower + upper) / 2.0


def stabilized_x(r):
    return bisect_root(
        lambda x: stationarity(x, r),
        1.2 / r,
        4.0 / r,
    )


def uniform_h4_bound(x):
    a1 = coefficient(1, x)

    finite = math.fsum(
        n * n * coefficient(n, x) / a1
        for n in range(2, N_BOUND + 1)
    )

    next_term = (
        (N_BOUND + 1) ** 2
        * coefficient(N_BOUND + 1, x)
        / a1
    )

    tail = next_term / (1.0 - math.exp(-x))
    return finite + tail


def phase_barrier(x):
    return 2.0 * math.fsum(
        coefficient(n, x)
        for n in range(1, N_SUM + 1, 2)
    )


def threshold_for_bound(tolerance):
    lower = 0.1
    upper = 1.0

    for _ in range(55):
        middle = (lower + upper) / 2.0
        x = stabilized_x(middle)
        bound = uniform_h4_bound(x)

        if bound <= tolerance:
            lower = middle
        else:
            upper = middle

    r = lower
    x = stabilized_x(r)

    return {
        "target_bound": tolerance,
        "maximum_mass_ratio_r": r,
        "stabilized_x": x,
        "actual_uniform_bound": uniform_h4_bound(x),
    }


def main():
    h0_seconds = H0_KMS_MPC * 1000.0 / MPC_M
    h0_gev = h0_seconds * HBAR_GEV_S
    rho_critical = 3.0 * M4**2 * h0_gev**2

    scale = 3.0 * M5_CHARGED**6 * L**2 / math.pi**2
    m5 = (M4**2 / L) ** (1.0 / 3.0)

    rows = []

    print("RADION AND WILSON-LINE STABILIZATION")
    print(f"M4 = {M4:.8e} GeV")
    print(f"M5 = {m5:.8e} GeV")
    print(f"L = {L:.8e} GeV^-1")
    print(f"charged fermion mass = {M5_CHARGED:.8e} GeV")
    print(f"potential scale = {scale:.12e} GeV^4")

    for r in RATIOS:
        x = stabilized_x(r)
        u = target_potential(x, r)
        ux = target_x(x, r)
        uxx = target_xx(x, r)

        phi = (x / (L * M5_CHARGED))**3
        physical_circumference = x / M5_CHARGED

        w = u / x**6
        w_xx = (uxx - 30.0 * u / x**2) / x**6
        w_thetatheta = target_thetatheta(x) / x**6

        if w_xx <= 0.0 or w_thetatheta <= 0.0:
            raise ArithmeticError(
                f"Non-positive Hessian eigenvalue for r={r}"
            )

        v_min = scale * w
        v_xx = scale * w_xx
        v_thetatheta = scale * w_thetatheta

        radion_mass_squared = (
            (2.0 / 3.0) * x * x / M4**2 * v_xx
        )

        theta_mass_squared_over_g4_squared = (
            x * x / M5_CHARGED**2 * v_thetatheta
        )

        if radion_mass_squared <= 0.0:
            raise ArithmeticError("Radion mass squared is not positive.")

        if theta_mass_squared_over_g4_squared <= 0.0:
            raise ArithmeticError("Wilson-line mass squared is not positive.")

        a1 = coefficient(1, x)
        barrier = phase_barrier(x)
        shape_bound = uniform_h4_bound(x)

        phase_barrier_fraction = barrier / abs(u)
        critical_density_ratio = abs(v_min) / rho_critical

        row = {
            "neutral_to_charged_mass_ratio": r,
            "stabilized_x": x,
            "neutral_argument_rx": r * x,
            "uniform_h4_shape_bound": shape_bound,
            "first_winding_amplitude_a1": a1,
            "phase_barrier_Fx_pi": barrier,
            "phase_barrier_over_abs_Umin": phase_barrier_fraction,
            "Phi_min": phi,
            "canonical_radion_over_M4": math.log(phi) / math.sqrt(6.0),
            "physical_circle_length_GeV_inv": physical_circumference,
            "KK_scale_GeV": 1.0 / physical_circumference,
            "U_min": u,
            "V_min_GeV4": v_min,
            "abs_Vmin_over_rho_critical": critical_density_ratio,
            "log10_abs_Vmin_over_rho_critical":
                math.log10(critical_density_ratio),
            "V_xx_GeV4": v_xx,
            "V_thetatheta_GeV4": v_thetatheta,
            "radion_mass_GeV": math.sqrt(radion_mass_squared),
            "wilson_mass_GeV_per_g4":
                math.sqrt(theta_mass_squared_over_g4_squared),
            "theta_decay_constant_GeV_times_g4":
                M5_CHARGED / x,
        }

        rows.append(row)

        print(
            f"\nr={r:.4f}: x*={x:.9f}, "
            f"B(x*)={shape_bound:.6e}, "
            f"Phi*={phi:.6e}"
        )
        print(
            f"  Vmin={v_min:.6e} GeV^4, "
            f"|Vmin|/rho_critical={critical_density_ratio:.6e}"
        )
        print(
            f"  m_radion={math.sqrt(radion_mass_squared):.6e} GeV, "
            f"m_theta/g4={math.sqrt(theta_mass_squared_over_g4_squared):.6e} GeV"
        )
        print(
            f"  phase barrier / |Umin|={phase_barrier_fraction:.6e}"
        )

    profile_path = Path(
        "research/data/radion_wilson_stabilization_2026-12-12.csv"
    )
    profile_path.parent.mkdir(parents=True, exist_ok=True)

    with profile_path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    threshold_rows = [
        threshold_for_bound(1e-3),
        threshold_for_bound(1e-4),
        threshold_for_bound(1e-5),
    ]

    threshold_path = Path(
        "research/data/radion_wilson_h4_mass_ratio_thresholds_2026-12-12.csv"
    )

    with threshold_path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(threshold_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(threshold_rows)

    print("\nMASS-RATIO THRESHOLDS")
    for item in threshold_rows:
        print(
            f"B <= {item['target_bound']:.0e}: "
            f"r <= {item['maximum_mass_ratio_r']:.9f}, "
            f"x*={item['stabilized_x']:.9f}"
        )

    print(f"\nProfile CSV written: {profile_path}")
    print(f"Threshold CSV written: {threshold_path}")
    print("PASS: stabilized radion, positive Hessian and H4 bounds.")


if __name__ == "__main__":
    main()
