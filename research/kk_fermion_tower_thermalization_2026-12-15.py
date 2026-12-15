"""Thermal accessibility and adiabaticity audit of the KK sector.

Consumes the BBN-slice CSV from the radion-kination calculation. It separates:
(1) massless bosonic KK kinematic levels, (2) the actual massive 5D Dirac
spectra used in the Casimir potential, (3) hypothetical equilibrium energy
density, and (4) smooth-background adiabaticity. No population is assumed.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "research/data/radion_kinetic_radiation_reheating_2026-12-15.csv"
OUTPUT = ROOT / "research/data/kk_fermion_tower_thermalization_2026-12-15.csv"

M4_GEV = 2.435e18
M_CHARGED_GEV = 1.0e10
NEUTRAL_TO_CHARGED_MASS = 0.005
T_BBN_GEV = 5.96e-3
GSTAR_BBN = 10.75
DIRAC_DEGREES = 4.0
N_NEUTRAL_DIRAC = 4
N_CHARGED_DIRAC = 1
G4_PRIMES = (1.0e-8, 1.0e-7, 1.0e-6)
RATE_ENVELOPE_PREFAC = 1.0


def fermi_tower_integral(mass_over_temperature: float) -> float:
    """Continuum KK integral I_F(a) for one 4D Dirac tower."""
    a = float(mass_over_temperature)
    if a < 0.0:
        raise ValueError("Mass-to-temperature ratio must be non-negative.")

    def integrand(u: float) -> float:
        energy = math.hypot(u, a)
        if energy > 700.0:
            return 0.0
        return u**3 * energy / (math.exp(energy) + 1.0)

    integral, _error = quad(
        integrand,
        0.0,
        max(60.0, a + 60.0),
        epsabs=2.0e-11,
        epsrel=1.0e-10,
        limit=300,
    )
    return integral / (4.0 * math.pi)


def count_charged_levels_below_temperature(
    mass_over_temperature: float,
    kk_gap: float,
) -> int:
    """Count half-integer charged KK labels with m_n <= T."""
    if mass_over_temperature >= 1.0:
        return 0
    momentum_reach = (
        T_BBN_GEV
        * math.sqrt(1.0 - mass_over_temperature**2)
        / kk_gap
    )
    n_min = math.ceil(-momentum_reach - 0.5)
    n_max = math.floor(momentum_reach - 0.5)
    return max(0, n_max - n_min + 1)


def main() -> None:
    if not INPUT.exists():
        raise FileNotFoundError(
            "Run radion_kinetic_radiation_reheating_2026-12-15.py first."
        )

    with INPUT.open(encoding="utf-8", newline="") as stream:
        source_rows = list(csv.DictReader(stream))

    rows = []
    for source in source_rows:
        eta = float(source["H_initial_over_first_KK_mass"])
        phi13 = float(source["phi_one_third_at_BBN"])
        kk_gap = float(source["first_KK_mass_at_BBN_eV"]) * 1.0e-9
        hubble = float(source["H_at_BBN_GeV"])
        omega_r = float(source["Omega_r_at_BBN_entropy_corrected"])
        z = float(source["V_over_3M4sqHsq_at_BBN"])

        if min(phi13, kk_gap, hubble) <= 0.0:
            raise ArithmeticError("Non-positive BBN input.")

        X = math.sqrt(max(0.0, 1.0 - omega_r - z))
        h_over_gap = hubble / kk_gap
        if abs(h_over_gap / eta - 1.0) > 2.0e-8:
            raise ArithmeticError("H/m_KK drifted from the input scan parameter.")

        # The 5D Dirac KK spectrum is:
        # m_(f,n)^2 = m_f^2/Phi^(1/3) + (2*pi*n+q*theta)^2/(Phi*L^2).
        charged_mass_0 = M_CHARGED_GEV / math.sqrt(phi13)
        neutral_mass_0 = (
            NEUTRAL_TO_CHARGED_MASS * charged_mass_0
        )
        # The charged tower has no n=0 state at theta=pi. Its lightest
        # level has a half-step KK shift on top of the bare-mass floor.
        charged_lightest_mass = math.hypot(charged_mass_0, 0.5 * kk_gap)
        charged_a = charged_mass_0 / T_BBN_GEV
        charged_lightest_a = charged_lightest_mass / T_BBN_GEV
        neutral_a = neutral_mass_0 / T_BBN_GEV

        # In exact radion kination, x proportional to a^2 and m_f,0
        # proportional to x^(-1/2), so a*m_f,0 is constant. The residual
        # below measures the departure from that conformal limit along the
        # numerically integrated BBN trajectory.
        n_bbn = float(source["N_to_BBN_reference"])
        x_initial = float(source["x_initial"])
        x_bbn = float(source["x_at_BBN"])
        zero_mode_conformal_mass_log_drift = (
            n_bbn - 0.5 * math.log(x_bbn / x_initial)
        )

        # At theta=pi the charged KK momentum is half-integer shifted.
        # Since m_charged,0>T_BBN for the full scan, no charged level is open.
        charged_levels_below_T = count_charged_levels_below_temperature(
            charged_a, kk_gap
        )

        # For neutral towers q=0, n runs over all integers, including zero.
        if neutral_a < 1.0:
            nmax_neutral = math.floor(
                T_BBN_GEV * math.sqrt(1.0 - neutral_a**2) / kk_gap
            )
            neutral_levels_per_tower = 2 * nmax_neutral + 1
        else:
            neutral_levels_per_tower = 0

        # Hypothetical equilibrium density of a dense tower:
        # rho_f = g_D I_F(m0/T) T^5/m_KK, g_D=4 for one 4D Dirac mode.
        neutral_integral = fermi_tower_integral(neutral_a)
        charged_integral = fermi_tower_integral(charged_a)
        rho_neutral = (
            N_NEUTRAL_DIRAC
            * DIRAC_DEGREES
            * neutral_integral
            * T_BBN_GEV**5
            / kk_gap
        )
        rho_charged = (
            N_CHARGED_DIRAC
            * DIRAC_DEGREES
            * charged_integral
            * T_BBN_GEV**5
            / kk_gap
        )
        rho_all = rho_neutral + rho_charged
        rho_radiation = (
            math.pi**2 / 30.0 * GSTAR_BBN * T_BBN_GEV**4
        )
        rho_background = 3.0 * M4_GEV**2 * hubble**2

        # Smooth kination: d ln Phi^(1/3)/dN = 2X.
        # m_KK ~ Phi^(-1/2), hence |d ln m_KK/dN| = 3X.
        # At p=0 the worst-case adiabaticity of a massless KK level n is
        # A_n = |dot(m_n)|/m_n^2 = 3 X H/(n*m_KK).
        # Nonzero physical momentum only reduces this estimate.
        a1_boson = 3.0 * X * h_over_gap
        n_boson_nonadiabatic = math.floor(a1_boson + 1.0e-8)

        # For a massive fermion mode, its mass is >= m_f,0 and its logarithmic
        # derivative is bounded by 3XH. This gives a conservative upper bound.
        a_neutral_fermion_bound = (
            3.0 * X * hubble / neutral_mass_0
        )
        a_charged_fermion_bound = (
            3.0 * X * hubble / charged_mass_0
        )

        # A dimensional, one-graviton-vertex emission scale into a massless
        # KK tower: Gamma ~ N_KK*T^3/M4^2 ~ T^4/(M4^2*m_KK).
        # This is not a collision integral; report only an O(1)-prefactor
        # envelope, multiplied by five towers and g_* bath degrees.
        gamma_grav_one_tower = (
            RATE_ENVELOPE_PREFAC
            * T_BBN_GEV**4
            / (M4_GEV**2 * kk_gap)
        )
        gamma_grav_envelope_over_h = (
            gamma_grav_one_tower / hubble
            * (N_NEUTRAL_DIRAC + N_CHARGED_DIRAC)
            * GSTAR_BBN
        )

        # Unsuppressed relativistic estimate for the charged U(1) sector.
        # Since m_charged,0>T, this deliberately overestimates the actual rate.
        gauge_rates_over_h = {}
        for coupling in G4_PRIMES:
            alpha = coupling**2 / (4.0 * math.pi)
            gauge_rates_over_h[coupling] = (
                alpha**2 * T_BBN_GEV / hubble
            )

        # Instantaneous two-level Dirac Hamiltonian on exact kination:
        # K = k/(aH) = (k/H_i)e^(2N),
        # M_n = m_n/H = sqrt(mu^2 e^(4N) + b_n^2),
        # b_n = |n + q*theta/(2*pi)| / eta.
        # The basis-rotation adiabaticity parameter is bounded by
        # 2/(3*sqrt(3)*b_n), uniformly in N and physical momentum.
        neutral_dirac_zero_mode_transition_parameter = 0.0
        neutral_dirac_first_KK_transition_parameter_bound = (
            2.0 * eta / (3.0 * math.sqrt(3.0))
        )
        charged_dirac_lightest_KK_transition_parameter_bound = (
            4.0 * eta / (3.0 * math.sqrt(3.0))
        )

        rows.append({
            "H_initial_over_first_KK_mass": eta,
            "T_BBN_GeV": T_BBN_GEV,
            "Phi_one_third_BBN": phi13,
            "first_KK_gap_GeV": kk_gap,
            "massless_KK_levels_below_T_positive_side_approx": T_BBN_GEV / kk_gap,
            "charged_Dirac_bare_mass_floor_MeV": charged_mass_0 * 1.0e3,
            "charged_Dirac_lightest_level_mass_MeV": charged_lightest_mass * 1.0e3,
            "charged_Dirac_lightest_level_mass_over_T": charged_lightest_a,
            "charged_Dirac_bare_mass_over_T": charged_a,
            "charged_Dirac_levels_below_T": charged_levels_below_T,
            "neutral_Dirac_zero_mode_mass_keV": neutral_mass_0 * 1.0e6,
            "neutral_Dirac_mass_over_T": neutral_a,
            "neutral_Dirac_levels_below_T_per_tower": neutral_levels_per_tower,
            "Dirac_zero_mode_conformal_mass_log_drift_to_BBN":
                zero_mode_conformal_mass_log_drift,
            "neutral_Fermi_integral_I": neutral_integral,
            "charged_Fermi_integral_I": charged_integral,
            "equilibrium_five_Dirac_towers_rho_over_standard_radiation":
                rho_all / rho_radiation,
            "equilibrium_five_Dirac_towers_rho_over_background":
                rho_all / rho_background,
            "massless_KK_adiabaticity_A1_at_p0": a1_boson,
            "massless_KK_levels_with_A_ge_1_approx": n_boson_nonadiabatic,
            "neutral_Dirac_adiabaticity_upper_bound_BBN_local": a_neutral_fermion_bound,
            "charged_Dirac_adiabaticity_upper_bound_BBN_local": a_charged_fermion_bound,
            "neutral_Dirac_zero_mode_transition_parameter_exact_kination": neutral_dirac_zero_mode_transition_parameter,
            "neutral_Dirac_first_KK_transition_parameter_bound": neutral_dirac_first_KK_transition_parameter_bound,
            "charged_Dirac_lightest_KK_transition_parameter_bound": charged_dirac_lightest_KK_transition_parameter_bound,
            "gravity_KK_emission_rate_envelope_over_H":
                gamma_grav_envelope_over_h,
            "gauge_rate_over_H_g4_1e-8_unsuppressed":
                gauge_rates_over_h[1.0e-8],
            "gauge_rate_over_H_g4_1e-7_unsuppressed":
                gauge_rates_over_h[1.0e-7],
            "gauge_rate_over_H_g4_1e-6_unsuppressed":
                gauge_rates_over_h[1.0e-6],
        })

    if len(rows) != 7:
        raise ArithmeticError(f"Expected 7 BBN scan points, got {len(rows)}.")
    if not all(row["neutral_Dirac_mass_over_T"] < 1.0 for row in rows):
        raise ArithmeticError("Expected neutral Dirac zero modes below T_BBN.")
    if not all(row["charged_Dirac_lightest_level_mass_over_T"] > 1.0 for row in rows):
        raise ArithmeticError("Expected the lightest charged Dirac KK level above T_BBN.")
    if not all(row["charged_Dirac_levels_below_T"] == 0 for row in rows):
        raise ArithmeticError("Unexpected charged Dirac level below T_BBN.")
    if max(row["gravity_KK_emission_rate_envelope_over_H"] for row in rows) >= 1.0e-3:
        raise ArithmeticError("The stated gravitational emission envelope is not sub-Hubble.")
    if max(row["neutral_Dirac_adiabaticity_upper_bound_BBN_local"] for row in rows) >= 1.0e-10:
        raise ArithmeticError("Neutral Dirac modes are not adiabatic at the BBN endpoint.")
    if max(row["charged_Dirac_adiabaticity_upper_bound_BBN_local"] for row in rows) >= 1.0e-10:
        raise ArithmeticError("Charged Dirac modes are not adiabatic at the BBN endpoint.")
    if max(row["neutral_Dirac_first_KK_transition_parameter_bound"] for row in rows) >= 1.0:
        raise ArithmeticError("Neutral first-KK Dirac mode leaves the analytic adiabaticity bound.")
    if max(row["charged_Dirac_lightest_KK_transition_parameter_bound"] for row in rows) >= 1.0:
        raise ArithmeticError("Charged lightest Dirac KK mode leaves the analytic adiabaticity bound.")
    if max(abs(row["Dirac_zero_mode_conformal_mass_log_drift_to_BBN"]) for row in rows) >= 2.1e-8:
        raise ArithmeticError("The radion background departs too far from the conformal kination zero-mode limit.")

    # Analytic massless Fermi-integral normalization.
    analytic_massless = 22.5 * 1.0369277551433699 / (4.0 * math.pi)
    numeric_massless = fermi_tower_integral(0.0)
    if abs(numeric_massless / analytic_massless - 1.0) > 1.0e-9:
        raise ArithmeticError("Fermi-integral massless normalization failed.")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print("Bulk KK thermal-accessibility and adiabaticity audit")
    for row in rows:
        print(
            f"eta={row['H_initial_over_first_KK_mass']:.2f}: "
            f"m_neutral/T={row['neutral_Dirac_mass_over_T']:.3e}, "
            f"m_charged,min/T={row['charged_Dirac_lightest_level_mass_over_T']:.3e}, "
            f"N_neutral={row['neutral_Dirac_levels_below_T_per_tower']:.3e}, "
            f"rho_eq/rho_rad={row['equilibrium_five_Dirac_towers_rho_over_standard_radiation']:.3e}, "
            f"A1_boson={row['massless_KK_adiabaticity_A1_at_p0']:.3e}, "
            f"gamma_D_neutral1<={row['neutral_Dirac_first_KK_transition_parameter_bound']:.3e}, "
            f"gamma_D_charged<={row['charged_Dirac_lightest_KK_transition_parameter_bound']:.3e}, "
            f"Gamma_grav/H={row['gravity_KK_emission_rate_envelope_over_H']:.3e}"
        )
    print(f"wrote: {OUTPUT}")
    print(
        "SCOPE: equilibrium density is hypothetical; the gravitational rate "
        "is an O(1)-prefactor dimensional emission envelope, not a collision integral."
    )


if __name__ == "__main__":
    main()
