import csv
from pathlib import Path

T0 = 2.7255
SIGMA_T = 0.0006
I_WORST = -8.0 / 3.0

T_LOW = T0 - SIGMA_T
T_HIGH = T0 + SIGMA_T

Q_LOW = (T_LOW / T0) ** 4
Q_HIGH = (T_HIGH / T0) ** 4

EPSILON_LOW = (Q_HIGH - 1.0) / I_WORST
EPSILON_HIGH = (Q_LOW - 1.0) / I_WORST

EPSILON_TEST = 0.01
Q_TEST = 1.0 + I_WORST * EPSILON_TEST
T_TEST = T0 * Q_TEST ** 0.25
TEST_OFFSET_SIGMA = (T_TEST - T0) / SIGMA_T

ETA_RATIO = Q_LOW ** (-0.75)

rows = [
    ["quantity", "value", "unit", "interpretation"],
    ["T0", T0, "K", "PDG 2025 CMB monopole central value"],
    ["sigma_T", SIGMA_T, "K", "one standard deviation"],
    ["q_low", Q_LOW, "dimensionless", "lower one-sigma temperature endpoint"],
    ["q_high", Q_HIGH, "dimensionless", "upper one-sigma temperature endpoint"],
    ["I_worst", I_WORST, "dimensionless", "exact H4 value at m=1, theta=pi"],
    ["epsilon_low", EPSILON_LOW, "dimensionless", "conditional one-sigma lower endpoint"],
    ["epsilon_high", EPSILON_HIGH, "dimensionless", "conditional one-sigma upper endpoint"],
    ["epsilon_high_nonnegative", EPSILON_HIGH, "dimensionless", "upper endpoint if epsilon >= 0"],
    ["T_eff_at_epsilon_0.01", T_TEST, "K", "physical-blackbody interpretation"],
    ["temperature_offset_at_epsilon_0.01", TEST_OFFSET_SIGMA, "sigma", "offset from measured monopole"],
    ["eta_b_gamma_ratio_at_q_low", ETA_RATIO, "ratio", "at fixed baryon number density"],
]

out = Path("research/data/cmb_monopole_bound_2026-12-12.csv")
out.parent.mkdir(parents=True, exist_ok=True)

with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerows(rows)

print(f"T0 = {T0:.7f} K")
print(f"sigma_T = {SIGMA_T:.7f} K (1 sigma)")
print(f"q interval = [{Q_LOW:.12f}, {Q_HIGH:.12f}]")
print(f"epsilon interval = [{EPSILON_LOW:.12e}, {EPSILON_HIGH:.12e}]")
print(f"epsilon upper endpoint for epsilon >= 0 = {EPSILON_HIGH:.12e}")
print(f"T_eff at epsilon=0.01 = {T_TEST:.9f} K ({TEST_OFFSET_SIGMA:.3f} sigma)")
print(f"eta_b_gamma fractional shift at q_low = {ETA_RATIO - 1.0:.9e}")
print(f"CSV written: {out}")
