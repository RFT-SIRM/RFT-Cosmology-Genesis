"""Headline numbers of the Issue 11 closing report agree with the stored table."""
import csv
from pathlib import Path

TABLE = Path(__file__).resolve().parents[1] / "research/data/issue11_nonlinear_turnaround_primary_summary_2026-12-17.csv"


def test_headline_counts():
    with TABLE.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 180
    turning = [r for r in rows if r["termination"] == "hubble_below_minus_0.1"]
    expanding = [r for r in rows if r["termination"] == "eight_efolds_expansion"]
    assert (len(turning), len(expanding)) == (168, 12)
    assert all(float(r["Z_initial"]) == 0.0 and float(r["phase_offset_initial"]) == 0.0 for r in expanding)
    assert all(float(r["V_at_first_H_zero_GeV4"]) < 0.0 for r in turning)
    assert max(float(r["friedmann_max_relative_residual"]) for r in rows) < 7.1e-9
