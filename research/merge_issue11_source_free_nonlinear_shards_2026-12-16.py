"""Merge six deterministic nonlinear FRW shards into the original CSV outputs."""
from __future__ import annotations

import argparse
import csv
import math
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
SUMMARY_NAME = "issue11_source_free_nonlinear_turnaround_summary_2026-12-16"
PROFILE_NAME = "issue11_source_free_nonlinear_turnaround_profile_2026-12-16"
EXPECTED_SHARDS = 6
Z_COUNT = 3
PHASE_COUNT = 5
PROFILE_POINTS = 401
G4_COUNT = 3
X_COUNT = 4


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing shard CSV: {path}")
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise ArithmeticError(f"CSV has no header: {path}")
        return list(reader.fieldnames), list(reader)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ArithmeticError(f"Refusing to write empty final CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def number(row: dict[str, str], key: str) -> float:
    value = row.get(key, "")
    if value == "":
        raise ArithmeticError(f"Missing numeric field {key!r} in row {row}")
    result = float(value)
    if not math.isfinite(result):
        raise ArithmeticError(f"Non-finite value for {key!r}: {value!r}")
    return result


def expected_primary_indices(shard: int) -> set[int]:
    gi = shard // 2
    first_xi = 2 * (shard % 2)
    return {
        ((gi * X_COUNT + xi) * Z_COUNT + zi) * PHASE_COUNT + di + 1
        for xi in (first_xi, first_xi + 1)
        for zi in range(Z_COUNT)
        for di in range(PHASE_COUNT)
    }


def expected_linear_indices(shard: int) -> set[int]:
    gi = shard // 2
    first_xi = 2 * (shard % 2)
    return {
        G4_COUNT * X_COUNT * Z_COUNT * PHASE_COUNT + gi * X_COUNT + xi + 1
        for xi in (first_xi, first_xi + 1)
    }


def main(shards_dir: Path) -> None:
    primary_rows: list[dict[str, str]] = []
    linear_trajectory_rows: list[dict[str, str]] = []
    linear_metadata_rows: list[dict[str, str]] = []
    refinement_rows: list[dict[str, str]] = []
    profile_rows: list[dict[str, str]] = []
    audit_rows: list[dict[str, str]] = []
    profile_headers: list[str] | None = None
    summary_headers: list[str] | None = None

    for shard in range(EXPECTED_SHARDS):
        summary_path = shards_dir / f"{SUMMARY_NAME}_shard_{shard}.csv"
        profile_path = shards_dir / f"{PROFILE_NAME}_shard_{shard}.csv"
        this_summary_header, summary = read_csv(summary_path)
        this_profile_header, profile = read_csv(profile_path)
        if summary_headers is None:
            summary_headers = this_summary_header
        if profile_headers is None:
            profile_headers = this_profile_header
        if this_profile_header != profile_headers:
            raise ArithmeticError(f"Profile CSV columns differ in shard {shard}.")
        # Summary headers may differ for shards that contain one of the two
        # step-refinement rows. The final writer reconstructs the original
        # union-of-row-keys column order after all shards are merged.

        audits = [row for row in summary if row.get("case_index") == "SHARD_AUDIT"]
        if len(audits) != 1:
            raise ArithmeticError(f"Shard {shard} has {len(audits)} SHARD_AUDIT rows.")
        audit = audits[0]
        if int(number(audit, "shard_index")) != shard:
            raise ArithmeticError(f"Shard identity mismatch in {summary_path}.")
        if int(number(audit, "primary_trajectory_count")) != 30:
            raise ArithmeticError(f"Shard {shard} does not contain 30 primary trajectories.")
        if int(number(audit, "linear_validation_count")) != 2:
            raise ArithmeticError(f"Shard {shard} does not contain two linear validations.")
        expected_refinements = 1 if shard in (0, 5) else 0
        if int(number(audit, "step_refinement_count")) != expected_refinements:
            raise ArithmeticError(f"Shard {shard} has an unexpected step-refinement count.")
        if int(number(audit, "unique_reflection_orbits")) != 16:
            raise ArithmeticError(f"Shard {shard} did not check all 16 local reflection orbits.")

        numeric_rows = [
            row for row in summary if row.get("case_index", "").isdigit()
        ]
        this_primary = [
            row for row in numeric_rows
            if row.get("is_linear_validation_case", "").lower() != "true"
        ]
        this_linear_trajectories = [
            row for row in numeric_rows
            if row.get("is_linear_validation_case", "").lower() == "true"
        ]
        this_linear_metadata = [
            row for row in summary
            if row.get("termination") == "linear_validation_only"
        ]
        this_refinements = [
            row for row in summary
            if row.get("case_index", "").startswith("STEP_REFINEMENT_")
        ]

        expected_primary = expected_primary_indices(shard)
        actual_primary = {int(number(row, "case_index")) for row in this_primary}
        if len(this_primary) != 30 or actual_primary != expected_primary:
            raise ArithmeticError(
                f"Shard {shard} primary case coverage mismatch: {sorted(actual_primary)}"
            )
        expected_linear = expected_linear_indices(shard)
        actual_linear = {
            int(number(row, "case_index")) for row in this_linear_trajectories
        }
        if len(this_linear_trajectories) != 2 or actual_linear != expected_linear:
            raise ArithmeticError(
                f"Shard {shard} linear trajectory coverage mismatch: {sorted(actual_linear)}"
            )
        if len(this_linear_metadata) != 2:
            raise ArithmeticError(f"Shard {shard} linear-validation metadata row count is not two.")
        if int(number(audit, "total_nonlinear_trajectories")) != 32:
            raise ArithmeticError(f"Shard {shard} does not report 32 integrated trajectories.")

        expected_profile_cases = expected_primary | expected_linear
        profile_counts = Counter(int(number(row, "case_index")) for row in profile)
        if set(profile_counts) != expected_profile_cases:
            raise ArithmeticError(
                f"Shard {shard} profile case coverage mismatch: {sorted(profile_counts)}"
            )
        if any(count != PROFILE_POINTS for count in profile_counts.values()):
            raise ArithmeticError(
                f"Shard {shard} has a trajectory profile with other than {PROFILE_POINTS} points."
            )
        if len(profile) != 32 * PROFILE_POINTS:
            raise ArithmeticError(f"Shard {shard} profile row count is incorrect.")

        primary_rows.extend(this_primary)
        linear_trajectory_rows.extend(this_linear_trajectories)
        linear_metadata_rows.extend(this_linear_metadata)
        refinement_rows.extend(this_refinements)
        profile_rows.extend(profile)
        audit_rows.append(audit)

    all_primary_indices = {int(number(row, "case_index")) for row in primary_rows}
    expected_all_primary = set(range(1, G4_COUNT * X_COUNT * Z_COUNT * PHASE_COUNT + 1))
    if len(primary_rows) != 180 or all_primary_indices != expected_all_primary:
        raise ArithmeticError("The merged primary grid is not exactly the expected 180 cases.")
    if len(linear_trajectory_rows) != 12 or len(linear_metadata_rows) != 12:
        raise ArithmeticError("The merged output does not contain all 12 linear-validation trajectories and metadata rows.")
    if len(refinement_rows) != 2:
        raise ArithmeticError("The merged output does not contain exactly two step refinements.")
    if len(profile_rows) != 192 * PROFILE_POINTS:
        raise ArithmeticError("The merged profile CSV does not contain 192 complete trajectories.")
    merged_profile_counts = Counter(int(number(row, "case_index")) for row in profile_rows)
    if set(merged_profile_counts) != set(range(1, 193)):
        raise ArithmeticError("The merged profile CSV is missing or duplicates trajectory IDs.")
    if any(count != PROFILE_POINTS for count in merged_profile_counts.values()):
        raise ArithmeticError("The merged profile CSV has incomplete or duplicated trajectory samples.")

    primary_rows.sort(key=lambda row: int(number(row, "case_index")))
    linear_trajectory_rows.sort(key=lambda row: int(number(row, "case_index")))
    linear_metadata_rows.sort(key=lambda row: (number(row, "g4_prime"), number(row, "X_initial")))
    refinement_rows.sort(key=lambda row: row["case_index"])

    sum_keys = (
        "total_nonlinear_trajectories",
        "unique_reflection_orbits",
        "first_V_zero_found",
        "first_H_zero_found",
    )
    max_keys = (
        "max_friedmann_residual",
        "max_constraint_derivative_residual",
        "max_angular_momentum_residual",
        "max_reflection_residual",
        "max_small_amplitude_linear_error",
        "max_step_refinement_relative_error",
        "max_step_refinement_phase_absolute_error",
        "max_step_refinement_event_time_relative_error",
    )
    global_row: dict[str, Any] = {"case_index": "GLOBAL_AUDIT"}
    for key in sum_keys:
        global_row[key] = int(sum(number(row, key) for row in audit_rows))
    for key in max_keys:
        global_row[key] = max(number(row, key) for row in audit_rows)

    for component in ("u", "theta_sum", "q", "p_sum", "h", "N"):
        key = f"reflection_{component}_max_residual"
        global_row[key] = max(number(row, key) for row in audit_rows)

    if global_row["total_nonlinear_trajectories"] != 192:
        raise ArithmeticError("Global trajectory count must be 192 (180 primary + 12 linear).")
    if global_row["unique_reflection_orbits"] != 96:
        raise ArithmeticError("Global reflection-orbit count must be 96.")
    if sum(int(number(row, "primary_trajectory_count")) for row in audit_rows) != 180:
        raise ArithmeticError("Shard primary trajectory counts do not sum to 180.")

    merged_summary = [
        *primary_rows,
        *linear_trajectory_rows,
        *linear_metadata_rows,
        *refinement_rows,
        global_row,
    ]
    merged_profile = sorted(
        profile_rows,
        key=lambda row: (int(number(row, "case_index")), number(row, "tau_Href_t")),
    )

    summary_out = ROOT / "research/data" / f"{SUMMARY_NAME}.csv"
    profile_out = ROOT / "research/data" / f"{PROFILE_NAME}.csv"
    write_csv(summary_out, merged_summary)
    write_csv(profile_out, merged_profile)

    print(f"Validated shards: {EXPECTED_SHARDS}")
    print(f"Primary trajectories: {len(primary_rows)}")
    print(f"Linear-validation trajectories: {len(linear_trajectory_rows)}")
    print(f"Linear-validation metadata rows: {len(linear_metadata_rows)}")
    print(f"Step-refinement checks: {len(refinement_rows)}")
    print(f"Profile points: {len(merged_profile)}")
    print(f"Reflection orbits: {global_row['unique_reflection_orbits']}")
    print(f"Trajectories reaching V=0: {global_row['first_V_zero_found']}")
    print(f"Trajectories reaching H=0: {global_row['first_H_zero_found']}")
    print(f"Maximum Friedmann residual: {global_row['max_friedmann_residual']:.9e}")
    print(f"Maximum constraint-derivative residual: {global_row['max_constraint_derivative_residual']:.9e}")
    print(f"Maximum angular momentum/torque residual: {global_row['max_angular_momentum_residual']:.9e}")
    print(f"Maximum reflection residual: {global_row['max_reflection_residual']:.9e}")
    print(f"Maximum small-amplitude linear error: {global_row['max_small_amplitude_linear_error']:.9e}")
    print(f"Maximum step-refinement state error: {global_row['max_step_refinement_relative_error']:.9e}")
    print(f"Maximum step-refinement event-time error: {global_row['max_step_refinement_event_time_relative_error']:.9e}")
    print(f"Wrote {profile_out}")
    print(f"Wrote {summary_out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge and validate the six nonlinear FRW shards.")
    parser.add_argument("--shards-dir", type=Path, required=True)
    arguments = parser.parse_args()
    main(arguments.shards_dir)
