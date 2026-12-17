"""Merge 192 independent nonlinear FRW trajectories and audit reflection pairs."""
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
PRIMARY_COUNT = 180
LINEAR_COUNT = 12
PROFILE_POINTS = 401
G4_COUNT = 3
X_COUNT = 4
Z_COUNT = 3
PHASE_COUNT = 5
REFLECTION_TOLERANCE = 2e-6
LINEAR_VALIDATION_TOLERANCE = 2.0e-5
LINEAR_MODE_CONVERGENCE_TOLERANCE = 2.0e-6
LINEAR_LIOUVILLE_TOLERANCE = 2.0e-6
LINEAR_MAX_PHASE_DEVIATION = 1.0e-3


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing trajectory result: {path}")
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


def finite_field(row: dict[str, str], key: str) -> bool:
    value = row.get(key, "")
    if value == "":
        return False
    try:
        return math.isfinite(float(value))
    except ValueError:
        return False


def decode_primary_id(case_id: int) -> tuple[int, int, int, int]:
    gi, local = divmod(case_id - 1, 60)
    xi, local = divmod(local, 15)
    zi, di = divmod(local, 5)
    return gi, xi, zi, di


def encode_primary_id(gi: int, xi: int, zi: int, di: int) -> int:
    return ((gi * X_COUNT + xi) * Z_COUNT + zi) * PHASE_COUNT + di + 1


def main(cases_dir: Path, reflection_dir: Path) -> None:
    primary_rows: list[dict[str, str]] = []
    linear_rows: list[dict[str, str]] = []
    linear_metadata_rows: list[dict[str, str]] = []
    refinement_rows: list[dict[str, str]] = []
    all_profile_rows: list[dict[str, str]] = []

    for case_id in range(1, PRIMARY_COUNT + LINEAR_COUNT + 1):
        summary_path = cases_dir / f"summary_case_{case_id}.csv"
        profile_path = cases_dir / f"profile_case_{case_id}.csv"
        _summary_header, summary = read_csv(summary_path)
        _profile_header, profile = read_csv(profile_path)

        numeric_rows = [
            row for row in summary if row.get("case_index", "").isdigit()
        ]
        step_rows = [
            row for row in summary
            if row.get("case_index", "").startswith("STEP_REFINEMENT_")
        ]
        metadata_rows = [
            row for row in summary
            if row.get("termination") == "linear_validation_only"
        ]
        if len(numeric_rows) != 1:
            raise ArithmeticError(
                f"Case {case_id} has {len(numeric_rows)} numeric summary rows; expected one."
            )
        trajectory = numeric_rows[0]
        if int(number(trajectory, "case_index")) != case_id:
            raise ArithmeticError(f"Wrong summary case ID in {summary_path}.")
        is_linear = trajectory.get("is_linear_validation_case", "").lower() == "true"
        if is_linear != (case_id > PRIMARY_COUNT):
            raise ArithmeticError(f"Linear-validation flag mismatch for case {case_id}.")

        if case_id <= PRIMARY_COUNT:
            if metadata_rows:
                raise ArithmeticError(f"Primary case {case_id} contains linear metadata.")
            primary_rows.append(trajectory)
            expected_refinement_count = 1 if case_id in (23, 176) else 0
        else:
            if len(metadata_rows) != 1:
                raise ArithmeticError(f"Linear case {case_id} must have one metadata row.")
            linear_rows.append(trajectory)
            linear_metadata_rows.extend(metadata_rows)
            expected_refinement_count = 0
        if len(step_rows) != expected_refinement_count:
            raise ArithmeticError(f"Wrong step-refinement row count for case {case_id}.")
        refinement_rows.extend(step_rows)

        if len(profile) != PROFILE_POINTS:
            raise ArithmeticError(
                f"Case {case_id} has {len(profile)} profile points; expected {PROFILE_POINTS}."
            )
        if {int(number(row, "case_index")) for row in profile} != {case_id}:
            raise ArithmeticError(f"Profile ID mismatch in {profile_path}.")
        all_profile_rows.extend(profile)

    if len(primary_rows) != PRIMARY_COUNT:
        raise ArithmeticError(f"Expected 180 primary trajectories; got {len(primary_rows)}.")
    if len(linear_rows) != LINEAR_COUNT or len(linear_metadata_rows) != LINEAR_COUNT:
        raise ArithmeticError("Expected 12 linear trajectories and 12 metadata rows.")
    if len(refinement_rows) != 2:
        raise ArithmeticError(f"Expected two step-refinement rows; got {len(refinement_rows)}.")
    if len(all_profile_rows) != (PRIMARY_COUNT + LINEAR_COUNT) * PROFILE_POINTS:
        raise ArithmeticError("Merged profile row count does not equal 192 x 401.")

    expected_reflection_pairs: list[tuple[int, int]] = []
    for case_id in range(1, PRIMARY_COUNT + 1):
        gi, xi, zi, di = decode_primary_id(case_id)
        partner_id = encode_primary_id(gi, xi, Z_COUNT - 1 - zi, PHASE_COUNT - 1 - di)
        if case_id <= partner_id:
            expected_reflection_pairs.append((case_id, partner_id))
    if len(expected_reflection_pairs) != 96:
        raise ArithmeticError(f"Expected 96 reflection orbits; got {len(expected_reflection_pairs)}.")

    reflection_files = list(reflection_dir.glob("reflection_pair_*.csv"))
    if len(reflection_files) != 96:
        raise ArithmeticError(f"Expected 96 dense-output reflection artifacts; got {len(reflection_files)}.")
    reflection_max: dict[str, float] = {}
    required_reflection_components = {
        f"expanding_{key}"
        for key in ("u", "theta_sum", "q", "p_sum", "h", "N")
    } | {
        f"cosmic_{key}"
        for key in ("u", "theta_sum", "q", "p_sum", "h", "N")
    } | {
        "expanding_cosmic_time_relative",
        "switch_measure_relative_difference",
        "switch_time_relative_difference",
    }

    reflection_orbits = 0
    for pair_index, (left_id, right_id) in enumerate(expected_reflection_pairs):
        path = reflection_dir / f"reflection_pair_{pair_index}.csv"
        _header, rows = read_csv(path)
        if len(rows) != 1:
            raise ArithmeticError(f"{path} must contain exactly one row.")
        row = rows[0]
        if (
            int(number(row, "pair_index")) != pair_index
            or int(number(row, "case_id_left")) != left_id
            or int(number(row, "case_id_right")) != right_id
        ):
            raise ArithmeticError(
                f"Wrong orbit identity in {path}; expected {left_id}/{right_id}."
            )

        present_components = set()
        for field in row:
            if (
                field.startswith("reflection_")
                and field.endswith("_residual")
                and field != "reflection_max_residual"
            ):
                component = field[len("reflection_"):-len("_residual")]
                value = number(row, field)
                present_components.add(component)
                reflection_max[component] = max(
                    reflection_max.get(component, 0.0), value
                )

        required = required_reflection_components
        if int(number(row, "cosmic_stage")) == 0:
            required = {
                key for key in required if key.startswith("expanding_")
            }
        missing = required - present_components
        if missing:
            raise ArithmeticError(
                f"Reflection artifact {path} is missing required diagnostics: "
                + ", ".join(sorted(missing))
            )

        reported_max = number(row, "reflection_max_residual")
        computed_max = max(
            number(row, field)
            for field in row
            if (
                field.startswith("reflection_")
                and field.endswith("_residual")
                and field != "reflection_max_residual"
            )
        )
        if abs(reported_max - computed_max) > 5e-12 * max(1.0, computed_max):
            raise ArithmeticError(
                f"Reflection maximum is inconsistent in {path}: "
                f"reported={reported_max:.3e}, computed={computed_max:.3e}."
            )
        if reported_max > REFLECTION_TOLERANCE:
            raise ArithmeticError(
                f"Reflection pair {left_id}/{right_id} failed: "
                f"{reported_max:.3e} > {REFLECTION_TOLERANCE:.3e}."
            )
        reflection_orbits += 1

    if reflection_orbits != 96:
        raise ArithmeticError(
            f"Expected 96 validated reflection orbits; got {reflection_orbits}."
        )
    reflection_residual = max(reflection_max.values())
    if reflection_residual > REFLECTION_TOLERANCE:
        details = ", ".join(
            f"{key}={value:.3e}" for key, value in sorted(reflection_max.items())
        )
        raise ArithmeticError(
            f"Dense-output reflection audit failed: {details}; "
            f"limit={REFLECTION_TOLERANCE:.3e}."
        )

    primary_rows.sort(key=lambda row: int(number(row, "case_index")))
    linear_rows.sort(key=lambda row: int(number(row, "case_index")))
    linear_metadata_rows.sort(
        key=lambda row: (number(row, "g4_prime"), number(row, "X_initial"))
    )
    refinement_rows.sort(key=lambda row: row["case_index"])
    trajectory_rows = primary_rows + linear_rows

    finite_event_errors = [
        float(row[key])
        for row in refinement_rows
        for key in (
            "first_potential_zero_time_relative_error",
            "first_hubble_zero_time_relative_error",
        )
        if finite_field(row, key)
    ]
    summary_global = {
        "total_nonlinear_trajectories": len(trajectory_rows),
        "unique_reflection_orbits": reflection_orbits,
        "first_V_zero_found": sum(finite_field(row, "first_V_zero_tau") for row in trajectory_rows),
        "first_H_zero_found": sum(finite_field(row, "first_H_zero_tau") for row in trajectory_rows),
        "max_friedmann_residual": max(
            number(row, "friedmann_max_relative_residual") for row in trajectory_rows
        ),
        "max_constraint_derivative_residual": max(
            number(row, "constraint_derivative_max_relative_residual") for row in trajectory_rows
        ),
        "max_angular_momentum_residual": max(
            number(row, "canonical_angular_momentum_torque_max_relative_residual")
            for row in trajectory_rows
        ),
        "max_reflection_residual": reflection_residual,
        "max_small_amplitude_linear_error": max(
            number(row, "linear_validation_relative_error")
            for row in linear_metadata_rows
        ),
        "max_small_amplitude_linear_mode_convergence_error": max(
            number(row, "linear_validation_mode_convergence_relative_error")
            for row in linear_metadata_rows
        ),
        "max_small_amplitude_linear_liouville_residual": max(
            number(row, "linear_validation_liouville_max_relative_residual")
            for row in linear_metadata_rows
        ),
        "max_small_amplitude_linear_phase_deviation": max(
            number(row, "linear_validation_max_abs_phase_deviation")
            for row in linear_metadata_rows
        ),

        "max_step_refinement_relative_error": max(
            (number(row, "maximum_state_relative_error") for row in refinement_rows),
            default=0.0,
        ),
        "max_step_refinement_phase_absolute_error": max(
            (number(row, "maximum_phase_absolute_error") for row in refinement_rows),
            default=0.0,
        ),
        "max_step_refinement_event_time_relative_error": max(finite_event_errors, default=0.0),
    }
    linear_error_max = summary_global["max_small_amplitude_linear_error"]
    linear_mode_max = summary_global["max_small_amplitude_linear_mode_convergence_error"]
    linear_liouville_max = summary_global["max_small_amplitude_linear_liouville_residual"]
    linear_phase_max = summary_global["max_small_amplitude_linear_phase_deviation"]
    linear_checks = (
        ("small-amplitude nonlinear/linear error", linear_error_max, LINEAR_VALIDATION_TOLERANCE),
        ("linear-mode refinement error", linear_mode_max, LINEAR_MODE_CONVERGENCE_TOLERANCE),
        ("linear-mode Liouville residual", linear_liouville_max, LINEAR_LIOUVILLE_TOLERANCE),
    )
    failed_linear_checks = [
        f"{name}={value:.3e} > {tolerance:.3e}"
        for name, value, tolerance in linear_checks if value > tolerance
    ]
    if linear_phase_max > LINEAR_MAX_PHASE_DEVIATION*(1.0+2.0e-6):
        failed_linear_checks.append(
            f"linear phase deviation={linear_phase_max:.3e} > {LINEAR_MAX_PHASE_DEVIATION:.3e}"
        )
    if failed_linear_checks:
        raise ArithmeticError("Global linear-validation audit failed: "+"; ".join(failed_linear_checks))

    global_row = {
        "case_index": "GLOBAL_AUDIT",
        **summary_global,
        **{f"reflection_{key}_max_residual": value for key, value in reflection_max.items()},
    }

    merged_summary = [
        *primary_rows,
        *linear_rows,
        *linear_metadata_rows,
        *refinement_rows,
        global_row,
    ]
    all_profile_rows.sort(
        key=lambda row: (int(number(row, "case_index")), number(row, "tau_Href_t"))
    )

    output_dir = ROOT / "research/data"
    summary_out = output_dir / f"{SUMMARY_NAME}.csv"
    profile_out = output_dir / f"{PROFILE_NAME}.csv"
    write_csv(summary_out, merged_summary)
    write_csv(profile_out, all_profile_rows)

    print("Validated independent nonlinear trajectory jobs.")
    print(f"Primary trajectories: {len(primary_rows)}")
    print(f"Linear-validation trajectories: {len(linear_rows)}")
    print(f"Step-refinement checks: {len(refinement_rows)}")
    print(f"Profile points: {len(all_profile_rows)}")
    print(f"Reflection orbits: {reflection_orbits}")
    print(f"Trajectories reaching V=0: {summary_global['first_V_zero_found']}")
    print(f"Trajectories reaching H=0: {summary_global['first_H_zero_found']}")
    print(f"Maximum Friedmann residual: {summary_global['max_friedmann_residual']:.9e}")
    print(f"Maximum constraint-derivative residual: {summary_global['max_constraint_derivative_residual']:.9e}")
    print(f"Maximum angular momentum/torque residual: {summary_global['max_angular_momentum_residual']:.9e}")
    print(f"Maximum reflection residual: {reflection_residual:.9e}")
    print(f"Maximum small-amplitude linear error: {summary_global['max_small_amplitude_linear_error']:.9e}")
    print(f"Maximum step-refinement state error: {summary_global['max_step_refinement_relative_error']:.9e}")
    print(f"Maximum step-refinement event-time error: {summary_global['max_step_refinement_event_time_relative_error']:.9e}")
    print(f"Wrote {profile_out}")
    print(f"Wrote {summary_out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases-dir", type=Path, required=True)
    parser.add_argument("--reflection-dir", type=Path, required=True)
    args = parser.parse_args()
    main(args.cases_dir, args.reflection_dir)
