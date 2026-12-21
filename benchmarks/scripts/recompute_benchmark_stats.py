#!/usr/bin/env python3
"""M9C-06: Offline recompute of fastBact benchmark headline statistics.

Pure Python 3 stdlib, no network access, no third-party dependencies, and
deterministic output ordering. Reads the two published comparative matrices:

  1. ``benchmarks/results/M7_COMPARATIVE_MATRIX_500_200.tsv``
     (M7 blind 16-strain panel; wide QUAST layout with ``q500_*`` primary and
     ``q200_*`` secondary strata; fastBact arms ``fastbact_off`` and
     ``fastbact_auto``; competitors ``spades`` / ``shovill`` / ``skesa``).
  2. ``benchmarks/results/PRCA_V2_COMPARATIVE_MATRIX.tsv``
     (PRCA-v2 27-isolate panel; fastBact rows restricted to the current
     ``V2_FASTBACT`` row class; competitors ``spades`` / ``shovill`` / ``skesa``
     / ``unicycler``).

For each matrix and QUAST stratum it recomputes and prints:

  * **Overall Medians** - per-arm medians over completed (numeric) values.
  * **Paired Delta Medians** - median of per-isolate (fastBact arm minus
    competitor) differences over complete-case pairs (both values numeric).
  * **Strict W/T/L** - per competitor and metric, the number of complete-case
    pairs where the fastBact arm is strictly better (``W``), exactly tied
    (``T``), or strictly worse (``L``); missing pairs are counted, never
    zero-filled, and never scored.

It also recomputes the M7 ``fastbact_off`` vs ``fastbact_auto`` read-correction
cost pairing (median paired wall-time and NGA50 deltas) cited in README.md.

Missing/unreadable input files or structurally unusable matrices fail the run
with a non-zero exit status so CI catches repository corruption; a successful
recompute exits ``0``.

Usage (from anywhere; the repository root is inferred from this file's
location and can be overridden with ``--repo-root``)::

    python3 benchmarks/scripts/recompute_benchmark_stats.py
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from statistics import median
from typing import Callable, Dict, List, Optional, Sequence, Tuple

Row = Dict[str, str]

# Metric definitions ---------------------------------------------------------
# Metric label -> "higher" (higher is better) or "lower" (lower is better).
METRIC_DIRECTIONS: Dict[str, str] = {
    "genome_fraction_pct": "higher",
    "nga50_bp": "higher",
    "n50_bp": "higher",
    "extensive_misassemblies": "lower",
    "local_misassemblies": "lower",
    "mismatches_per_100kbp": "lower",
    "indels_per_100kbp": "lower",
    "contigs_ge_500bp": "lower",
    "contigs_ge_200bp": "lower",
    "wall_time_s": "lower",
    "peak_rss_gib": "lower",
}

# QUAST metrics present in every stratum; contigs count is stratum-specific.
_BASE_METRIC_LABELS: Tuple[str, ...] = (
    "genome_fraction_pct",
    "nga50_bp",
    "n50_bp",
    "extensive_misassemblies",
    "local_misassemblies",
    "mismatches_per_100kbp",
    "indels_per_100kbp",
)

# Shared non-QUAST columns present in both matrices (unprefixed).
SHARED_COLUMNS: Tuple[str, ...] = ("wall_time_s", "peak_rss_gib")


def _stratum_columns(prefix: str, contigs_label: str) -> Dict[str, str]:
    """Column mapping for one QUAST stratum of both supported layouts.

    The M7 matrix uses a wide layout (``q500_*`` / ``q200_*`` prefixes); the
    PRCA-v2 matrix uses plain long-layout column names (``prefix=""``).
    """
    columns: Dict[str, str] = {label: prefix + label for label in _BASE_METRIC_LABELS}
    columns[contigs_label] = prefix + contigs_label
    for shared in SHARED_COLUMNS:
        columns[shared] = shared
    return columns


# Stratum "500" (primary) and "200" (secondary) for both matrices.
M7_STRATA: Dict[str, Dict[str, str]] = {
    "500": _stratum_columns("q500_", "contigs_ge_500bp"),
    "200": _stratum_columns("q200_", "contigs_ge_200bp"),
}
PRCA_STRATA: Dict[str, Dict[str, str]] = {
    "500": _stratum_columns("", "contigs_ge_500bp"),
    "200": _stratum_columns("", "contigs_ge_200bp"),
}

M7_FASTBACT_ARMS: Dict[str, str] = {
    "fastbact_off": "fastBact --read-correction off (release-gate primary arm)",
    "fastbact_auto": "fastBact --read-correction auto (optional secondary arm)",
}
M7_COMPETITORS: Tuple[str, ...] = ("spades", "shovill", "skesa")

PRCA_FASTBACT_ARM: str = "fastBact"
PRCA_FASTBACT_ROW_CLASS: str = "V2_FASTBACT"
PRCA_COMPETITORS: Tuple[str, ...] = ("spades", "shovill", "skesa", "unicycler")


# Parsing helpers -------------------------------------------------------------
def parse_number(raw: Optional[str]) -> Optional[float]:
    """Parse a TSV cell into a float, returning ``None`` for missing values.

    ``NA``-style sentinels (``NA``, ``NA (...)``, ``NOT_MEASURED``, empty
    cells, non-numeric text) map to ``None``; NA values are never zero-filled.
    """
    if raw is None:
        return None
    text = raw.strip()
    if not text or text.startswith("NA") or text == "NOT_MEASURED":
        return None
    try:
        return float(text)
    except ValueError:
        return None


def read_matrix(path: Path) -> List[Row]:
    """Read a TSV comparative matrix into dictionaries keyed by header."""
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def index_by_isolate(
    rows: Sequence[Row],
    arm_column: str,
    arm: str,
    extra_filter: Optional[Callable[[Row], bool]] = None,
) -> Dict[str, Row]:
    """Index matrix rows of one arm by ``dataset_id`` (one row per isolate)."""
    index: Dict[str, Row] = {}
    for row in rows:
        if row.get(arm_column) != arm:
            continue
        if extra_filter is not None and not extra_filter(row):
            continue
        isolate = row.get("dataset_id", "")
        if isolate in index:
            raise SystemExit(
                f"STRUCTURAL_ERROR: duplicate row for arm '{arm}' isolate '{isolate}'"
            )
        index[isolate] = row
    return index


def metric_value(row: Row, column: str) -> Optional[float]:
    return parse_number(row.get(column))


# Statistics ------------------------------------------------------------------
def arm_medians(
    index: Dict[str, Row], columns: Dict[str, str]
) -> Dict[str, Tuple[Optional[float], int]]:
    """Compute per-arm overall medians: label -> (median, n_numeric)."""
    results: Dict[str, Tuple[Optional[float], int]] = {}
    for label, column in columns.items():
        values = [
            v
            for v in (metric_value(row, column) for row in index.values())
            if v is not None
        ]
        results[label] = (median(values) if values else None, len(values))
    return results


PairStats = Dict[str, object]


def paired_stats(
    fastbact_index: Dict[str, Row],
    comparator_index: Dict[str, Row],
    columns: Dict[str, str],
) -> Dict[str, PairStats]:
    """Complete-case paired deltas and strict W/T/L per metric.

    Differences are ``fastbact_index`` minus ``comparator_index`` per shared
    isolate. A pair counts as ``win`` when the fastBact value is strictly
    better under the metric direction, ``tie`` when exactly equal, ``loss``
    when strictly worse; pairs with a missing value on either side are
    counted as ``missing`` and never scored or zero-filled.
    """
    results: Dict[str, PairStats] = {}
    shared = sorted(set(fastbact_index) & set(comparator_index))
    for label, column in columns.items():
        direction = METRIC_DIRECTIONS[label]
        win = tie = loss = missing = 0
        deltas: List[float] = []
        for isolate in shared:
            fb = metric_value(fastbact_index[isolate], column)
            comp = metric_value(comparator_index[isolate], column)
            if fb is None or comp is None:
                missing += 1
                continue
            delta = fb - comp
            deltas.append(delta)
            if delta == 0:
                tie += 1
            elif (delta > 0 and direction == "higher") or (
                delta < 0 and direction == "lower"
            ):
                win += 1
            else:
                loss += 1
        results[label] = {
            "win": win,
            "tie": tie,
            "loss": loss,
            "missing": missing,
            "n_pairs": len(deltas),
            "median_delta": median(deltas) if deltas else None,
        }
    return results


# Formatting ------------------------------------------------------------------
def fmt_number(value: object) -> str:
    """Format a statistic deterministically: integers clean, else <= 4 dp."""
    if not isinstance(value, float) or isinstance(value, bool):
        return "NA"
    if value.is_integer():
        return str(int(value))
    return f"{value:.4f}".rstrip("0").rstrip(".")


def print_arm_overall_medians(
    index: Dict[str, Row], columns: Dict[str, str], indent: str = "    "
) -> None:
    for label, (med, count) in arm_medians(index, columns).items():
        print(f"{indent}overall median {label:<26} = {fmt_number(med):>12}  (n={count})")


def print_paired_section(
    primary_index: Dict[str, Row],
    comparator_index: Dict[str, Row],
    comparator: str,
    primary_arm: str,
    columns: Dict[str, str],
    indent: str = "    ",
) -> None:
    shared = len(set(primary_index) & set(comparator_index))
    print(f"{indent}paired: {primary_arm} vs {comparator} (shared isolates={shared})")
    stats = paired_stats(primary_index, comparator_index, columns)
    for label in columns:
        s = stats[label]
        print(
            f"{indent}  {label:<26} W/T/L={s['win']}/{s['tie']}/{s['loss']}"
            f"  median d({primary_arm}-{comparator})={fmt_number(s['median_delta']):>12}"
            f"  pairs={s['n_pairs']} missing={s['missing']}"
        )


def print_matrix_report(
    title: str,
    strata: Dict[str, Dict[str, str]],
    fastbact_arms: Dict[str, str],
    competitors: Sequence[str],
    rows: Sequence[Row],
    arm_column: str,
    fastbact_filter: Optional[Callable[[Row], bool]] = None,
    read_correction_pair: Optional[Tuple[str, str]] = None,
) -> None:
    """Print the full Overall Medians / Paired Delta / Strict W/T/L report."""
    print("=" * 78)
    print(title)
    print("=" * 78)
    primary_arm = next(iter(fastbact_arms))
    for stratum, columns in strata.items():
        print("")
        print(
            f"-- QUAST stratum: >= {stratum} bp "
            f"({'primary' if stratum == '500' else 'secondary'})"
        )
        for arm, description in fastbact_arms.items():
            index = index_by_isolate(rows, arm_column, arm, fastbact_filter)
            print(f"  [{arm}] {description} (n={len(index)} isolates)")
            print_arm_overall_medians(index, columns)
        print("")
        primary_index = index_by_isolate(
            rows, arm_column, primary_arm, fastbact_filter
        )
        for competitor in competitors:
            comparator_index = index_by_isolate(rows, arm_column, competitor)
            print_paired_section(
                primary_index, comparator_index, competitor, primary_arm, columns
            )
    if read_correction_pair is not None:
        arm_a, arm_b = read_correction_pair
        idx_a = index_by_isolate(rows, arm_column, arm_a)
        idx_b = index_by_isolate(rows, arm_column, arm_b)
        pair_columns = {
            "wall_time_s": "wall_time_s",
            "nga50_bp": strata["500"]["nga50_bp"],
        }
        print("")
        print(f"-- Read-correction cost pairing: {arm_b} minus {arm_a}")
        print(f"  QUAST stratum >= 500 bp (primary):")
        stats = paired_stats(idx_b, idx_a, pair_columns)
        for label in pair_columns:
            s = stats[label]
            print(
                f"    {label:<26} median d({arm_b}-{arm_a})="
                f"{fmt_number(s['median_delta']):>12}"
                f"  pairs={s['n_pairs']} missing={s['missing']}"
            )


# Entry point -----------------------------------------------------------------
def main(argv: Optional[Sequence[str]] = None) -> int:
    script_path = Path(__file__).resolve()
    default_repo_root = script_path.parents[2]
    parser = argparse.ArgumentParser(
        description=(
            "M9C-06: recompute Overall Medians, Paired Delta Medians, and "
            "Strict W/T/L from the published fastBact comparative matrices "
            "(offline, pure Python stdlib)."
        )
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=default_repo_root,
        help="Repository root (default: inferred from this script's location)",
    )
    args = parser.parse_args(argv)

    m7_path = (
        args.repo_root / "benchmarks" / "results" / "M7_COMPARATIVE_MATRIX_500_200.tsv"
    )
    prca_path = (
        args.repo_root / "benchmarks" / "results" / "PRCA_V2_COMPARATIVE_MATRIX.tsv"
    )

    for path in (m7_path, prca_path):
        if not path.is_file():
            print(f"INPUT_ERROR: missing required matrix {path}", file=sys.stderr)
            return 2

    try:
        m7_rows = read_matrix(m7_path)
        prca_rows = read_matrix(prca_path)
    except (OSError, csv.Error) as exc:
        print(f"INPUT_ERROR: failed to read matrices: {exc}", file=sys.stderr)
        return 2

    if not m7_rows or not prca_rows:
        print("INPUT_ERROR: one or both matrices are empty", file=sys.stderr)
        return 2

    def prca_v2_filter(row: Row) -> bool:
        return row.get("prca_v2_row_class") == PRCA_FASTBACT_ROW_CLASS

    print_matrix_report(
        title=(
            "M7 blind 16-strain panel (frozen release candidate edaab15e; "
            "source M7_COMPARATIVE_MATRIX_500_200.tsv)"
        ),
        strata=M7_STRATA,
        fastbact_arms=M7_FASTBACT_ARMS,
        competitors=M7_COMPETITORS,
        rows=m7_rows,
        arm_column="arm",
        read_correction_pair=("fastbact_off", "fastbact_auto"),
    )
    print("")
    print_matrix_report(
        title=(
            "PRCA-v2 27-isolate panel (current V2_FASTBACT row class; "
            "source PRCA_V2_COMPARATIVE_MATRIX.tsv)"
        ),
        strata=PRCA_STRATA,
        fastbact_arms={
            PRCA_FASTBACT_ARM: (
                "fastBact (PRCA-v2 current row class "
                f"{PRCA_FASTBACT_ROW_CLASS}; historical V1 rows excluded)"
            )
        },
        competitors=PRCA_COMPETITORS,
        rows=prca_rows,
        arm_column="tool",
        fastbact_filter=prca_v2_filter,
    )

    print("")
    print(
        "RECOMPUTE_BENCHMARK_STATS_OK: Overall Medians, Paired Delta Medians, "
        "and Strict W/T/L recomputed offline for both published matrices."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
