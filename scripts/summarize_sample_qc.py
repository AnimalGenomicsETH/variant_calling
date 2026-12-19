"""Aggregate per-sample short-read trimming, alignment, dedup, and coverage QC into a 1-row TSV."""

from __future__ import annotations

import argparse
import csv
from datetime import date
import json
import os
from pathlib import Path
import re
from typing import Any

COLUMNS = [
    "rel_path",
    "sample",
    "assay",
    "source_path",
    "aligned_path",
    "aligned_bytes",
    "reference",
    "aligner",
    "aligner_version",
    "date_processed",
    "read_pairs_in",
    "read_pairs_out",
    "pct_pairs_kept",
    "bases_in",
    "bases_out",
    "pct_bases_adapter_trimmed",
    "pct_bases_polyg_trimmed",
    "q30_pct_r1_after",
    "q30_pct_r2_after",
    "examined_reads",
    "duplication_pct",
    "optical_dup_pct",
    "est_library_size",
    "mapped_pct",
    "properly_paired_pct",
    "mq0_pct",
    "mean_read_len",
    "insert_size_mean",
    "insert_size_sd",
    "error_rate",
    "bedcov_depth_threshold",
    "mean_depth",
    "autosomal_mean_depth",
    "pct_bases_ge_depth",
    "x_autosome_ratio",
    "y_autosome_ratio",
]

DEFAULT_AUTOSOME_REGEX = r"^(chr)?\d+$"


def _safe_div(num: float | None, den: float | None, scale: float = 1.0) -> float | None:
    """Return scaled num/den, or None when inputs are missing or den is zero."""
    if num is None or den is None or den == 0:
        return None
    return (num / den) * scale


def _fmt_num(val: float | int | None, decimals: int | None = None) -> str:
    """Format a numeric metric for TSV output, returning empty string when missing."""
    if val is None:
        return ""
    if decimals is None:
        return str(int(val))
    return f"{val:.{decimals}f}"


def _to_int(val: Any) -> int | None:
    """Parse an integer value if present and non-empty."""
    if val is None or val == "":
        return None
    return int(float(val))


def _to_float(val: Any) -> float | None:
    """Parse a float value if present and non-empty."""
    if val is None or val == "":
        return None
    return float(val)


def parse_chelae_metrics(path: Path) -> dict[str, int]:
    """Parse the single-row TSV written by `chelae trim --metrics`."""
    with path.open("r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        row = next(reader, None)
    if row is None:
        raise ValueError(f"Empty chelae metrics TSV: {path}")
    return {k: int(v) for k, v in row.items() if v is not None and v != ""}


def parse_dedup_stats(path: Path) -> dict[str, int]:
    """Parse `samtools markdup -f` output (JSON from `--json`, or plain-text `KEY: VALUE`)."""
    raw = path.read_text().strip()
    if not raw:
        raise ValueError(f"Empty markdup stats file: {path}")

    if raw.startswith("{"):
        data = json.loads(raw)
        return {k: int(v) for k, v in data.items() if isinstance(v, (int, float))}

    parsed: dict[str, int] = {}
    for line in raw.splitlines():
        if ":" not in line:
            continue
        key, val = line.split(":", 1)
        key = key.strip()
        val = val.strip()
        if key == "COMMAND" or not val:
            continue
        try:
            parsed[key] = int(val)
        except ValueError:
            continue
    return parsed


def parse_samtools_stats(path: Path) -> dict[str, float]:
    """Parse `SN` summary lines from `samtools stats`."""
    sn: dict[str, float] = {}
    with path.open("r") as fh:
        for line in fh:
            if not line.startswith("SN\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            key = parts[1].rstrip(":").strip()
            val_str = parts[2].split("#", 1)[0].strip()
            try:
                sn[key] = float(val_str)
            except ValueError:
                continue
    return sn


def _parse_contig_set(val: str | list[Any] | None) -> set[str]:
    """Parse a comma-separated string or sequence of contig names into a set."""
    if val is None:
        return set()
    if isinstance(val, str):
        return {item.strip() for item in val.split(",") if item.strip()}
    return {str(item).strip() for item in val if str(item).strip()}


def parse_bedcov(
    path: Path,
    autosome_regex: str = DEFAULT_AUTOSOME_REGEX,
    autosomes: str | list[Any] | None = None,
    x_chrom: str | list[Any] | None = None,
    y_chrom: str | list[Any] | None = None,
) -> dict[str, float | None]:
    """Aggregate contig-level `samtools bedcov -c -d <depth>` output to genome/sex summaries."""
    auto_set = _parse_contig_set(autosomes)
    auto_re = re.compile(autosome_regex) if not auto_set else None
    x_names = _parse_contig_set(x_chrom) or {"X", "chrX"}
    y_names = _parse_contig_set(y_chrom) or {"Y", "chrY"}

    total_len = 0
    total_depth_sum = 0
    total_ge_depth = 0
    auto_len = 0
    auto_depth_sum = 0
    x_len = 0
    x_depth_sum = 0
    y_len = 0
    y_depth_sum = 0

    with path.open("r") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                raise ValueError(f"Expected >=5 columns from `samtools bedcov -c -d` in {path}: {line!r}")
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            depth_sum = int(parts[3])
            ge_depth = int(parts[4])
            length = end - start
            if length <= 0:
                continue

            total_len += length
            total_depth_sum += depth_sum
            total_ge_depth += ge_depth

            is_auto = (chrom in auto_set) if auto_set else bool(auto_re.match(chrom))
            if is_auto:
                auto_len += length
                auto_depth_sum += depth_sum
            elif chrom in x_names:
                x_len += length
                x_depth_sum += depth_sum
            elif chrom in y_names:
                y_len += length
                y_depth_sum += depth_sum

    mean_depth = _safe_div(total_depth_sum, total_len)
    auto_depth = _safe_div(auto_depth_sum, auto_len)
    pct_ge_depth = _safe_div(total_ge_depth, total_len, 100.0)
    x_depth = _safe_div(x_depth_sum, x_len)
    y_depth = _safe_div(y_depth_sum, y_len)

    return {
        "mean_depth": mean_depth,
        "autosomal_mean_depth": auto_depth,
        "pct_bases_ge_depth": pct_ge_depth,
        "x_autosome_ratio": _safe_div(x_depth, auto_depth),
        "y_autosome_ratio": _safe_div(y_depth, auto_depth),
    }


def build_summary_row(
    *,
    chelae_metrics_path: Path,
    dedup_stats_path: Path,
    samtools_stats_path: Path,
    bedcov_path: Path,
    rel_path: str,
    sample: str,
    assay: str,
    source_path: str,
    aligned_path: str,
    reference: str,
    aligner: str,
    aligner_version: str,
    bedcov_depth_threshold: int,
    autosome_regex: str = DEFAULT_AUTOSOME_REGEX,
    autosomes: str | list[Any] | None = None,
    x_chrom: str | list[Any] | None = None,
    y_chrom: str | list[Any] | None = None,
    date_processed: str | None = None,
) -> dict[str, str]:
    """Combine all per-sample QC metrics into a formatted 1-row dictionary matching COLUMNS."""
    chelae = parse_chelae_metrics(chelae_metrics_path)
    dedup = parse_dedup_stats(dedup_stats_path)
    stats = parse_samtools_stats(samtools_stats_path)
    cov = parse_bedcov(
        bedcov_path,
        autosome_regex=autosome_regex,
        autosomes=autosomes,
        x_chrom=x_chrom or None,
        y_chrom=y_chrom or None,
    )

    aligned_bytes = os.path.getsize(aligned_path) if os.path.exists(aligned_path) else None

    # Chelae TrimMetrics fields
    reads_in = chelae.get("reads_in")
    reads_out = chelae.get("reads_out")
    bases_in = chelae.get("bases_in")
    bases_out = chelae.get("bases_out")
    bases_adapter = chelae.get("bases_trimmed_adapter")
    bases_polyg = chelae.get("bases_trimmed_polyg")
    q30_r1_after = chelae.get("q30_after_r1")
    bases_r1_after = chelae.get("total_bases_after_r1")
    q30_r2_after = chelae.get("q30_after_r2")
    bases_r2_after = chelae.get("total_bases_after_r2")

    # samtools markdup fields
    examined = dedup.get("EXAMINED")
    dup_primary = dedup.get("DUPLICATE PRIMARY TOTAL")
    opt_pair = dedup.get("DUPLICATE PAIR OPTICAL", 0)
    opt_single = dedup.get("DUPLICATE SINGLE OPTICAL", 0)
    opt_total = (opt_pair + opt_single) if examined is not None else None
    est_lib_size = dedup.get("ESTIMATED_LIBRARY_SIZE")

    # samtools stats SN fields
    raw_total_seqs = _to_float(stats.get("raw total sequences"))
    reads_mapped = _to_float(stats.get("reads mapped"))
    reads_prop_paired = _to_float(stats.get("reads properly paired"))
    reads_mq0 = _to_float(stats.get("reads MQ0"))
    prop_paired_pct = _safe_div(reads_prop_paired, raw_total_seqs, 100.0)
    if prop_paired_pct is None:
        prop_paired_pct = _to_float(stats.get("percentage of properly paired reads (%)"))

    return {
        "rel_path": rel_path,
        "sample": sample,
        "assay": assay,
        "source_path": source_path,
        "aligned_path": aligned_path,
        "aligned_bytes": _fmt_num(aligned_bytes),
        "reference": reference,
        "aligner": aligner,
        "aligner_version": aligner_version,
        "date_processed": date_processed or date.today().isoformat(),
        "read_pairs_in": _fmt_num(reads_in),
        "read_pairs_out": _fmt_num(reads_out),
        "pct_pairs_kept": _fmt_num(_safe_div(reads_out, reads_in, 100.0), 2),
        "bases_in": _fmt_num(bases_in),
        "bases_out": _fmt_num(bases_out),
        "pct_bases_adapter_trimmed": _fmt_num(_safe_div(bases_adapter, bases_in, 100.0), 3),
        "pct_bases_polyg_trimmed": _fmt_num(_safe_div(bases_polyg, bases_in, 100.0), 3),
        "q30_pct_r1_after": _fmt_num(_safe_div(q30_r1_after, bases_r1_after, 100.0), 2),
        "q30_pct_r2_after": _fmt_num(_safe_div(q30_r2_after, bases_r2_after, 100.0), 2),
        "examined_reads": _fmt_num(examined),
        "duplication_pct": _fmt_num(_safe_div(dup_primary, examined, 100.0), 2),
        "optical_dup_pct": _fmt_num(_safe_div(opt_total, examined, 100.0), 2),
        "est_library_size": _fmt_num(_to_int(est_lib_size)),
        "mapped_pct": _fmt_num(_safe_div(reads_mapped, raw_total_seqs, 100.0), 2),
        "properly_paired_pct": _fmt_num(prop_paired_pct, 2),
        "mq0_pct": _fmt_num(_safe_div(reads_mq0, reads_mapped, 100.0), 2),
        "mean_read_len": _fmt_num(_to_float(stats.get("average length")), 1),
        "insert_size_mean": _fmt_num(_to_float(stats.get("insert size average")), 1),
        "insert_size_sd": _fmt_num(_to_float(stats.get("insert size standard deviation")), 1),
        "error_rate": _fmt_num(_to_float(stats.get("error rate")), 6),
        "bedcov_depth_threshold": str(bedcov_depth_threshold),
        "mean_depth": _fmt_num(cov["mean_depth"], 3),
        "autosomal_mean_depth": _fmt_num(cov["autosomal_mean_depth"], 3),
        "pct_bases_ge_depth": _fmt_num(cov["pct_bases_ge_depth"], 2),
        "x_autosome_ratio": _fmt_num(cov["x_autosome_ratio"], 3),
        "y_autosome_ratio": _fmt_num(cov["y_autosome_ratio"], 3),
    }


def write_summary_tsv(row: dict[str, str], output_path: Path) -> None:
    """Write the header + single QC summary row as a TSV file."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)


def _run_from_snakemake(smk: Any) -> None:
    row = build_summary_row(
        chelae_metrics_path=Path(smk.input["chelae_metrics"]),
        dedup_stats_path=Path(smk.input["dedup_stats"]),
        samtools_stats_path=Path(smk.input["samtools_stats"]),
        bedcov_path=Path(smk.input["bedcov"]),
        rel_path=str(smk.params["rel_path"]),
        sample=str(smk.params["sample"]),
        assay=str(smk.params["assay"]),
        source_path=str(smk.params["source_path"]),
        aligned_path=str(smk.input["aln"]),
        reference=str(smk.params["reference"]),
        aligner=str(smk.params["aligner"]),
        aligner_version=str(smk.params["aligner_version"]),
        bedcov_depth_threshold=int(smk.params["bedcov_depth_threshold"]),
        autosome_regex=str(smk.params.get("autosome_regex", DEFAULT_AUTOSOME_REGEX)),
        autosomes=smk.params.get("autosomes") or None,
        x_chrom=smk.params.get("x_chrom") or None,
        y_chrom=smk.params.get("y_chrom") or None,
    )
    write_summary_tsv(row, Path(smk.output[0]))


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chelae-metrics", required=True, type=Path)
    parser.add_argument("--dedup-stats", required=True, type=Path)
    parser.add_argument("--samtools-stats", required=True, type=Path)
    parser.add_argument("--bedcov", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--rel-path", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--assay", default="DNA")
    parser.add_argument("--source-path", default="")
    parser.add_argument("--aligned-path", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--aligner", required=True)
    parser.add_argument("--aligner-version", default="")
    parser.add_argument("--bedcov-depth-threshold", type=int, default=10)
    parser.add_argument("--autosome-regex", default=DEFAULT_AUTOSOME_REGEX)
    parser.add_argument(
        "--autosomes",
        default=None,
        help="Comma-separated autosomal contig names (overrides --autosome-regex)",
    )
    parser.add_argument(
        "--x-chrom",
        default=None,
        help="X chromosome contig name(s), comma-separated for aliases (e.g. X,SUPER_X)",
    )
    parser.add_argument(
        "--y-chrom",
        default=None,
        help="Y chromosome contig name(s), comma-separated for aliases (e.g. Y,SUPER_Y)",
    )
    parser.add_argument("--date-processed", default=None)
    return parser


def main() -> None:
    args = _build_arg_parser().parse_args()
    row = build_summary_row(
        chelae_metrics_path=args.chelae_metrics,
        dedup_stats_path=args.dedup_stats,
        samtools_stats_path=args.samtools_stats,
        bedcov_path=args.bedcov,
        rel_path=args.rel_path,
        sample=args.sample,
        assay=args.assay,
        source_path=args.source_path,
        aligned_path=args.aligned_path,
        reference=args.reference,
        aligner=args.aligner,
        aligner_version=args.aligner_version,
        bedcov_depth_threshold=args.bedcov_depth_threshold,
        autosome_regex=args.autosome_regex,
        autosomes=args.autosomes,
        x_chrom=args.x_chrom,
        y_chrom=args.y_chrom,
        date_processed=args.date_processed,
    )
    write_summary_tsv(row, args.output)


if "snakemake" in globals():
    _run_from_snakemake(globals()["snakemake"])
elif __name__ == "__main__":
    main()
