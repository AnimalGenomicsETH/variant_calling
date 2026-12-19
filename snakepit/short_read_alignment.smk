"""
Align short-read paired-end libraries (from archived uCRAM or FASTQ) and emit a single
1-row-per-sample QC table (`summary/batch_qc.tsv`) for manual append to a master sheet.

Supports both DNA aligners (`minibwa`, `bwa`, `strobe`) and RNA aligners (`STAR`, `mm2`).
Raw tool QC outputs (`chelae.tsv`, `dedup.json`, `stats.sn`, `bedcov`) and trimmed FASTQs
are marked `temp()` and deleted after each sample's 1-row summary TSV is produced.

Config keys:
  samples_csv:          Sample manifest (.csv or .tsv) with `rel_path`/`sample` and either
                        `ucram_path` or `r1_path`+`r2_path` (preferred)
  short_reads:          Legacy CSV with `sample` + 2 FASTQ path columns (still supported)
  ref:                  Registry key in config/references.yaml (e.g. BTA_ARS-UCD2.0, SSC_Sscrofa11.1, CEL_mCerEla1.1)
  reference:            Direct FASTA path (overrides registry or for ad-hoc runs)
  references_yaml:      Override path to references.yaml (default: ../config/references.yaml)
  reference_name:       Short label for `reference` column (default: ref key or FASTA stem)
  minibwa_index:        Override pre-built minibwa index prefix (default: registry or index/<stem>)
  bwamem2_index:        Override pre-built bwa-mem2 index prefix (default: registry or reference FASTA)
  aligner / aligners:   minibwa | bwa | strobe | STAR | mm2 (default: minibwa)
  aligner_version:      Aligner version string recorded in master sheet (default: "")
  assay:                Default assay if `assay` column is absent (default: RNA if RNA=true else DNA)
  output_ext:           cram | bam (default: cram)
  bedcov_depth:         Depth threshold for `samtools bedcov -d` (default: 10)
  min_length:           Minimum post-trim read length for `chelae trim` (default: 50)
  RNA / trim_polyx:     Pass `--trim-polyx` to `chelae trim` (default: false)
  optical_dup_distance: Optional `-d <px>` for `samtools markdup` (e.g. 2500 for NovaSeq)
  autosomes:            Explicit autosomal contig list/CSV (overrides autosome_regex)
  autosome_regex:       Regex for autosomes (default: registry or ^(chr)?\\d+$)
  x_chrom / y_chrom:    X/Y contig name(s), comma-separated for aliases (default: registry or X/chrX, Y/chrY)
  GTF / WASP / VCF:     Optional RNA annotation / WASP filtering inputs for STAR/mm2
"""

from pathlib import Path
import shlex
import polars as pl
import yaml
from snakemake.utils import min_version

min_version("8.28")


def _ref_stem(ref_path: str) -> str:
    name = Path(ref_path).name
    for suffix in (".gz", ".bgz", ".fa", ".fasta", ".fna"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name


def _csv_contigs(val) -> str:
    if not val:
        return ""
    if isinstance(val, (list, tuple)):
        return ",".join(str(x).strip() for x in val if str(x).strip())
    return ",".join(x.strip() for x in str(val).split(",") if x.strip())


def _load_reference_config(cfg: dict) -> dict[str, str]:
    default_registry = Path(workflow.basedir).parent / "config" / "references.yaml"
    ref_key = cfg.get("ref")
    entry: dict = {}

    if ref_key:
        registry_path = Path(cfg.get("references_yaml", default_registry))
        if not registry_path.exists():
            raise FileNotFoundError(f"references.yaml not found at {registry_path}")
        registry = yaml.safe_load(registry_path.read_text()) or {}
        refs = registry.get("references") or {}
        if ref_key not in refs:
            available = ", ".join(sorted(refs)) or "<none>"
            raise ValueError(
                f"Unknown ref={ref_key!r} in {registry_path}. Available keys: {available}"
            )
        entry = refs[ref_key] or {}

    reference = cfg.get("reference", entry.get("fasta"))
    if not reference:
        raise ValueError("Provide either config['ref'] (registry key) or config['reference'] (FASTA path)")
    reference = str(reference)
    ref_stem = _ref_stem(reference)

    return {
        "reference": reference,
        "ref_stem": ref_stem,
        "reference_name": str(cfg.get("reference_name", ref_key or ref_stem)),
        "minibwa_index": str(cfg.get("minibwa_index", entry.get("minibwa_index") or "")),
        "bwamem2_index": str(cfg.get("bwamem2_index", entry.get("bwamem2_index") or "")),
        "autosomes": _csv_contigs(cfg.get("autosomes", entry.get("autosomes"))),
        "autosome_regex": str(cfg.get("autosome_regex", entry.get("autosome_regex") or r"^(chr)?\d+$")),
        "x_chrom": _csv_contigs(cfg.get("x_chrom", entry.get("x_chrom"))),
        "y_chrom": _csv_contigs(cfg.get("y_chrom", entry.get("y_chrom"))),
    }


def _load_samples(cfg: dict, default_assay: str) -> dict[str, dict[str, object]]:
    samples: dict[str, dict[str, object]] = {}

    if "samples_csv" in cfg:
        manifest_path = Path(cfg["samples_csv"])
        sep = "\t" if manifest_path.suffix.lower() == ".tsv" else ","
        df = pl.read_csv(manifest_path, separator=sep, infer_schema_length=0)
        cols = set(df.columns)
        if "rel_path" not in cols and "sample" not in cols:
            raise ValueError(f"Manifest {manifest_path} must contain 'rel_path' and/or 'sample'")

        for row in df.iter_rows(named=True):
            key = (row.get("rel_path") or row.get("sample") or "").strip()
            if not key:
                raise ValueError(f"Empty sample key in manifest {manifest_path}: {row}")
            if key in samples:
                raise ValueError(f"Duplicate sample key {key!r} in manifest {manifest_path}")

            sample_id = (row.get("sample") or Path(key).name).strip()
            assay = (row.get("assay") or default_assay).strip()
            ucram = (row.get("ucram_path") or "").strip()
            r1 = (row.get("r1_path") or "").strip()
            r2 = (row.get("r2_path") or "").strip()

            if ucram:
                source_type = "ucram"
                source_path = ucram
                inputs = [ucram]
            elif r1 and r2:
                source_type = "fastq"
                source_path = f"{r1};{r2}"
                inputs = [r1, r2]
            else:
                raise ValueError(
                    f"Sample {key!r} must specify either 'ucram_path' or both 'r1_path' and 'r2_path'"
                )

            samples[key] = {
                "rel_path": key,
                "sample": sample_id,
                "assay": assay,
                "source_type": source_type,
                "source_path": source_path,
                "inputs": inputs,
            }
        return samples

    if "short_reads" in cfg:
        manifest_path = Path(cfg["short_reads"])
        sep = "\t" if manifest_path.suffix.lower() == ".tsv" else ","
        rows_by_key = pl.read_csv(manifest_path, separator=sep, infer_schema_length=0).rows_by_key(
            key=["sample"], unique=True
        )
        for sample_id, vals in rows_by_key.items():
            if len(vals) != 2:
                raise ValueError(
                    f"Legacy short_reads row for {sample_id!r} must have exactly 2 FASTQ columns, got {len(vals)}"
                )
            r1, r2 = (str(vals[0]).strip(), str(vals[1]).strip())
            samples[str(sample_id)] = {
                "rel_path": str(sample_id),
                "sample": str(sample_id),
                "assay": default_assay,
                "source_type": "fastq",
                "source_path": f"{r1};{r2}",
                "inputs": [r1, r2],
            }
        return samples

    raise ValueError("Provide either config['samples_csv'] or config['short_reads']")


IS_RNA = bool(config.get("RNA", False))
TRIM_POLYX = bool(config.get("trim_polyx", IS_RNA))
DEFAULT_ASSAY = str(config.get("assay", "RNA" if IS_RNA else "DNA"))

REF_CFG = _load_reference_config(config)
REFERENCE = REF_CFG["reference"]
REF_STEM = REF_CFG["ref_stem"]
REFERENCE_NAME = REF_CFG["reference_name"]
MINIBWA_INDEX_PREFIX = REF_CFG["minibwa_index"]
BWAMEM2_INDEX_PREFIX = REF_CFG["bwamem2_index"]
MINIBWA_L2B = f"{MINIBWA_INDEX_PREFIX}.l2b" if MINIBWA_INDEX_PREFIX else f"index/{REF_STEM}.l2b"
MINIBWA_MBW = f"{MINIBWA_INDEX_PREFIX}.mbw" if MINIBWA_INDEX_PREFIX else f"index/{REF_STEM}.mbw"
BWAMEM2_PREFIX = BWAMEM2_INDEX_PREFIX or REFERENCE

_aligner_cfg = config.get("aligner", config.get("aligners", "minibwa"))
ALIGNERS = [_aligner_cfg] if isinstance(_aligner_cfg, str) else list(_aligner_cfg)
VALID_ALIGNERS = ("minibwa", "bwa", "strobe", "STAR", "mm2")
for _aln in ALIGNERS:
    if _aln not in VALID_ALIGNERS:
        raise ValueError(f"Unsupported aligner={_aln!r}; expected one of {VALID_ALIGNERS}")

ALIGNER_VERSION = str(config.get("aligner_version", ""))
OUTPUT_EXT = str(config.get("output_ext", "cram"))
if OUTPUT_EXT not in ("cram", "bam"):
    raise ValueError(f"Unsupported output_ext={OUTPUT_EXT!r}; expected 'cram' or 'bam'")
INDEX_EXT = "crai" if OUTPUT_EXT == "cram" else "bai"

BEDCOV_DEPTH = int(config.get("bedcov_depth", 10))
MIN_LENGTH = int(config.get("min_length", 50))
OPTICAL_DUP_DIST = config.get("optical_dup_distance")
AUTOSOMES = REF_CFG["autosomes"]
AUTOSOME_REGEX = REF_CFG["autosome_regex"]
X_CHROM = REF_CFG["x_chrom"]
Y_CHROM = REF_CFG["y_chrom"]

SAMPLES = _load_samples(config, DEFAULT_ASSAY)


wildcard_constraints:
    aligner="minibwa|bwa|strobe|STAR|mm2",


localrules:
    paftools_gff2bed,
    summarize_sample_qc,
    summarize_batch_qc,


rule all:
    input:
        expand(f"alignments/{{key}}.{{aligner}}.{OUTPUT_EXT}", key=SAMPLES, aligner=ALIGNERS),
        expand(
            f"alignments/{{key}}.{{aligner}}.{OUTPUT_EXT}.{INDEX_EXT}",
            key=SAMPLES,
            aligner=ALIGNERS,
        ),
        "summary/batch_qc.tsv",


rule chelae_trim:
    input:
        reads=lambda wc: SAMPLES[wc.key]["inputs"],
    output:
        r1=temp("trimmed/{key}.R1.fastq.gz"),
        r2=temp("trimmed/{key}.R2.fastq.gz"),
        metrics=temp("qc/raw/{key}.chelae.tsv"),
    params:
        is_ucram=lambda wc: SAMPLES[wc.key]["source_type"] == "ucram",
        min_length=MIN_LENGTH,
        polyx="--trim-polyx" if TRIM_POLYX else "",
    threads: 4
    resources:
        mem_mb_per_cpu=2500,
        runtime="4h",
    shell:
        """
        set -euo pipefail
        if [ "{params.is_ucram}" = "True" ]; then
            samtools fastq -@ {threads} -N -0 /dev/null -s /dev/null {input.reads:q} \
                | chelae trim \
                    --inputs - \
                    --outputs {output.r1:q} {output.r2:q} \
                    --metrics {output.metrics:q} \
                    --threads {threads} \
                    --filter-length {params.min_length} \
                    {params.polyx}
        else
            chelae trim \
                --inputs {input.reads:q} \
                --outputs {output.r1:q} {output.r2:q} \
                --metrics {output.metrics:q} \
                --threads {threads} \
                --filter-length {params.min_length} \
                {params.polyx}
        fi
        """


rule minibwa_index:
    input:
        fasta=REFERENCE,
    output:
        l2b=MINIBWA_L2B,
        mbw=MINIBWA_MBW,
    params:
        prefix=lambda wc, output: str(Path(output.l2b).with_suffix("")),
    threads: 4
    resources:
        mem_mb_per_cpu=20000,
        runtime="4h",
    shell:
        """
        mkdir -p "$(dirname {params.prefix:q})"
        minibwa index -t {threads} {input.fasta:q} {params.prefix:q}
        """


rule minibwa_align:
    input:
        l2b=rules.minibwa_index.output.l2b,
        mbw=rules.minibwa_index.output.mbw,
        r1=rules.chelae_trim.output.r1,
        r2=rules.chelae_trim.output.r2,
    output:
        sam=pipe("alignments/{key}.minibwa.sam"),
    params:
        index=lambda wc, input: str(Path(input.l2b).with_suffix("")),
    threads: 12
    resources:
        mem_mb_per_cpu=4000,
        runtime="4h",
    shell:
        """
        minibwa map -t {threads} -x sr {params.index:q} {input.r1:q} {input.r2:q} > {output.sam:q}
        """


rule bwamem2_index:
    input:
        reference=REFERENCE,
    output:
        multiext(BWAMEM2_PREFIX, ".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac"),
    params:
        prefix=BWAMEM2_PREFIX,
    threads: 1
    resources:
        mem_mb_per_cpu=85000,
        runtime="4h",
    shell:
        """
        mkdir -p "$(dirname {params.prefix:q})"
        bwa-mem2 index -p {params.prefix:q} {input.reference:q}
        """


rule bwamem2_align:
    input:
        index=rules.bwamem2_index.output,
        r1=rules.chelae_trim.output.r1,
        r2=rules.chelae_trim.output.r2,
    output:
        sam=pipe("alignments/{key}.bwa.sam"),
    params:
        index=BWAMEM2_PREFIX,
    threads: 24
    resources:
        mem_mb_per_cpu=4000,
        runtime="23h",
    shell:
        """
        bwa-mem2 mem -Y -t {threads} {params.index:q} {input.r1:q} {input.r2:q} > {output.sam:q}
        """


rule strobealign_align:
    input:
        reference=REFERENCE,
        r1=rules.chelae_trim.output.r1,
        r2=rules.chelae_trim.output.r2,
    output:
        sam=pipe("alignments/{key}.strobe.sam"),
    threads: 12
    resources:
        mem_mb_per_cpu=3000,
        runtime="4h",
    shell:
        """
        strobealign -t {threads} {input.reference:q} {input.r1:q} {input.r2:q} > {output.sam:q}
        """


rule STAR_index:
    input:
        reference=REFERENCE,
        GTF=config.get("GTF", []),
    output:
        index=directory(f"STAR/{REF_STEM}"),
    threads: 4
    resources:
        mem_mb_per_cpu=15000,
        runtime="4h",
    shell:
        """
        set -euo pipefail
        tmp=$(mktemp -d "${{TMPDIR:-/tmp}}/star_idx.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        STAR \
            --runMode genomeGenerate \
            --genomeFastaFiles {input.reference:q} \
            --sjdbGTFfile {input.GTF:q} \
            --outTmpDir "$tmp/STAR" \
            --genomeDir {output.index:q} \
            --runThreadN {threads} \
            --sjdbOverhang 100
        """


rule STAR_align:
    input:
        r1=rules.chelae_trim.output.r1,
        r2=rules.chelae_trim.output.r2,
        index=rules.STAR_index.output.index,
        vcf=config["VCF"] if config.get("WASP", False) else [],
    output:
        sam=pipe("alignments/{key}.STAR.sam"),
    params:
        WASP=(
            lambda wc, input: (
                f"--waspOutputMode SAMtag --varVCFfile "
                f"<(bcftools view --samples {shlex.quote(str(SAMPLES[wc.key]['sample']))} "
                f"--types snps --genotype het --threads 4 {shlex.quote(str(input.vcf))})"
            )
            if config.get("WASP", False)
            else ""
        ),
    threads: 10
    resources:
        mem_mb_per_cpu=4000,
        runtime="4h",
    shell:
        """
        set -euo pipefail
        tmp=$(mktemp -d "${{TMPDIR:-/tmp}}/star.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        STAR \
            --runMode alignReads \
            --twopassMode Basic \
            --genomeDir {input.index:q} \
            --readFilesIn {input.r1:q} {input.r2:q} \
            --readFilesCommand zcat \
            {params.WASP} \
            --outTmpDir "$tmp/STAR" \
            --runThreadN {threads} \
            --outSAMmapqUnique 60 \
            --outMultimapperOrder Random \
            --outFileNamePrefix "$tmp/" \
            --outSAMtype SAM \
            --outStd SAM > {output.sam:q}
        """


rule paftools_gff2bed:
    input:
        GTF=config.get("GTF", []),
    output:
        bed=f"index/{REF_STEM}.mm2.bed",
    shell:
        """
        mkdir -p "$(dirname {output.bed:q})"
        paftools.js gff2bed {input.GTF:q} > {output.bed:q}
        """


rule minimap2_align_RNA:
    input:
        r1=rules.chelae_trim.output.r1,
        r2=rules.chelae_trim.output.r2,
        reference=REFERENCE,
        bed=rules.paftools_gff2bed.output.bed,
    output:
        sam=pipe("alignments/{key}.mm2.sam"),
    threads: 12
    resources:
        mem_mb_per_cpu=3000,
        runtime="4h",
    shell:
        """
        set -euo pipefail
        tmp=$(mktemp -d "${{TMPDIR:-/tmp}}/mm2.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        minimap2 -t {threads} -x splice:sr -j {input.bed:q} --write-junc {input.reference:q} {input.r1:q} {input.r2:q} > "$tmp/junc.bed"
        minimap2 -t {threads} -ax splice:sr -j {input.bed:q} --pass1="$tmp/junc.bed" {input.reference:q} {input.r1:q} {input.r2:q} > {output.sam:q}
        """


rule samtools_markdup:
    input:
        sam="alignments/{key}.{aligner}.sam",
        reference=REFERENCE if OUTPUT_EXT == "cram" else [],
    output:
        aln=f"alignments/{{key}}.{{aligner}}.{OUTPUT_EXT}",
        idx=f"alignments/{{key}}.{{aligner}}.{OUTPUT_EXT}.{INDEX_EXT}",
        dedup_stats=temp("qc/raw/{key}.{aligner}.dedup.json"),
    params:
        cram_opts=(
            lambda wc, input: (
                f"--output-fmt cram --output-fmt-option version=3.1 --reference {shlex.quote(str(input.reference))}"
                if OUTPUT_EXT == "cram"
                else "--output-fmt bam"
            )
        ),
        opt_dup=f"-d {int(OPTICAL_DUP_DIST)}" if OPTICAL_DUP_DIST is not None else "",
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime="4h",
    shell:
        """
        set -euo pipefail
        tmp=$(mktemp -d "${{TMPDIR:-/tmp}}/markdup.XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        samtools collate -@ {threads} -O -u {input.sam:q} "$tmp/col" \
            | samtools fixmate -@ {threads} -m -u - - \
            | samtools sort -@ {threads} -T "$tmp/sort" -u - \
            | samtools markdup -@ {threads} -T "$tmp/md" -S {params.opt_dup} \
                --json -f {output.dedup_stats:q} --write-index {params.cram_opts} - {output.aln:q}
        """


rule samtools_bedcov:
    input:
        aln=rules.samtools_markdup.output.aln,
        idx=rules.samtools_markdup.output.idx,
        fai=f"{REFERENCE}.fai",
        reference=REFERENCE if OUTPUT_EXT == "cram" else [],
    output:
        bedcov=temp(f"qc/raw/{{key}}.{{aligner}}.d{BEDCOV_DEPTH}.bedcov"),
    params:
        depth=BEDCOV_DEPTH,
        ref_flag=lambda wc, input: f"--reference {shlex.quote(str(input.reference))}" if OUTPUT_EXT == "cram" else "",
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime="4h",
    shell:
        """
        set -euo pipefail
        samtools bedcov {params.ref_flag} -c -d {params.depth} \
            <(awk -v OFS='\\t' '{{print $1, 0, $2}}' {input.fai:q}) \
            {input.aln:q} > {output.bedcov:q}
        """


rule samtools_stats:
    input:
        aln=rules.samtools_markdup.output.aln,
        idx=rules.samtools_markdup.output.idx,
        reference=REFERENCE if OUTPUT_EXT == "cram" else [],
    output:
        stats=temp("qc/raw/{key}.{aligner}.stats.sn"),
    params:
        ref_flag=lambda wc, input: f"--reference {shlex.quote(str(input.reference))}" if OUTPUT_EXT == "cram" else "",
    threads: 4
    resources:
        mem_mb_per_cpu=1000,
        runtime="2h",
    shell:
        """
        set -euo pipefail
        samtools stats -@ {threads} {params.ref_flag} {input.aln:q} | grep '^SN' > {output.stats:q}
        """


rule summarize_sample_qc:
    input:
        aln=rules.samtools_markdup.output.aln,
        chelae_metrics=rules.chelae_trim.output.metrics,
        dedup_stats=rules.samtools_markdup.output.dedup_stats,
        samtools_stats=rules.samtools_stats.output.stats,
        bedcov=rules.samtools_bedcov.output.bedcov,
    output:
        "qc/samples/{key}.{aligner}.qc.tsv",
    params:
        rel_path=lambda wc: SAMPLES[wc.key]["rel_path"],
        sample=lambda wc: SAMPLES[wc.key]["sample"],
        assay=lambda wc: SAMPLES[wc.key]["assay"],
        source_path=lambda wc: SAMPLES[wc.key]["source_path"],
        reference=REFERENCE_NAME,
        aligner=lambda wc: wc.aligner,
        aligner_version=ALIGNER_VERSION,
        bedcov_depth_threshold=BEDCOV_DEPTH,
        autosome_regex=AUTOSOME_REGEX,
        autosomes=AUTOSOMES,
        x_chrom=X_CHROM,
        y_chrom=Y_CHROM,
    script:
        "../scripts/summarize_sample_qc.py"


rule summarize_batch_qc:
    input:
        rows=expand("qc/samples/{key}.{aligner}.qc.tsv", key=SAMPLES, aligner=ALIGNERS),
    output:
        "summary/batch_qc.tsv",
    run:
        dfs = [pl.read_csv(f, separator="\t", infer_schema_length=0) for f in input.rows]
        pl.concat(dfs).write_csv(output[0], separator="\t")
