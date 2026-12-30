process COUNTS_MERGE_TPM {
    tag "$prefix"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    val  prefix
    path count_files
    val  fail_on_zero_counts

    output:
    path "${prefix}_counts_matrix.tsv", emit: counts
    path "${prefix}_tpm_matrix.tsv"   , emit: tpm
    path "${prefix}_rpkm_matrix.tsv"  , emit: rpkm
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def strict_zero = fail_on_zero_counts ? 'True' : 'False'
    """
    python3 - << 'EOF'
import csv
import glob
import sys
from pathlib import Path

prefix = "${prefix}"
fail_on_zero = ${strict_zero}
files = sorted(Path(p) for p in glob.glob("*"))
files = [f for f in files if f.is_file() and f.name != "versions.yml" and not f.name.startswith(".")]

if not files:
    raise SystemExit("ERROR: No featureCounts files provided to COUNTS_MERGE_TPM")

meta_cols = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
ref_gene_order = None
ref_gene_meta = None
ref_file = None
sample_counts = {}

for fpath in files:
    sample_name = fpath.name
    for suffix in (
        ".featureCounts.tsv",
        ".featureCounts.txt",
        "_counts.txt",
        "_counts.tsv",
        ".txt",
        ".tsv",
    ):
        if sample_name.endswith(suffix):
            sample_name = sample_name[: -len(suffix)]
            break
    for tag_suffix in (f"_{prefix}", f".{prefix}"):
        if sample_name.endswith(tag_suffix):
            sample_name = sample_name[: -len(tag_suffix)]
            break

    if sample_name in sample_counts:
        raise SystemExit(
            f"ERROR: Duplicate derived sample name '{sample_name}' from file '{fpath.name}'"
        )

    with fpath.open("r", encoding="utf-8") as fh:
        lines = [line for line in fh if not line.startswith("#")]

    reader = csv.DictReader(lines, delimiter="\\t")
    if reader.fieldnames is None or len(reader.fieldnames) < 7:
        raise SystemExit(f"ERROR: Unexpected featureCounts format in '{fpath.name}'")
    for col in meta_cols:
        if col not in reader.fieldnames:
            raise SystemExit(f"ERROR: Missing required column '{col}' in '{fpath.name}'")
    count_col = reader.fieldnames[-1]

    cur_order = []
    cur_meta = {}
    counts_for_sample = {}
    for row in reader:
        gid = row["Geneid"]
        if gid in counts_for_sample:
            raise SystemExit(
                f"ERROR: Duplicate Geneid '{gid}' found in '{fpath.name}'"
            )
        cur_order.append(gid)
        cur_meta[gid] = {c: row[c] for c in meta_cols}
        counts_for_sample[gid] = float(row[count_col])

    if not cur_order:
        raise SystemExit(f"ERROR: Zero feature rows in '{fpath.name}'")

    if ref_gene_order is None:
        ref_gene_order = cur_order
        ref_gene_meta = cur_meta
        ref_file = fpath.name
    else:
        ref_set = set(ref_gene_order)
        cur_set = set(cur_order)
        if ref_set != cur_set:
            missing = sorted(ref_set - cur_set)[:5]
            extra = sorted(cur_set - ref_set)[:5]
            raise SystemExit(
                f"ERROR: Gene set mismatch between '{ref_file}' and '{fpath.name}' "
                f"(missing={missing}, extra={extra})"
            )
        for gid in ref_gene_order:
            if cur_meta[gid] != ref_gene_meta[gid]:
                raise SystemExit(
                    f"ERROR: Feature metadata mismatch for Geneid '{gid}' between "
                    f"'{ref_file}' ({ref_gene_meta[gid]}) and '{fpath.name}' ({cur_meta[gid]})"
                )

    total_assigned = sum(counts_for_sample.values())
    if total_assigned <= 0:
        msg = (
            f"Sample '{sample_name}' ({fpath.name}) has 0 assigned reads across all features "
            f"(check strandedness, reference genome, or swapped mates)."
        )
        if fail_on_zero:
            raise SystemExit(f"ERROR: {msg}")
        else:
            print(f"WARNING: {msg}", file=sys.stderr)

    sample_counts[sample_name] = counts_for_sample

samples = sorted(sample_counts.keys())
gene_order = ref_gene_order
gene_meta = ref_gene_meta

sample_tpm = {}
sample_rpkm = {}
for s in samples:
    raw = sample_counts[s]
    rpk = {}
    total_counts = 0.0
    total_rpk = 0.0
    for gid in gene_order:
        c = raw[gid]
        length_bp = float(gene_meta[gid]["Length"])
        total_counts += c
        val_rpk = (c / (length_bp / 1000.0)) if length_bp > 0 else 0.0
        rpk[gid] = val_rpk
        total_rpk += val_rpk

    sample_tpm[s] = {
        gid: (1e6 * rpk[gid] / total_rpk) if total_rpk > 0 else 0.0
        for gid in gene_order
    }
    sample_rpkm[s] = {
        gid: (1e9 * raw[gid] / (total_counts * float(gene_meta[gid]["Length"])))
        if (total_counts > 0 and float(gene_meta[gid]["Length"]) > 0)
        else 0.0
        for gid in gene_order
    }

def write_matrix(out_path: str, data: dict, is_int_like: bool = False) -> None:
    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\\t", lineterminator="\\n")
        writer.writerow(meta_cols + samples)
        for gid in gene_order:
            row = [gene_meta[gid][c] for c in meta_cols]
            for s in samples:
                val = data[s][gid]
                if is_int_like and float(val).is_integer():
                    row.append(str(int(val)))
                else:
                    row.append(f"{val:.6f}")
            writer.writerow(row)

write_matrix(f"{prefix}_counts_matrix.tsv", sample_counts, is_int_like=True)
write_matrix(f"{prefix}_tpm_matrix.tsv", sample_tpm, is_int_like=False)
write_matrix(f"{prefix}_rpkm_matrix.tsv", sample_rpkm, is_int_like=False)
EOF
    """

    stub:
    """
    touch "${prefix}_counts_matrix.tsv"
    touch "${prefix}_tpm_matrix.tsv"
    touch "${prefix}_rpkm_matrix.tsv"
    """
}
