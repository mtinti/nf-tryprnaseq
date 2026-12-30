process COUNTS_MERGE_TPM {
    tag "$prefix"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    val prefix
    path count_files

    output:
    path "${prefix}_counts_matrix.tsv", emit: counts
    path "${prefix}_tpm_matrix.tsv"   , emit: tpm
    path "${prefix}_rpkm_matrix.tsv"  , emit: rpkm
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    python3 - << 'EOF'
import csv
import glob
from pathlib import Path

prefix = "${prefix}"
files = sorted(Path(p) for p in glob.glob("*"))
files = [f for f in files if f.is_file() and f.name != "versions.yml" and not f.name.startswith(".")]

if not files:
    raise SystemExit("No featureCounts files provided to COUNTS_MERGE_TPM")

meta_cols = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
gene_order = []
gene_meta = {}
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

    with fpath.open("r", encoding="utf-8") as fh:
        lines = [line for line in fh if not line.startswith("#")]

    reader = csv.DictReader(lines, delimiter="\\t")
    if reader.fieldnames is None or len(reader.fieldnames) < 7:
        raise SystemExit(f"Unexpected featureCounts format in {fpath}")
    count_col = reader.fieldnames[-1]

    counts_for_sample = {}
    for row in reader:
        gid = row["Geneid"]
        if gid not in gene_meta:
            gene_order.append(gid)
            gene_meta[gid] = {c: row[c] for c in meta_cols}
        counts_for_sample[gid] = float(row[count_col])

    sample_counts[sample_name] = counts_for_sample

samples = sorted(sample_counts.keys())

sample_tpm = {}
sample_rpkm = {}
for s in samples:
    raw = sample_counts[s]
    rpk = {}
    total_counts = 0.0
    total_rpk = 0.0
    for gid in gene_order:
        c = raw.get(gid, 0.0)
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
        gid: (1e9 * raw.get(gid, 0.0) / (total_counts * float(gene_meta[gid]["Length"])))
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
                val = data[s].get(gid, 0.0)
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
