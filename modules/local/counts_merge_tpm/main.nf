process COUNTS_MERGE_TPM {
    tag "$prefix"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    val  prefix
    path count_files, stageAs: 'counts/*'
    path summary_files, stageAs: 'summaries/*'
    val  fail_on_zero_counts
    val  min_assigned_fraction

    output:
    path "${prefix}_counts_matrix.tsv"       , emit: counts
    path "${prefix}_tpm_matrix.tsv"          , emit: tpm
    path "${prefix}_rpkm_matrix.tsv"         , emit: rpkm
    path "${prefix}_assignment_qc_mqc.tsv"   , emit: qc
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def strict_zero = fail_on_zero_counts ? 'True' : 'False'
    """
    python3 - << 'EOF'
import csv
import sys
from pathlib import Path

prefix = "${prefix}"
fail_on_zero = ${strict_zero}
min_assigned_frac = float(${min_assigned_fraction})

count_dir = Path("counts")
summary_dir = Path("summaries")
files = sorted(f for f in count_dir.iterdir() if f.is_file() and not f.name.startswith("."))

if not files:
    raise SystemExit("ERROR: No featureCounts files provided to COUNTS_MERGE_TPM")

def derive_sample_name(filename: str) -> str:
    sample_name = filename
    for suffix in (
        ".featureCounts.tsv.summary",
        ".featureCounts.txt.summary",
        ".featureCounts.tsv",
        ".featureCounts.txt",
        "_counts.txt",
        "_counts.tsv",
        ".summary",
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
    return sample_name

# Parse featureCounts .summary files for assigned vs total reads per sample
summary_stats = {}
if summary_dir.exists():
    for spath in sorted(f for f in summary_dir.iterdir() if f.is_file() and not f.name.startswith(".")):
        sname = derive_sample_name(spath.name)
        assigned = 0.0
        total = 0.0
        with spath.open("r", encoding="utf-8") as fh:
            sreader = csv.reader(fh, delimiter="\\t")
            header = next(sreader, None)
            if not header or len(header) != 2:
                raise SystemExit(
                    f"ERROR: Expected exactly 2 columns (Status + 1 sample) in summary '{spath.name}', got {len(header) if header else 0}"
                )
            for row in sreader:
                if len(row) != 2:
                    continue
                val = float(row[1])
                total += val
                if row[0] == "Assigned":
                    assigned = val
        summary_stats[sname] = (assigned, total)

meta_cols = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
ref_gene_order = None
ref_gene_meta = None
ref_file = None
sample_counts = {}

for fpath in files:
    sample_name = derive_sample_name(fpath.name)

    if sample_name in sample_counts:
        raise SystemExit(
            f"ERROR: Duplicate derived sample name '{sample_name}' from file '{fpath.name}'"
        )

    with fpath.open("r", encoding="utf-8") as fh:
        lines = [line for line in fh if not line.startswith("#")]

    reader = csv.DictReader(lines, delimiter="\\t")
    if reader.fieldnames is None or len(reader.fieldnames) != 7:
        raise SystemExit(
            f"ERROR: Expected exactly 7 columns (6 metadata + 1 count column) in '{fpath.name}', "
            f"found {len(reader.fieldnames) if reader.fieldnames else 0}: {reader.fieldnames}"
        )
    if list(reader.fieldnames[:6]) != meta_cols:
        raise SystemExit(
            f"ERROR: Unexpected featureCounts metadata header in '{fpath.name}': {reader.fieldnames[:6]}"
        )
    count_col = reader.fieldnames[6]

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

# Always write cohort matrices first so one empty library never drops good samples
write_matrix(f"{prefix}_counts_matrix.tsv", sample_counts, is_int_like=True)
write_matrix(f"{prefix}_tpm_matrix.tsv", sample_tpm, is_int_like=False)
write_matrix(f"{prefix}_rpkm_matrix.tsv", sample_rpkm, is_int_like=False)

# Build per-sample assignment QC table for MultiQC & warning logs
zero_samples = []
low_samples = []
qc_path = f"{prefix}_assignment_qc_mqc.tsv"
with open(qc_path, "w", encoding="utf-8", newline="") as fh:
    fh.write(f"# id: 'tryprnaseq_assignment_qc_{prefix}'\\n")
    fh.write(f"# section_name: 'Feature Assignment QC ({prefix})'\\n")
    fh.write(
        f"# description: 'Per-sample featureCounts assignment totals and low-assignment flags "
        f"(min_assigned_fraction = {min_assigned_frac:.2f}).'\\n"
    )
    fh.write("# plot_type: 'table'\\n")
    writer = csv.writer(fh, delimiter="\\t", lineterminator="\\n")
    writer.writerow(["Sample", "Assigned_Counts", "Summary_Assigned", "Summary_Total", "Assigned_Pct", "QC_Status"])
    for s in samples:
        count_sum = sum(sample_counts[s].values())
        s_assigned, s_total = summary_stats.get(s, (count_sum, count_sum))
        frac = (s_assigned / s_total) if s_total > 0 else 0.0
        pct = 100.0 * frac
        if count_sum <= 0 or s_assigned <= 0:
            status = "ZERO_COUNTS"
            zero_samples.append(s)
            print(
                f"WARNING: [{prefix}] Sample '{s}' has 0 assigned reads "
                f"(summary total={int(s_total)}). Check strandedness, reference genome, MAPQ, or swapped mates.",
                file=sys.stderr,
            )
        elif frac < min_assigned_frac:
            status = "LOW_ASSIGNMENT"
            low_samples.append((s, pct))
            print(
                f"WARNING: [{prefix}] Sample '{s}' has low feature assignment: "
                f"{int(s_assigned)}/{int(s_total)} ({pct:.2f}% < {100.0 * min_assigned_frac:.2f}% threshold).",
                file=sys.stderr,
            )
        else:
            status = "PASS"
        writer.writerow([
            s,
            int(count_sum) if float(count_sum).is_integer() else f"{count_sum:.2f}",
            int(s_assigned) if float(s_assigned).is_integer() else f"{s_assigned:.2f}",
            int(s_total) if float(s_total).is_integer() else f"{s_total:.2f}",
            f"{pct:.2f}",
            status,
        ])

if fail_on_zero and zero_samples:
    raise SystemExit(
        f"ERROR: [{prefix}] --fail_on_zero_counts is enabled and {len(zero_samples)} sample(s) "
        f"had 0 assigned reads: {', '.join(zero_samples)}"
    )
EOF
    """

    stub:
    """
    touch "${prefix}_counts_matrix.tsv"
    touch "${prefix}_tpm_matrix.tsv"
    touch "${prefix}_rpkm_matrix.tsv"
    touch "${prefix}_assignment_qc_mqc.tsv"
    """
}
