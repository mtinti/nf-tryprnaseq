process VERIFY_RUN_COMPLETENESS {
    tag "inventory"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    val  expected_samples
    val  expect_bam
    val  expect_cram
    val  expect_coverage
    val  observed_bam_ids
    val  observed_cram_ids
    val  observed_bw_all_ids
    val  observed_bw_uniq_ids
    path all_matrices, stageAs: 'all_mat/*'
    path uniq_matrices, stageAs: 'uniq_mat/*'
    path bam_files, stageAs: 'bam/*'
    path cram_files, stageAs: 'cram/*'
    path bw_all_files, stageAs: 'bw_all/*'
    path bw_uniq_files, stageAs: 'bw_uniq/*'

    output:
    path "run_inventory.tsv", emit: inventory
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def bam_flag  = expect_bam ? 'True' : 'False'
    def cram_flag = expect_cram ? 'True' : 'False'
    def cov_flag  = expect_coverage ? 'True' : 'False'
    def bam_ids_str     = (observed_bam_ids ?: []).join(',')
    def cram_ids_str    = (observed_cram_ids ?: []).join(',')
    def bw_all_ids_str  = (observed_bw_all_ids ?: []).join(',')
    def bw_uniq_ids_str = (observed_bw_uniq_ids ?: []).join(',')
    """
    python3 - << 'EOF'
import csv
import sys
from pathlib import Path

expected = sorted([s.strip() for s in "${expected_samples}".split(",") if s.strip()])
expect_bam = ${bam_flag}
expect_cram = ${cram_flag}
expect_cov = ${cov_flag}

def parse_id_list(raw: str) -> list[str]:
    return sorted([s.strip() for s in raw.split(",") if s.strip()])

def staged_map(dirname: str) -> dict[str, Path]:
    d = Path(dirname)
    if not d.is_dir():
        return {}
    return {p.name: p for p in d.iterdir() if p.is_file()}

errors: list[str] = []
inventory: list[tuple[str, str, str, int]] = []

def require_file(category: str, sample: str, files: dict[str, Path], name: str) -> Path | None:
    p = files.get(name)
    if p is None or not p.is_file() or p.stat().st_size == 0:
        errors.append(f"Missing or empty {category} deliverable: {name}")
        return None
    inventory.append((category, sample, name, p.stat().st_size))
    return p

def check_id_multiplicity(branch: str, raw_ids: str) -> None:
    obs = parse_id_list(raw_ids)
    if obs != expected:
        errors.append(f"Sample ID/multiplicity mismatch in '{branch}': expected={expected}, observed={obs}")

# 1. Cohort matrices + assignment QC tables (always required)
all_mat = staged_map("all_mat")
uniq_mat = staged_map("uniq_mat")
for name in (
    "all_counts_matrix.tsv",
    "all_tpm_matrix.tsv",
    "all_rpkm_matrix.tsv",
    "all_assignment_qc_mqc.tsv",
):
    require_file("counts_all", "COHORT", all_mat, name)

for name in (
    "unique_counts_matrix.tsv",
    "unique_tpm_matrix.tsv",
    "unique_rpkm_matrix.tsv",
    "unique_assignment_qc_mqc.tsv",
):
    require_file("counts_unique", "COHORT", uniq_mat, name)

# 2. Optional BAM+BAI export (--save_bam)
if expect_bam:
    check_id_multiplicity("save_bam", "${bam_ids_str}")
    bams = staged_map("bam")
    for s in expected:
        require_file("bam", s, bams, f"{s}.bam")
        require_file("bam", s, bams, f"{s}.bam.bai")

# 3. Optional verified CRAM archives (--write_cram)
if expect_cram:
    check_id_multiplicity("write_cram", "${cram_ids_str}")
    crams = staged_map("cram")
    for s in expected:
        require_file("cram", s, crams, f"{s}.cram")
        require_file("cram", s, crams, f"{s}.cram.crai")
        require_file("cram", s, crams, f"{s}.cram.md5")
        chk = require_file("cram", s, crams, f"{s}.cram_check.tsv")
        if chk is not None:
            txt = chk.read_text(encoding="utf-8")
            for check_name in ("file_end", "index", "read_count", "read_content", "reference", "alignments"):
                if f"{check_name}\\tpass\\t" not in txt:
                    errors.append(f"CRAM check '{check_name}' did not pass in {s}.cram_check.tsv")

# 4. Coverage bigWigs (required unless --skip_coverage)
if expect_cov:
    check_id_multiplicity("bamcoverage_all", "${bw_all_ids_str}")
    check_id_multiplicity("bamcoverage_unique", "${bw_uniq_ids_str}")
    bw_all = staged_map("bw_all")
    bw_uniq = staged_map("bw_uniq")
    for s in expected:
        require_file("coverage_all", s, bw_all, f"{s}_all.bigWig")
        require_file("coverage_unique", s, bw_uniq, f"{s}_unique.bigWig")

if errors:
    for e in errors:
        print(f"ERROR: {e}", file=sys.stderr)
    raise SystemExit(f"Run completeness verification failed with {len(errors)} error(s).")

with open("run_inventory.tsv", "w", encoding="utf-8", newline="") as fh:
    writer = csv.writer(fh, delimiter="\\t", lineterminator="\\n")
    writer.writerow(["category", "sample", "filename", "bytes"])
    for row in sorted(inventory):
        writer.writerow(row)
EOF
    """

    stub:
    """
    printf 'category\\tsample\\tfilename\\tbytes\\n' > run_inventory.tsv
    """
}
