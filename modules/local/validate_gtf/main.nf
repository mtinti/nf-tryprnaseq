process VALIDATE_GTF {
    tag "${gtf.name}"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    path gtf
    val  feature_type
    val  attribute_type

    output:
    path "gtf_validation.txt", emit: report
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    python3 - << 'EOF'
import re
from pathlib import Path

gtf_path = Path("${gtf}")
feature_type = "${feature_type}"
attribute_type = "${attribute_type}"

if not feature_type or not attribute_type:
    raise SystemExit("ERROR: Both --feature_type and --attribute_type must be non-empty.")

attr_re = re.compile(rf'(?:^|;\\s*){re.escape(attribute_type)}\\s+"([^"]+)"')
n_feature_rows = 0
n_attr_rows = 0
gene_ids = set()

with gtf_path.open("r", encoding="utf-8") as fh:
    for line in fh:
        if not line or line.startswith("#"):
            continue
        parts = line.rstrip("\\n").split("\\t")
        if len(parts) < 9:
            continue
        if parts[2] != feature_type:
            continue
        n_feature_rows += 1
        m = attr_re.search(parts[8])
        if m:
            n_attr_rows += 1
            gene_ids.add(m.group(1))

if n_feature_rows == 0:
    raise SystemExit(
        f"ERROR: Feature type '{feature_type}' not found in annotation '{gtf_path.name}'."
    )
if n_attr_rows == 0:
    raise SystemExit(
        f"ERROR: Attribute '{attribute_type}' not found on any '{feature_type}' row in '{gtf_path.name}'."
    )

Path("gtf_validation.txt").write_text(
    f"gtf\\t{gtf_path.name}\\n"
    f"feature_type\\t{feature_type}\\n"
    f"attribute_type\\t{attribute_type}\\n"
    f"matching_rows\\t{n_feature_rows}\\n"
    f"rows_with_attribute\\t{n_attr_rows}\\n"
    f"unique_features\\t{len(gene_ids)}\\n",
    encoding="utf-8",
)
EOF
    """

    stub:
    """
    printf 'gtf\\t%s\\nunique_features\\t1\\n' "${gtf}" > gtf_validation.txt
    """
}
