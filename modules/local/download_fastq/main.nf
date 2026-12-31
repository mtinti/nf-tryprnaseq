process DOWNLOAD_FASTQ {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::curl=8.11.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a9a7d146a9a0215c5386603fe7f0b3c347254854a447ed8dd4919a4b2eae2a88/data' :
        'community.wave.seqera.io/library/sra-tools_curl:c1e36977de327cd2' }"

    input:
    tuple val(meta), val(urls)

    output:
    tuple val(meta), path("${prefix}*.fastq.gz"), emit: reads
    tuple val("${task.process}"), val('curl'), eval("curl --version | sed '1!d;s/curl //;s/ .*//'"), topic: versions, emit: versions_curl

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def url_list = (urls instanceof List) ? urls : [ urls ]
    def dl_fn = '''
    download_one() {
        local url="$1"
        local dest="$2"
        local part="${dest}.part"
        local max_attempts=6
        local attempt=1
        local rc=0
        while [ "$attempt" -le "$max_attempts" ]; do
            local resume_flag="-C -"
            if [ "$attempt" -ge 5 ]; then
                rm -f "$part"
                resume_flag=""
            fi
            set +e
            curl --fail --location --silent --show-error \\
                --connect-timeout 30 \\
                --speed-time 60 --speed-limit 1024 \\
                $resume_flag \\
                -o "$part" \\
                "$url"
            rc=$?
            set -e
            if [ "$rc" -eq 0 ] && [ -s "$part" ]; then
                mv "$part" "$dest"
                return 0
            fi
            # If server rejects Range resume (33), drop partial file before retrying
            if [ "$rc" -eq 33 ]; then
                rm -f "$part"
            fi
            echo "WARNING: download attempt ${attempt}/${max_attempts} failed (curl rc=${rc}) for ${url}" >&2
            if [ "$attempt" -lt "$max_attempts" ]; then
                sleep $(( attempt * 10 ))
            fi
            attempt=$(( attempt + 1 ))
        done
        echo "ERROR: failed to download ${url} after ${max_attempts} attempts (last curl rc=${rc})" >&2
        return 1
    }
    '''
    if (meta.single_end) {
        def u1 = url_list[0].toString()
        """
        set -euo pipefail
        ${dl_fn}
        download_one "${u1}" "${prefix}.fastq.gz"
        """
    } else {
        def u1 = url_list[0].toString()
        def u2 = url_list[1].toString()
        """
        set -euo pipefail
        ${dl_fn}
        download_one "${u1}" "${prefix}_R1.fastq.gz"
        download_one "${u2}" "${prefix}_R2.fastq.gz"
        """
    }

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end) {
        """
        touch "${prefix}.fastq.gz"
        """
    } else {
        """
        touch "${prefix}_R1.fastq.gz" "${prefix}_R2.fastq.gz"
        """
    }
}
