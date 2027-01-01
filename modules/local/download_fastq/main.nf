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
    tuple val(meta), path("${prefix}*.fastq.gz")      , emit: reads
    tuple val(meta), path("${prefix}.md5.verified")   , optional: true, emit: md5_verified
    tuple val("${task.process}"), val('curl'), eval("curl --version | sed '1!d;s/curl //;s/ .*//'"), topic: versions, emit: versions_curl

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def url_list = (urls instanceof List) ? urls : [ urls ]
    def md5_1    = (meta.md5_1 ?: '').toString().trim().toLowerCase()
    def md5_2    = (meta.md5_2 ?: '').toString().trim().toLowerCase()
    def has_md5  = (md5_1 || md5_2) ? true : false
    def receipt  = has_md5 ? "${prefix}.md5.verified" : ''
    def dl_fn = '''
    download_one() {
        local url="$1"
        local dest="$2"
        local expected_md5="${3:-}"
        local receipt_file="${4:-}"
        local part="${dest}.part"
        local max_tries=8
        local max_md5_tries=2
        local md5_tries=0
        local round=0
        local waits=(30 60 120 240 480)
        local rc=0
        while true; do
            local try=1
            while [ "$try" -le "$max_tries" ]; do
                local before=0
                if [ -f "$part" ]; then
                    before=$(wc -c < "$part" | tr -d ' ')
                fi
                set +e
                local code
                code=$(curl --fail --location --silent --show-error \\
                    --connect-timeout 30 \\
                    --speed-time 180 --speed-limit 20000 \\
                    -C - \\
                    -o "$part" \\
                    -w '%{http_code}' \\
                    "$url" 2>| "${part}.err")
                rc=$?
                set -e
                local after=0
                if [ -f "$part" ]; then
                    after=$(wc -c < "$part" | tr -d ' ')
                fi
                if [ "$rc" -eq 0 ] && [ -s "$part" ] && [[ "$code" =~ ^(200|206|226|250)$ ]]; then
                    if [ -n "$expected_md5" ]; then
                        local got_md5
                        got_md5=$(md5sum "$part" | awk '{print tolower($1)}')
                        if [ "$got_md5" != "$expected_md5" ]; then
                            md5_tries=$(( md5_tries + 1 ))
                            rm -f "$part" "${part}.err"
                            if [ "$md5_tries" -ge "$max_md5_tries" ]; then
                                echo "ERROR: Persistent MD5 mismatch for ${dest}: expected ${expected_md5}, got ${got_md5} (after ${md5_tries} complete downloads)" >&2
                                return 42
                            fi
                            echo "WARNING: inline MD5 mismatch for ${dest} (expected ${expected_md5}, got ${got_md5}); discarding corrupt file and re-downloading once from byte 0 (attempt ${md5_tries}/${max_md5_tries})" >&2
                            sleep 2
                            round=0
                            try=1
                            continue
                        fi
                    fi
                    rm -f "${part}.err"
                    mv "$part" "$dest"
                    if [ -n "$receipt_file" ]; then
                        if [ -n "$expected_md5" ]; then
                            printf '%s\\t%s\\tOK\\n' "$dest" "$expected_md5" >> "$receipt_file"
                        else
                            printf '%s\\tNONE\\tSKIPPED\\n' "$dest" >> "$receipt_file"
                        fi
                    fi
                    return 0
                fi
                local err_snippet=""
                if [ -f "${part}.err" ]; then
                    err_snippet=$(head -c 200 "${part}.err" | tr '\\n' ' ')
                fi
                echo "WARNING: download round=$((round+1)) try=${try}/${max_tries} rc=${rc} http=${code} bytes=${before}->${after} (${err_snippet}) for ${url}" >&2
                # Fail fast (non-retryable exit 44) on HTTP 404 (missing URL)
                if [ "$code" = "404" ]; then
                    rm -f "$part" "${part}.err"
                    echo "ERROR: HTTP 404 for ${url}" >&2
                    return 44
                fi
                # If server rejects HTTP Range (33) or returns 416 (range unsatisfiable / stale partial),
                # restart cleanly from byte 0 rather than promoting an unverified partial file.
                if [ "$rc" -eq 33 ] || [ "$code" = "416" ]; then
                    rm -f "$part"
                fi
                # Reset backoff rounds whenever substantial progress (>1 MB) was made
                if [ $(( after - before )) -gt 1048576 ]; then
                    round=0
                fi
                sleep 5
                try=$(( try + 1 ))
            done
            if [ "$round" -ge "${#waits[@]}" ]; then
                rm -f "${part}.err"
                echo "ERROR: failed to download ${url} after $((round+1)) rounds (last curl rc=${rc} http=${code})" >&2
                return 1
            fi
            echo "WARNING: waiting ${waits[$round]}s before next download round for ${url}" >&2
            sleep "${waits[$round]}"
            round=$(( round + 1 ))
        done
    }
    '''
    def init_receipt = has_md5 ? ": > \"${receipt}\"" : ""
    if (meta.single_end) {
        def u1 = url_list[0].toString()
        """
        set -euo pipefail
        ${dl_fn}
        ${init_receipt}
        download_one "${u1}" "${prefix}.fastq.gz" "${md5_1}" "${receipt}"
        """
    } else {
        def u1 = url_list[0].toString()
        def u2 = url_list[1].toString()
        """
        set -euo pipefail
        ${dl_fn}
        ${init_receipt}
        download_one "${u1}" "${prefix}_R1.fastq.gz" "${md5_1}" "${receipt}"
        download_one "${u2}" "${prefix}_R2.fastq.gz" "${md5_2}" "${receipt}"
        """
    }

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def has_md5 = ((meta.md5_1 ?: '').toString().trim() || (meta.md5_2 ?: '').toString().trim()) ? true : false
    def stub_receipt = has_md5 ? "touch \"${prefix}.md5.verified\"" : ""
    if (meta.single_end) {
        """
        touch "${prefix}.fastq.gz"
        ${stub_receipt}
        """
    } else {
        """
        touch "${prefix}_R1.fastq.gz" "${prefix}_R2.fastq.gz"
        ${stub_receipt}
        """
    }
}
