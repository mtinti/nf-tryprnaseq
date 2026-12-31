#!/usr/bin/env bash
# Pre-pull every pinned Singularity .img container referenced in modules/ into a
# shared read-only cache directory (`NXF_SINGULARITY_CACHEDIR`) using Nextflow's
# exact cache filename convention. Run once on a login node before submitting jobs.
#
# Usage:
#   bash scripts/pull_containers.sh /path/to/sif_cache
set -euo pipefail

CACHE_DIR="${1:-${NXF_SINGULARITY_CACHEDIR:-}}"
if [[ -z "$CACHE_DIR" ]]; then
    echo "Usage: $0 <singularity_cache_dir> (or set NXF_SINGULARITY_CACHEDIR)" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
mkdir -p "$CACHE_DIR"

python3 - "$REPO_DIR/modules" "$CACHE_DIR" <<'PY'
import os, re, subprocess, sys
from pathlib import Path

modules_dir = Path(sys.argv[1])
cache_dir = Path(sys.argv[2])

urls: set[str] = set()
pattern = re.compile(r"https://(?:community-cr-prod\.seqera\.io|depot\.galaxyproject\.org)/[^'\"\s]+")
for nf in modules_dir.rglob("main.nf"):
    urls.update(pattern.findall(nf.read_text(encoding="utf-8")))

ordered = sorted(urls)
print(f"Found {len(ordered)} unique pinned Singularity container URL(s).")

for idx, url in enumerate(ordered, start=1):
    fname = re.sub(r"^https?://", "", url).replace("/", "-").replace(":", "-") + ".img"
    dest = cache_dir / fname
    if dest.is_file() and dest.stat().st_size > 0:
        print(f"[{idx}/{len(ordered)}] CACHED  {fname} ({dest.stat().st_size / 1e6:.1f} MB)")
        continue

    part = cache_dir / f".{fname}.{os.getpid()}.part"
    print(f"[{idx}/{len(ordered)}] PULLING {fname} <- {url}", flush=True)
    try:
        subprocess.run(
            [
                "curl",
                "--fail",
                "--location",
                "--silent",
                "--show-error",
                "--connect-timeout",
                "30",
                "--retry",
                "5",
                "--retry-delay",
                "5",
                "-o",
                str(part),
                url,
            ],
            check=True,
        )
        if not part.is_file() or part.stat().st_size == 0:
            raise RuntimeError(f"Empty download for {url}")
        os.chmod(part, 0o755)
        part.rename(dest)
        print(f"[{idx}/{len(ordered)}] READY   {fname} ({dest.stat().st_size / 1e6:.1f} MB)")
    finally:
        if part.exists():
            part.unlink()

total_gb = sum(p.stat().st_size for p in cache_dir.glob("*.img")) / 1e9
print(f"OK: {len(ordered)} Singularity images ready in {cache_dir} ({total_gb:.2f} GB total).")
PY
