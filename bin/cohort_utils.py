#!/usr/bin/env python3
"""Shared samplesheet validation, run fingerprinting, and verification helpers for Slurm wrappers & cohort aggregation."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path

SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
RESERVED_EXTS = (
    ".bam",
    ".bai",
    ".cram",
    ".crai",
    ".fastq",
    ".fq",
    ".gz",
    ".idxstats",
    ".flagstat",
    ".stats",
    ".json",
    ".log",
    ".tsv",
    ".txt",
    ".html",
    ".bigwig",
    ".bedgraph",
    ".lane_merged",
    ".picard_md",
    ".samtools_md",
)


def parse_bool(raw: str) -> bool:
    v = str(raw).strip().lower()
    if v in ("1", "true", "yes"):
        return True
    if v in ("0", "false", "no", ""):
        return False
    raise SystemExit(f"ERROR: Invalid boolean value '{raw}'")


def validate_sample_id(sid: str, row_num: int) -> None:
    if not sid:
        raise SystemExit(f"ERROR: Samplesheet row {row_num} has an empty sample ID.")
    if not SAMPLE_ID_RE.match(sid) or ".." in sid or "/" in sid or "\\" in sid:
        raise SystemExit(
            f"ERROR: Samplesheet row {row_num}: unsafe sample ID '{sid}' "
            "(must match ^[A-Za-z0-9][A-Za-z0-9._-]*$ without '..' or path separators)."
        )
    low = sid.lower()
    for ext in RESERVED_EXTS:
        if low.endswith(ext):
            raise SystemExit(
                f"ERROR: Samplesheet row {row_num}: sample ID '{sid}' ends with reserved extension '{ext}'."
            )


def parse_and_validate_samplesheet(path: Path) -> tuple[list[str], OrderedDict[str, list[dict[str, str]]]]:
    if not path.is_file() or path.stat().st_size == 0:
        raise SystemExit(f"ERROR: Samplesheet not found or empty: {path}")

    groups: OrderedDict[str, list[dict[str, str]]] = OrderedDict()
    with path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        required = {"sample", "fastq_1", "read_type"}
        if not required.issubset(set(fieldnames)):
            raise SystemExit(f"ERROR: Samplesheet {path} missing required columns {sorted(required)}; found {fieldnames}")

        for row_num, raw in enumerate(reader, start=2):
            vals = [(v or "").strip() for v in raw.values()]
            if not any(vals):
                continue
            sid = (raw.get("sample") or "").strip()
            validate_sample_id(sid, row_num)
            rt = (raw.get("read_type") or "").strip().lower()
            if rt not in ("paired", "single", "nanopore"):
                raise SystemExit(f"ERROR: Samplesheet row {row_num} ({sid}): invalid read_type '{rt}'")
            fq1 = (raw.get("fastq_1") or "").strip()
            if not fq1:
                raise SystemExit(f"ERROR: Samplesheet row {row_num} ({sid}): empty fastq_1")
            clean_row = {k: (raw.get(k) or "").strip() for k in fieldnames}
            clean_row["read_type"] = rt
            groups.setdefault(sid, []).append(clean_row)

    if not groups:
        raise SystemExit(f"ERROR: Samplesheet has zero sample rows: {path}")

    for sid, rows in groups.items():
        rts = {r["read_type"] for r in rows}
        if len(rts) > 1:
            raise SystemExit(f"ERROR: Sample '{sid}' has conflicting read_type values: {sorted(rts)}")
        strands = {(r.get("strandedness") or "unstranded").lower() for r in rows}
        if len(strands) > 1:
            raise SystemExit(f"ERROR: Sample '{sid}' has conflicting strandedness values: {sorted(strands)}")

    return fieldnames, groups


def _file_identity(raw_path: str) -> dict[str, object]:
    if not raw_path:
        return {"value": ""}
    if raw_path.startswith(("http://", "https://", "ftp://")) or (
        raw_path[:3] in ("SRR", "ERR", "DRR") and "/" not in raw_path
    ):
        return {"value": raw_path}
    p = Path(raw_path)
    if p.exists():
        rp = p.resolve()
        if rp.is_dir():
            entries = sorted(
                (f.name, f.stat().st_size) for f in rp.iterdir() if f.is_file()
            )
            return {"dir": str(rp), "files": entries}
        st = rp.stat()
        return {"path": str(rp), "size": st.st_size, "mtime_ns": st.st_mtime_ns}
    return {"value": raw_path}


def _normalize_sample_rows(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    norm: list[dict[str, object]] = []
    for r in rows:
        fq1 = r.get("fastq_1", "")
        fq2 = r.get("fastq_2", "")
        m1 = r.get("md5_1", "").lower()
        m2 = r.get("md5_2", "").lower()
        norm.append(
            {
                "sample": r.get("sample", ""),
                "fastq_1": {"value": fq1, "md5": m1} if m1 else _file_identity(fq1),
                "fastq_2": {"value": fq2, "md5": m2} if m2 else _file_identity(fq2),
                "read_type": r.get("read_type", ""),
                "strandedness": (r.get("strandedness") or "unstranded").lower(),
                "md5_1": m1,
                "md5_2": m2,
                "library": r.get("library", ""),
            }
        )
    return norm


def compute_sample_rows_sha256(rows: list[dict[str, str]]) -> str:
    payload = json.dumps(_normalize_sample_rows(rows), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _git_rev(pipeline_dir: Path | None) -> str:
    if pipeline_dir is None:
        return "unknown"
    try:
        out = subprocess.check_output(
            ["git", "-C", str(pipeline_dir), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        if out:
            return out
    except Exception:
        pass
    commit_txt = pipeline_dir / "COMMIT.txt"
    if commit_txt.is_file():
        return commit_txt.read_text(encoding="utf-8").strip() or "unknown"
    return "unknown"


def compute_run_fingerprint(
    rows: list[dict[str, str]],
    fasta: str,
    gtf: str,
    gff: str,
    bowtie2_index: str,
    profiles: str,
    save_bam: bool,
    write_cram: bool,
    skip_coverage: bool,
    skip_multiqc: bool,
    extra_args: str,
    pipeline_dir: Path | None,
    star_index: str = "",
) -> dict[str, object]:
    rows_sha = compute_sample_rows_sha256(rows)
    cfg = {
        "sample_rows_sha256": rows_sha,
        "fasta": _file_identity(fasta),
        "gtf": _file_identity(gtf),
        "gff": _file_identity(gff),
        "bowtie2_index": _file_identity(bowtie2_index),
        "profiles": ",".join(sorted(p.strip() for p in profiles.split(",") if p.strip())),
        "save_bam": save_bam,
        "write_cram": write_cram,
        "skip_coverage": skip_coverage,
        "skip_multiqc": skip_multiqc,
        "extra_args": " ".join(extra_args.split()),
        "pipeline_rev": _git_rev(pipeline_dir),
    }
    if star_index:
        cfg["star_index"] = _file_identity(star_index)
    cfg_sha = hashlib.sha256(
        json.dumps(cfg, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return {
        "schema_version": 2,
        "sample": rows[0]["sample"],
        "read_type": rows[0]["read_type"],
        "n_lanes": len(rows),
        "sample_rows_sha256": rows_sha,
        "run_config_sha256": cfg_sha,
        "flags": {
            "save_bam": save_bam,
            "write_cram": write_cram,
            "skip_coverage": skip_coverage,
            "skip_multiqc": skip_multiqc,
        },
        "profiles": cfg["profiles"],
        "pipeline_rev": cfg["pipeline_rev"],
    }


def load_verified_marker(marker_path: Path) -> dict[str, object] | None:
    if not marker_path.is_file() or marker_path.stat().st_size == 0:
        return None
    raw = marker_path.read_text(encoding="utf-8").strip()
    if raw.startswith("{"):
        return json.loads(raw)
    # Legacy key=value marker (schema v1)
    data: dict[str, object] = {"schema_version": 1}
    for line in raw.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            data[k.strip()] = v.strip()
    return data


def infer_flags_from_inventory(sample_dir: Path) -> tuple[bool, bool, bool]:
    """Infer (has_bam, has_cram, has_coverage) from pipeline_info/run_inventory.tsv categories."""
    inv = sample_dir / "pipeline_info" / "run_inventory.tsv"
    if not inv.is_file() or inv.stat().st_size == 0:
        return False, False, False
    cats: set[str] = set()
    with inv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cat = (row.get("category") or "").strip()
            if cat:
                cats.add(cat)
    return (
        "bam" in cats,
        "cram" in cats,
        "coverage_all" in cats or "coverage_unique" in cats,
    )


def verify_sample_outputs(
    sample_dir: Path,
    sample: str,
    save_bam: bool,
    write_cram: bool,
    skip_coverage: bool,
    skip_multiqc: bool,
) -> tuple[bool, str]:
    argv = [
        "--verify-outdir",
        str(sample_dir),
        "--expected-samples",
        sample,
    ]
    if save_bam:
        argv.append("--expect-bam")
    if write_cram:
        argv.append("--expect-cram")
    if not skip_coverage:
        argv.append("--expect-coverage")
    if not skip_multiqc:
        argv.extend(["--require-file", "multiqc/multiqc_report.html"])

    # Capture verify_run_completeness output cleanly via subprocess so stdout/stderr stay tidy
    script = Path(__file__).resolve().parent / "verify_run_completeness.py"
    res = subprocess.run(
        [sys.executable, str(script), *argv],
        capture_output=True,
        text=True,
    )
    if res.returncode == 0:
        return True, res.stdout.strip()
    return False, (res.stderr or res.stdout).strip()


def cmd_list_tasks(args: argparse.Namespace) -> int:
    _fieldnames, groups = parse_and_validate_samplesheet(Path(args.samplesheet))
    print(f"{'task_id':>7}\t{'sample':<24}\t{'read_type':<10}\t{'lanes':>5}\tsource")
    for idx, (sid, rows) in enumerate(groups.items(), start=1):
        fq1 = rows[0].get("fastq_1", "")
        src = (
            "url"
            if fq1.startswith(("http://", "https://", "ftp://"))
            else ("sra" if fq1[:3] in ("SRR", "ERR", "DRR") and "/" not in fq1 else "local")
        )
        print(f"{idx:>7}\t{sid:<24}\t{rows[0]['read_type']:<10}\t{len(rows):>5}\t{src}")
    return 0


def cmd_extract_task(args: argparse.Namespace) -> int:
    fieldnames, groups = parse_and_validate_samplesheet(Path(args.samplesheet))
    keys = list(groups.keys())
    if args.task_id < 1 or args.task_id > len(keys):
        raise SystemExit(f"ERROR: SLURM_ARRAY_TASK_ID={args.task_id} out of range 1..{len(keys)}")
    sid = keys[args.task_id - 1]
    out_csv = Path(args.out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(groups[sid])
    print(sid)
    return 0


def cmd_expected_samples(args: argparse.Namespace) -> int:
    _fieldnames, groups = parse_and_validate_samplesheet(Path(args.samplesheet))
    print(",".join(sorted(groups.keys())))
    return 0


def cmd_write_params_json(args: argparse.Namespace) -> int:
    params: dict[str, object] = {
        "input": str(Path(args.input).resolve()),
        "fasta": str(Path(args.fasta).resolve()),
        "outdir": str(Path(args.outdir).resolve()),
        "save_bam": parse_bool(args.save_bam),
        "write_cram": parse_bool(args.write_cram),
        "skip_coverage": parse_bool(args.skip_coverage),
        "skip_multiqc": parse_bool(args.skip_multiqc),
    }
    if args.gtf:
        params["gtf"] = str(Path(args.gtf).resolve())
    if args.gff:
        params["gff"] = str(Path(args.gff).resolve())
    if args.bowtie2_index:
        params["bowtie2_index"] = str(Path(args.bowtie2_index).resolve())
    if args.star_index:
        params["star_index"] = str(Path(args.star_index).resolve())
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(params, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


def cmd_fingerprint(args: argparse.Namespace) -> int:
    _fieldnames, groups = parse_and_validate_samplesheet(Path(args.samplesheet))
    if args.sample not in groups:
        raise SystemExit(f"ERROR: Sample '{args.sample}' not found in {args.samplesheet}")
    fp = compute_run_fingerprint(
        rows=groups[args.sample],
        fasta=args.fasta,
        gtf=args.gtf or "",
        gff=args.gff or "",
        bowtie2_index=args.bowtie2_index or "",
        star_index=args.star_index or "",
        profiles=args.profiles,
        save_bam=parse_bool(args.save_bam),
        write_cram=parse_bool(args.write_cram),
        skip_coverage=parse_bool(args.skip_coverage),
        skip_multiqc=parse_bool(args.skip_multiqc),
        extra_args=args.extra_args or "",
        pipeline_dir=Path(args.pipeline_dir) if args.pipeline_dir else None,
    )
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(fp, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


def cmd_check_marker(args: argparse.Namespace) -> int:
    """Exit 0 = verified & matches (skip); 10 = missing/damaged (run/repair); 20 = config/input mismatch (abort)."""
    sample_dir = Path(args.sample_dir)
    marker = load_verified_marker(sample_dir / ".verified_ok")
    if marker is None:
        return 10

    expected = json.loads(Path(args.fingerprint_json).read_text(encoding="utf-8"))
    if marker.get("schema_version") != 2:
        print(
            f"ERROR: Existing .verified_ok for '{args.sample}' uses legacy v1 format without fingerprint. "
            "Use a fresh OUTROOT or set FORCE_RERUN=1.",
            file=sys.stderr,
        )
        return 20

    if marker.get("run_config_sha256") != expected.get("run_config_sha256"):
        print(
            f"ERROR: Input/configuration mismatch for already-verified sample '{args.sample}'!\n"
            f"  recorded: rows={marker.get('sample_rows_sha256')} config={marker.get('run_config_sha256')} "
            f"lanes={marker.get('n_lanes')} profiles={marker.get('profiles')}\n"
            f"  current : rows={expected.get('sample_rows_sha256')} config={expected.get('run_config_sha256')} "
            f"lanes={expected.get('n_lanes')} profiles={expected.get('profiles')}\n"
            "Use a new OUTROOT for changed inputs/settings, or set FORCE_RERUN=1 to intentionally replace.",
            file=sys.stderr,
        )
        return 20

    flags = expected["flags"]
    ok, msg = verify_sample_outputs(
        sample_dir=sample_dir,
        sample=args.sample,
        save_bam=bool(flags["save_bam"]),
        write_cram=bool(flags["write_cram"]),
        skip_coverage=bool(flags["skip_coverage"]),
        skip_multiqc=bool(flags["skip_multiqc"]),
    )
    if not ok:
        print(
            f"WARNING: Marker matches for '{args.sample}', but published outputs failed integrity check; "
            f"re-running to repair:\n{msg}",
            file=sys.stderr,
        )
        return 10

    return 0


def cmd_write_marker(args: argparse.Namespace) -> int:
    fp = json.loads(Path(args.fingerprint_json).read_text(encoding="utf-8"))
    fp["job_id"] = args.job_id
    fp["task_id"] = args.task_id
    fp["node"] = args.node
    fp["cpus"] = args.cpus
    fp["wall_seconds"] = args.wall_seconds
    fp["completed_at"] = args.completed_at
    out = Path(args.out)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(fp, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(out)
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    p_list = sub.add_parser("list-tasks")
    p_list.add_argument("--samplesheet", required=True)
    p_list.set_defaults(func=cmd_list_tasks)

    p_ext = sub.add_parser("extract-task")
    p_ext.add_argument("--samplesheet", required=True)
    p_ext.add_argument("--task-id", required=True, type=int)
    p_ext.add_argument("--out-csv", required=True)
    p_ext.set_defaults(func=cmd_extract_task)

    p_exp = sub.add_parser("expected-samples")
    p_exp.add_argument("--samplesheet", required=True)
    p_exp.set_defaults(func=cmd_expected_samples)

    p_prm = sub.add_parser("write-params-json")
    p_prm.add_argument("--out", required=True)
    p_prm.add_argument("--input", required=True)
    p_prm.add_argument("--fasta", required=True)
    p_prm.add_argument("--gtf", default="")
    p_prm.add_argument("--gff", default="")
    p_prm.add_argument("--bowtie2-index", default="")
    p_prm.add_argument("--star-index", default="")
    p_prm.add_argument("--outdir", required=True)
    p_prm.add_argument("--save-bam", default="false")
    p_prm.add_argument("--write-cram", default="true")
    p_prm.add_argument("--skip-coverage", default="false")
    p_prm.add_argument("--skip-multiqc", default="true")
    p_prm.set_defaults(func=cmd_write_params_json)

    p_fp = sub.add_parser("fingerprint")
    p_fp.add_argument("--samplesheet", required=True)
    p_fp.add_argument("--sample", required=True)
    p_fp.add_argument("--fasta", required=True)
    p_fp.add_argument("--gtf", default="")
    p_fp.add_argument("--gff", default="")
    p_fp.add_argument("--bowtie2-index", default="")
    p_fp.add_argument("--star-index", default="")
    p_fp.add_argument("--profiles", required=True)
    p_fp.add_argument("--save-bam", default="false")
    p_fp.add_argument("--write-cram", default="true")
    p_fp.add_argument("--skip-coverage", default="false")
    p_fp.add_argument("--skip-multiqc", default="true")
    p_fp.add_argument("--extra-args", default="")
    p_fp.add_argument("--pipeline-dir", default="")
    p_fp.add_argument("--out", required=True)
    p_fp.set_defaults(func=cmd_fingerprint)

    p_chk = sub.add_parser("check-marker")
    p_chk.add_argument("--sample-dir", required=True)
    p_chk.add_argument("--fingerprint-json", required=True)
    p_chk.add_argument("--sample", required=True)
    p_chk.set_defaults(func=cmd_check_marker)

    p_wm = sub.add_parser("write-marker")
    p_wm.add_argument("--fingerprint-json", required=True)
    p_wm.add_argument("--out", required=True)
    p_wm.add_argument("--job-id", required=True)
    p_wm.add_argument("--task-id", required=True)
    p_wm.add_argument("--node", required=True)
    p_wm.add_argument("--cpus", required=True)
    p_wm.add_argument("--wall-seconds", required=True)
    p_wm.add_argument("--completed-at", required=True)
    p_wm.set_defaults(func=cmd_write_marker)

    args = p.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
