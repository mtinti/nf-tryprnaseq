#!/usr/bin/env python3
"""Generate deterministic synthetic test data for mtinti/tryprnaseq.

Contig 1 (`test_genome`, 5,000 bp) is byte-for-byte identical to the original
myRna-seq synthetic genome (seed=42) so the deposited NCBI SRA test accession
SRR35542580 maps cleanly to it with exact counts (gene1=10, gene2=8, gene3=2).

Contig 2 (`test_chr2`, 6,000 bp) adds comprehensive kinetoplastid edge cases:
  - `gene4_rev`  : minus-strand CDS for strandedness testing (forward/reverse/auto)
  - `vsgA`/`vsgB`: 100% identical paralog pair for all-reads vs unique (MAPQ) testing
  - `gene5_sl`   : reads carrying a 5' T. brucei spliced-leader prefix to verify
                   bowtie2 --very-sensitive-local soft-clipping
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import random
from pathlib import Path

# 25 nt 3'-end of the 39 nt Trypanosoma brucei spliced leader (SL) RNA
TB_SL_PREFIX = "TATTAGAACAGTTTCTGTACTATATTG"[:25]

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def write_fasta(path: Path, contigs: list[tuple[str, str]]) -> None:
    with path.open("w") as fh:
        for name, seq in contigs:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


def write_gtf(path: Path, features: list[dict]) -> None:
    with path.open("w") as fh:
        for f in features:
            chrom = f["chrom"]
            start = f["start"] + 1  # 1-based inclusive
            end = f["end"]
            strand = f["strand"]
            gid = f["gene_id"]
            tid = f"{gid}.1"
            attrs = f'transcript_id "{tid}"; gene_id "{gid}";'
            fh.write(f"{chrom}\tSynthetic\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n")
            fh.write(f"{chrom}\tSynthetic\texon\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n")
            fh.write(f"{chrom}\tSynthetic\tCDS\t{start}\t{end}\t.\t{strand}\t0\t{attrs}\n")


def write_gff3(path: Path, contigs: list[tuple[str, str]], features: list[dict]) -> None:
    with path.open("w") as fh:
        fh.write("##gff-version 3\n")
        for name, seq in contigs:
            fh.write(f"##sequence-region {name} 1 {len(seq)}\n")
        for f in features:
            chrom = f["chrom"]
            start = f["start"] + 1
            end = f["end"]
            strand = f["strand"]
            gid = f["gene_id"]
            mrna_id = f"{gid}:mRNA"
            fh.write(
                f"{chrom}\tTriTrypDB_Synthetic\tgene\t{start}\t{end}\t.\t{strand}\t.\t"
                f"ID={gid};description=synthetic_{gid};ebi_biotype=protein_coding\n"
            )
            fh.write(
                f"{chrom}\tTriTrypDB_Synthetic\tmRNA\t{start}\t{end}\t.\t{strand}\t.\t"
                f"ID={mrna_id};Parent={gid};gene_id={gid}\n"
            )
            fh.write(
                f"{chrom}\tTriTrypDB_Synthetic\texon\t{start}\t{end}\t.\t{strand}\t.\t"
                f"ID=exon_{gid}-E1;Parent={mrna_id};gene_id={gid}\n"
            )
            fh.write(
                f"{chrom}\tTriTrypDB_Synthetic\tCDS\t{start}\t{end}\t.\t{strand}\t0\t"
                f"ID={gid}-CDS1;Parent={mrna_id};gene_id={gid}\n"
            )


def write_fastq_gz(path: Path, records: list[tuple[str, str, str]]) -> None:
    # Deterministic mtime=0 so gzipped test fixtures have reproducible bytes & MD5
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            for read_id, seq, qual in records:
                gz.write(f"@{read_id}\n{seq}\n+\n{qual}\n".encode("ascii"))


def qual_str(rng: random.Random, length: int, low: int = 30, high: int = 40) -> str:
    return "".join(chr(rng.randint(low, high) + 33) for _ in range(length))


def mutate_ont(rng: random.Random, seq: str, sub_rate: float = 0.025, indel_rate: float = 0.01) -> str:
    bases = "ACGT"
    out: list[str] = []
    for b in seq:
        r = rng.random()
        if r < indel_rate / 2:
            # deletion
            continue
        elif r < indel_rate:
            # insertion
            out.append(b)
            out.append(rng.choice(bases))
        elif r < indel_rate + sub_rate:
            out.append(rng.choice([x for x in bases if x != b]))
        else:
            out.append(b)
    return "".join(out)


def simulate_paired_dataset(
    contigs_map: dict[str, str],
    features_map: dict[str, dict],
    plan: dict[str, dict],
    strand_protocol: str,
    seed: int,
    read_length: int = 100,
    fragment_size: int = 260,
) -> tuple[list[tuple[str, str, str]], list[tuple[str, str, str]]]:
    """Simulate paired-end reads with controlled duplicates and optional 5' SL prefix.

    strand_protocol:
      - 'reverse' (fr-firststrand / TruSeq Stranded / dUTP): R1 is antisense to mRNA, R2 is sense.
      - 'forward' (fr-secondstrand): R1 is sense to mRNA, R2 is antisense.
    """
    rng = random.Random(seed)
    r1_recs: list[tuple[str, str, str]] = []
    r2_recs: list[tuple[str, str, str]] = []

    for gid, spec in plan.items():
        feat = features_map[gid]
        chrom_seq = contigs_map[feat["chrom"]]
        start, end, strand = feat["start"], feat["end"], feat["strand"]
        total = spec["total"]
        dups = spec["duplicates"]
        n_unique = total - dups
        add_sl = spec.get("sl_prefix", False)

        # Pick distinct fragment start coordinates for unique reads so Picard doesn't collide them
        max_start = end - fragment_size
        step = max(1, (max_start - start) // max(1, n_unique))
        unique_starts = [start + min(i * step + rng.randint(0, max(0, step - 1)), max_start - start) for i in range(n_unique)]
        # Guarantee uniqueness of start positions
        seen: set[int] = set()
        dedup_starts: list[int] = []
        for s in unique_starts:
            while s in seen and s < max_start:
                s += 1
            while s in seen and s > start:
                s -= 1
            seen.add(s)
            dedup_starts.append(s)

        all_starts = list(dedup_starts)
        for i in range(dups):
            all_starts.append(dedup_starts[i % len(dedup_starts)])

        for idx, frag_start in enumerate(all_starts, start=1):
            frag_genomic = chrom_seq[frag_start : frag_start + fragment_size]
            # mRNA 5'->3' sequence of the fragment
            mrna_frag = frag_genomic if strand == "+" else revcomp(frag_genomic)

            if add_sl:
                # 5' end of mRNA carries spliced leader prefix; trim tail to keep fixed read_length
                sense_read = (TB_SL_PREFIX + mrna_frag)[:read_length]
            else:
                sense_read = mrna_frag[:read_length]

            antisense_read = revcomp(mrna_frag[-read_length:])

            if strand_protocol == "reverse":
                # R1 = antisense to transcript, R2 = sense to transcript
                seq1, seq2 = antisense_read, sense_read
            elif strand_protocol == "forward":
                # R1 = sense to transcript, R2 = antisense to transcript
                seq1, seq2 = sense_read, antisense_read
            else:
                raise ValueError(f"Unsupported strand_protocol: {strand_protocol}")

            tag = "dup" if idx > n_unique else "uniq"
            rid = f"{gid}_{strand_protocol}_{tag}_{idx}"
            r1_recs.append((f"{rid}/1", seq1, qual_str(rng, len(seq1))))
            r2_recs.append((f"{rid}/2", seq2, qual_str(rng, len(seq2))))

    return r1_recs, r2_recs


def simulate_single_dataset(
    contigs_map: dict[str, str],
    features_map: dict[str, dict],
    plan: dict[str, dict],
    strand_protocol: str,
    seed: int,
    read_length: int = 100,
) -> list[tuple[str, str, str]]:
    rng = random.Random(seed)
    recs: list[tuple[str, str, str]] = []

    for gid, spec in plan.items():
        feat = features_map[gid]
        chrom_seq = contigs_map[feat["chrom"]]
        start, end, strand = feat["start"], feat["end"], feat["strand"]
        total = spec["total"]
        dups = spec["duplicates"]
        n_unique = total - dups
        add_sl = spec.get("sl_prefix", False)

        max_start = end - read_length
        step = max(1, (max_start - start) // max(1, n_unique))
        unique_starts = [start + min(i * step, max_start - start) for i in range(n_unique)]
        all_starts = list(unique_starts) + [unique_starts[i % len(unique_starts)] for i in range(dups)]

        for idx, rstart in enumerate(all_starts, start=1):
            sub = chrom_seq[rstart : rstart + read_length]
            mrna_read = sub if strand == "+" else revcomp(sub)
            if add_sl:
                mrna_read = (TB_SL_PREFIX + mrna_read)[:read_length]
            seq = mrna_read if strand_protocol == "forward" else revcomp(mrna_read)
            tag = "dup" if idx > n_unique else "uniq"
            rid = f"{gid}_se_{strand_protocol}_{tag}_{idx}"
            recs.append((rid, seq, qual_str(rng, len(seq))))

    return recs


def simulate_nanopore_dataset(
    contigs_map: dict[str, str],
    features_map: dict[str, dict],
    plan: dict[str, dict],
    seed: int,
) -> list[tuple[str, str, str]]:
    """Simulate 400-500 bp ONT direct-RNA (forward-stranded) reads with realistic errors."""
    rng = random.Random(seed)
    recs: list[tuple[str, str, str]] = []

    for gid, spec in plan.items():
        feat = features_map[gid]
        chrom_seq = contigs_map[feat["chrom"]]
        start, end, strand = feat["start"], feat["end"], feat["strand"]
        cds_len = end - start
        total = spec["total"]
        add_sl = spec.get("sl_prefix", False)

        for idx in range(1, total + 1):
            rlen = min(cds_len - 10, rng.randint(380, 480))
            rstart = rng.randint(start, end - rlen)
            sub = chrom_seq[rstart : rstart + rlen]
            mrna = sub if strand == "+" else revcomp(sub)
            if add_sl:
                mrna = TB_SL_PREFIX + mrna
            noisy = mutate_ont(rng, mrna)
            rid = f"{gid}_ont_{idx}"
            recs.append((rid, noisy, qual_str(rng, len(noisy), low=15, high=25)))

    return recs


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    genome_dir = out_dir / "genome"
    reads_dir = out_dir / "reads"
    genome_dir.mkdir(parents=True, exist_ok=True)
    reads_dir.mkdir(parents=True, exist_ok=True)

    # 1) Contig 1: BYTE-FOR-BYTE IDENTICAL to myRna-seq random_genome.fa (for SRR35542580)
    rng_chr1 = random.Random(42)
    chr1_seq = "".join(rng_chr1.choice(["A", "T", "G", "C"]) for _ in range(5000))

    # 2) Contig 2: minus-strand gene, identical paralog pair (vsgA == vsgB), SL-tagged gene
    rng_chr2 = random.Random(2026)
    chr2_list = [rng_chr2.choice(["A", "T", "G", "C"]) for _ in range(6000)]
    # Make vsgB (3500..4100, 0-based) 100% identical to vsgA (1500..2100, 0-based)
    chr2_list[3500:4100] = chr2_list[1500:2100]
    chr2_seq = "".join(chr2_list)

    contigs = [("test_genome", chr1_seq), ("test_chr2", chr2_seq)]
    contigs_map = dict(contigs)

    features = [
        {"chrom": "test_genome", "gene_id": "gene1", "start": 10, "end": 500, "strand": "+"},
        {"chrom": "test_genome", "gene_id": "gene2", "start": 2000, "end": 2500, "strand": "+"},
        {"chrom": "test_genome", "gene_id": "gene3", "start": 4000, "end": 4500, "strand": "+"},
        {"chrom": "test_chr2", "gene_id": "gene4_rev", "start": 100, "end": 700, "strand": "-"},
        {"chrom": "test_chr2", "gene_id": "vsgA", "start": 1500, "end": 2100, "strand": "+"},
        {"chrom": "test_chr2", "gene_id": "vsgB", "start": 3500, "end": 4100, "strand": "+"},
        {"chrom": "test_chr2", "gene_id": "gene5_sl", "start": 4800, "end": 5400, "strand": "+"},
    ]
    features_map = {f["gene_id"]: f for f in features}

    write_fasta(genome_dir / "genome.fa", contigs)
    write_gtf(genome_dir / "annotation.gtf", features)
    write_gff3(genome_dir / "annotation.gff3", contigs, features)

    # Read simulation plan (50 fragments/reads per sample)
    plan = {
        "gene1": {"total": 10, "duplicates": 5},
        "gene2": {"total": 8, "duplicates": 4},
        "gene3": {"total": 4, "duplicates": 2},
        "gene4_rev": {"total": 12, "duplicates": 6},
        "vsgA": {"total": 10, "duplicates": 5},  # identical to vsgB -> MAPQ 0/1
        "gene5_sl": {"total": 6, "duplicates": 0, "sl_prefix": True},
    }

    # Paired-end reverse-stranded (single lane)
    pe_r1, pe_r2 = simulate_paired_dataset(contigs_map, features_map, plan, "reverse", seed=101)
    write_fastq_gz(reads_dir / "pe_rev_R1.fastq.gz", pe_r1)
    write_fastq_gz(reads_dir / "pe_rev_R2.fastq.gz", pe_r2)

    # Paired-end 2-lane technical replicate merge test (distinct seeds -> 2x counts when merged)
    l1_r1, l1_r2 = simulate_paired_dataset(contigs_map, features_map, plan, "reverse", seed=201)
    l2_r1, l2_r2 = simulate_paired_dataset(contigs_map, features_map, plan, "reverse", seed=202)
    write_fastq_gz(reads_dir / "pe_lane1_R1.fastq.gz", l1_r1)
    write_fastq_gz(reads_dir / "pe_lane1_R2.fastq.gz", l1_r2)
    write_fastq_gz(reads_dir / "pe_lane2_R1.fastq.gz", l2_r1)
    write_fastq_gz(reads_dir / "pe_lane2_R2.fastq.gz", l2_r2)

    # Single-end forward-stranded
    se_recs = simulate_single_dataset(contigs_map, features_map, plan, "forward", seed=301)
    write_fastq_gz(reads_dir / "se_fwd.fastq.gz", se_recs)

    # Nanopore long reads (direct RNA / forward-stranded, 380-480 bp with ONT-like errors)
    ont_recs = simulate_nanopore_dataset(contigs_map, features_map, plan, seed=401)
    write_fastq_gz(reads_dir / "ont_long.fastq.gz", ont_recs)

    # Compute MD5s for all generated FASTQs
    checksums = {
        p.name: md5_file(p)
        for p in sorted(reads_dir.glob("*.fastq.gz"))
    }

    # Write expected ground-truth counts & checksums
    expected = {
        "checksums": checksums,
        "samples": {
            "PE_REV": {
                "all": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsg_pair_sum": 10, "gene5_sl": 6},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsgA": 0, "vsgB": 0, "gene5_sl": 6},
                "dedup_unique": {"gene1": 5, "gene2": 4, "gene3": 2, "gene4_rev": 6, "vsgA": 0, "vsgB": 0, "gene5_sl": 6},
            },
            "PE_MERGED": {
                "all": {"gene1": 20, "gene2": 16, "gene3": 8, "gene4_rev": 24, "vsg_pair_sum": 20, "gene5_sl": 12},
                "unique": {"gene1": 20, "gene2": 16, "gene3": 8, "gene4_rev": 24, "vsgA": 0, "vsgB": 0, "gene5_sl": 12},
            },
            "SE_FWD": {
                "all": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsg_pair_sum": 10, "gene5_sl": 6},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsgA": 0, "vsgB": 0, "gene5_sl": 6},
            },
            "ONT_LONG": {
                "all": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsg_pair_sum": 10, "gene5_sl": 6},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsgA": 0, "vsgB": 0, "gene5_sl": 6},
            },
            "SRA_TEST": {
                "accession": "SRR35542580",
                "all": {"gene1": 10, "gene2": 8, "gene3": 2, "gene4_rev": 0, "vsgA": 0, "vsgB": 0, "gene5_sl": 0},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 2, "gene4_rev": 0, "vsgA": 0, "vsgB": 0, "gene5_sl": 0},
            },
        },
    }
    (out_dir / "expected_counts.json").write_text(json.dumps(expected, indent=2) + "\n")

    # Write default hermetic test samplesheet (local + MD5s + technical-replicate merge + SE + ONT)
    samplesheet_lines = [
        "sample,fastq_1,fastq_2,read_type,strandedness,md5_1,md5_2",
        f"PE_REV,tests/testdata/reads/pe_rev_R1.fastq.gz,tests/testdata/reads/pe_rev_R2.fastq.gz,paired,reverse,{checksums['pe_rev_R1.fastq.gz']},{checksums['pe_rev_R2.fastq.gz']}",
        f"PE_MERGED,tests/testdata/reads/pe_lane1_R1.fastq.gz,tests/testdata/reads/pe_lane1_R2.fastq.gz,paired,reverse,{checksums['pe_lane1_R1.fastq.gz']},{checksums['pe_lane1_R2.fastq.gz']}",
        f"PE_MERGED,tests/testdata/reads/pe_lane2_R1.fastq.gz,tests/testdata/reads/pe_lane2_R2.fastq.gz,paired,reverse,{checksums['pe_lane2_R1.fastq.gz']},{checksums['pe_lane2_R2.fastq.gz']}",
        f"SE_FWD,tests/testdata/reads/se_fwd.fastq.gz,,single,forward,{checksums['se_fwd.fastq.gz']},",
        f"ONT_LONG,tests/testdata/reads/ont_long.fastq.gz,,nanopore,forward,{checksums['ont_long.fastq.gz']},",
    ]
    (out_dir / "samplesheet_test.csv").write_text("\n".join(samplesheet_lines) + "\n")

    # Write SRA test samplesheet (uses deposited SRR35542580)
    sra_lines = [
        "sample,fastq_1,fastq_2,read_type,strandedness,md5_1,md5_2",
        "SRA_TEST,SRR35542580,,paired,unstranded,,",
    ]
    (out_dir / "samplesheet_sra.csv").write_text("\n".join(sra_lines) + "\n")

    print(f"Generated synthetic test dataset in {out_dir}")
    for name, digest in checksums.items():
        print(f"  {name}: {digest}")


if __name__ == "__main__":
    main()
