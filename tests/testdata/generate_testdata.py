#!/usr/bin/env python3
"""Generate deterministic synthetic test data for mtinti/nf-tryprnaseq.

Contig 1 (`test_genome`, 5,000 bp) is byte-for-byte identical to the original
myRna-seq synthetic genome (seed=42) so the deposited NCBI SRA test accession
SRR35542580 maps cleanly to it with exact counts (gene1=10, gene2=8, gene3=2).

Contig 2 (`test_chr2`, 8,500 bp) adds comprehensive kinetoplastid & option edge cases:
  - `gene4_rev`       : minus-strand CDS for strandedness testing (forward/reverse/auto)
  - `vsgA` / `vsgB`   : 100% identical paralog pair (MAPQ 0/1) for all-reads vs unique
  - `gene5_sl`        : reads carrying a 5' T. brucei spliced-leader prefix (soft-clipping)
  - `ovlA` / `ovlB`   : overlapping CDS pair (`6100..6600` & `6300..6800`) testing `-O`
  - `ontMidA`/`ontMidB`: near-identical paralog pair (~1% divergence) yielding intermediate
                        ONT MAPQ (strictly between short-read MAPQ 2/10 and ONT MAPQ 60)
  - Plus 3 half-mapped paired-end reads on `gene2` (R1 mapped, R2 unmapped) testing `-B`.
"""

from __future__ import annotations

import gzip
import hashlib
import json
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
            continue
        elif r < indel_rate:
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
    half_mapped_gene: str | None = None,
    half_mapped_count: int = 0,
) -> tuple[list[tuple[str, str, str]], list[tuple[str, str, str]]]:
    rng = random.Random(seed)
    r1_recs: list[tuple[str, str, str]] = []
    r2_recs: list[tuple[str, str, str]] = []

    for gid, spec in plan.items():
        feat = features_map[gid]
        chrom_seq = contigs_map[feat["chrom"]]
        start = spec.get("window_start", feat["start"])
        end = spec.get("window_end", feat["end"])
        strand = feat["strand"]
        total = spec["total"]
        dups = spec["duplicates"]
        n_unique = total - dups
        add_sl = spec.get("sl_prefix", False)
        frag_sz = spec.get("fragment_size", fragment_size)

        max_start = end - frag_sz
        step = max(1, (max_start - start) // max(1, n_unique))
        unique_starts = [start + min(i * step + rng.randint(0, max(0, step - 1)), max_start - start) for i in range(n_unique)]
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
            frag_genomic = chrom_seq[frag_start : frag_start + frag_sz]
            mrna_frag = frag_genomic if strand == "+" else revcomp(frag_genomic)

            if add_sl:
                sense_read = (TB_SL_PREFIX + mrna_frag)[:read_length]
            else:
                sense_read = mrna_frag[:read_length]

            antisense_read = revcomp(mrna_frag[-read_length:])

            if strand_protocol == "reverse":
                seq1, seq2 = antisense_read, sense_read
            elif strand_protocol == "forward":
                seq1, seq2 = sense_read, antisense_read
            else:
                raise ValueError(f"Unsupported strand_protocol: {strand_protocol}")

            tag = "dup" if idx > n_unique else "uniq"
            rid = f"{gid}_{strand_protocol}_{tag}_{idx}"
            r1_recs.append((f"{rid}/1", seq1, qual_str(rng, len(seq1))))
            r2_recs.append((f"{rid}/2", seq2, qual_str(rng, len(seq2))))

    # Optional half-mapped PE reads (R1 maps cleanly to half_mapped_gene, R2 unmapped) to test -B
    if half_mapped_gene and half_mapped_count > 0:
        feat = features_map[half_mapped_gene]
        chrom_seq = contigs_map[feat["chrom"]]
        unmapped_mate = "ACGTACGTAC" * 10  # 100 bp periodic sequence absent from genome
        for idx in range(1, half_mapped_count + 1):
            rstart = feat["start"] + 40 + idx * 35
            sub = chrom_seq[rstart : rstart + read_length]
            mrna = sub if feat["strand"] == "+" else revcomp(sub)
            seq1 = revcomp(mrna) if strand_protocol == "reverse" else mrna
            rid = f"{half_mapped_gene}_halfmapped_{idx}"
            r1_recs.append((f"{rid}/1", seq1, qual_str(rng, len(seq1))))
            r2_recs.append((f"{rid}/2", unmapped_mate, qual_str(rng, len(unmapped_mate))))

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
        start = spec.get("window_start", feat["start"])
        end = spec.get("window_end", feat["end"])
        strand = feat["strand"]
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
    """Simulate ONT direct-RNA (forward-stranded) reads with realistic errors."""
    rng = random.Random(seed)
    recs: list[tuple[str, str, str]] = []

    for gid, spec in plan.items():
        feat = features_map[gid]
        chrom_seq = contigs_map[feat["chrom"]]
        start = spec.get("window_start", feat["start"])
        end = spec.get("window_end", feat["end"])
        strand = feat["strand"]
        win_len = end - start
        total = spec["total"]
        add_sl = spec.get("sl_prefix", False)
        sub_rate = spec.get("ont_sub_rate", 0.025)
        indel_rate = spec.get("ont_indel_rate", 0.01)

        for idx in range(1, total + 1):
            lo = min(win_len - 10, 380)
            hi = min(win_len - 5, 480)
            rlen = rng.randint(lo, hi) if hi > lo else max(150, win_len - 10)
            rstart = rng.randint(start, end - rlen)
            sub = chrom_seq[rstart : rstart + rlen]
            mrna = sub if strand == "+" else revcomp(sub)
            if add_sl:
                mrna = TB_SL_PREFIX + mrna
            noisy = mutate_ont(rng, mrna, sub_rate=sub_rate, indel_rate=indel_rate)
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

    # 2) Contig 2 (8,500 bp): first 6,000 bp unchanged + overlapping genes (ovlA/ovlB) +
    #    near-identical diverged paralogs (ontMidA/ontMidB) for intermediate ONT MAPQ
    rng_chr2 = random.Random(2026)
    chr2_list = [rng_chr2.choice(["A", "T", "G", "C"]) for _ in range(8500)]
    # 100% identical paralog pair: vsgB == vsgA
    chr2_list[3500:4100] = chr2_list[1500:2100]
    # Near-identical paralog pair: ontMidB (7700..8200) copies ontMidA (7000..7500) with 3 SNPs (~0.6% divergence)
    # so clean ONT reads spanning ontMidA get intermediate minimap2 MAPQ strictly in (10, 60)
    ont_copy = list(chr2_list[7000:7500])
    alt = {"A": "G", "G": "A", "C": "T", "T": "C"}
    for pos in (120, 250, 380):
        ont_copy[pos] = alt[ont_copy[pos]]
    chr2_list[7700:8200] = ont_copy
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
        {"chrom": "test_chr2", "gene_id": "ovlA", "start": 6100, "end": 6600, "strand": "+"},
        {"chrom": "test_chr2", "gene_id": "ovlB", "start": 6300, "end": 6800, "strand": "+"},
        {"chrom": "test_chr2", "gene_id": "ontMidA", "start": 7000, "end": 7500, "strand": "+"},
        {"chrom": "test_chr2", "gene_id": "ontMidB", "start": 7700, "end": 8200, "strand": "+"},
    ]
    features_map = {f["gene_id"]: f for f in features}

    write_fasta(genome_dir / "genome.fa", contigs)
    write_gtf(genome_dir / "annotation.gtf", features)
    write_gff3(genome_dir / "annotation.gff3", contigs, features)

    # Short-read simulation plan (adds 4 reads strictly inside ovlA∩ovlB [6310..6590] to test -O)
    short_plan = {
        "gene1": {"total": 10, "duplicates": 5},
        "gene2": {"total": 8, "duplicates": 4},
        "gene3": {"total": 4, "duplicates": 2},
        "gene4_rev": {"total": 12, "duplicates": 6},
        "vsgA": {"total": 10, "duplicates": 5},
        "gene5_sl": {"total": 6, "duplicates": 0, "sl_prefix": True},
        "ovlA": {"total": 4, "duplicates": 0, "window_start": 6310, "window_end": 6590, "fragment_size": 220},
    }

    # ONT simulation plan (adds ovlA∩ovlB + ontMidA intermediate-MAPQ reads)
    ont_plan = {
        "gene1": {"total": 10, "duplicates": 0},
        "gene2": {"total": 8, "duplicates": 0},
        "gene3": {"total": 4, "duplicates": 0},
        "gene4_rev": {"total": 12, "duplicates": 0},
        "vsgA": {"total": 10, "duplicates": 0},
        "gene5_sl": {"total": 6, "duplicates": 0, "sl_prefix": True},
        "ovlA": {"total": 4, "duplicates": 0, "window_start": 6310, "window_end": 6590},
        "ontMidA": {"total": 6, "duplicates": 0, "ont_sub_rate": 0.0, "ont_indel_rate": 0.0},
    }

    # Paired-end reverse-stranded (single lane) + 3 half-mapped pairs on gene2 to test -B
    pe_r1, pe_r2 = simulate_paired_dataset(
        contigs_map,
        features_map,
        short_plan,
        "reverse",
        seed=101,
        half_mapped_gene="gene2",
        half_mapped_count=3,
    )
    write_fastq_gz(reads_dir / "pe_rev_R1.fastq.gz", pe_r1)
    write_fastq_gz(reads_dir / "pe_rev_R2.fastq.gz", pe_r2)

    # Paired-end 2-lane technical replicate merge test
    l1_r1, l1_r2 = simulate_paired_dataset(contigs_map, features_map, short_plan, "reverse", seed=201)
    l2_r1, l2_r2 = simulate_paired_dataset(contigs_map, features_map, short_plan, "reverse", seed=202)
    write_fastq_gz(reads_dir / "pe_lane1_R1.fastq.gz", l1_r1)
    write_fastq_gz(reads_dir / "pe_lane1_R2.fastq.gz", l1_r2)
    write_fastq_gz(reads_dir / "pe_lane2_R1.fastq.gz", l2_r1)
    write_fastq_gz(reads_dir / "pe_lane2_R2.fastq.gz", l2_r2)

    # Single-end forward-stranded
    se_recs = simulate_single_dataset(contigs_map, features_map, short_plan, "forward", seed=301)
    write_fastq_gz(reads_dir / "se_fwd.fastq.gz", se_recs)

    # Nanopore long reads
    ont_recs = simulate_nanopore_dataset(contigs_map, features_map, ont_plan, seed=401)
    write_fastq_gz(reads_dir / "ont_long.fastq.gz", ont_recs)

    checksums = {
        p.name: md5_file(p)
        for p in sorted(reads_dir.glob("*.fastq.gz"))
    }

    expected = {
        "checksums": checksums,
        "samples": {
            "PE_REV": {
                "all": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsg_pair_sum": 10, "gene5_sl": 6, "ovlA": 4, "ovlB": 4},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsgA": 0, "vsgB": 0, "gene5_sl": 6, "ovlA": 4, "ovlB": 4},
                "dedup_unique": {"gene1": 5, "gene2": 4, "gene3": 2, "gene4_rev": 6, "vsgA": 0, "vsgB": 0, "gene5_sl": 6, "ovlA": 4, "ovlB": 4},
            },
            "PE_MERGED": {
                "all": {"gene1": 20, "gene2": 16, "gene3": 8, "gene4_rev": 24, "vsg_pair_sum": 20, "gene5_sl": 12, "ovlA": 8, "ovlB": 8},
                "unique": {"gene1": 20, "gene2": 16, "gene3": 8, "gene4_rev": 24, "vsgA": 0, "vsgB": 0, "gene5_sl": 12, "ovlA": 8, "ovlB": 8},
            },
            "SE_FWD": {
                "all": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsg_pair_sum": 10, "gene5_sl": 6, "ovlA": 4, "ovlB": 4},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsgA": 0, "vsgB": 0, "gene5_sl": 6, "ovlA": 4, "ovlB": 4},
            },
            "ONT_LONG": {
                "all": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsg_pair_sum": 10, "gene5_sl": 6, "ovlA": 4, "ovlB": 4, "ontMidA": 6},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 4, "gene4_rev": 12, "vsgA": 0, "vsgB": 0, "gene5_sl": 6, "ovlA": 4, "ovlB": 4, "ontMidA": 0},
            },
            "SRA_TEST": {
                "accession": "SRR35542580",
                "all": {"gene1": 10, "gene2": 8, "gene3": 2, "gene4_rev": 0, "vsgA": 0, "vsgB": 0, "gene5_sl": 0, "ovlA": 0, "ovlB": 0},
                "unique": {"gene1": 10, "gene2": 8, "gene3": 2, "gene4_rev": 0, "vsgA": 0, "vsgB": 0, "gene5_sl": 0, "ovlA": 0, "ovlB": 0},
            },
        },
    }
    (out_dir / "expected_counts.json").write_text(json.dumps(expected, indent=2) + "\n")

    samplesheet_lines = [
        "sample,fastq_1,fastq_2,read_type,strandedness,md5_1,md5_2",
        f"PE_REV,tests/testdata/reads/pe_rev_R1.fastq.gz,tests/testdata/reads/pe_rev_R2.fastq.gz,paired,reverse,{checksums['pe_rev_R1.fastq.gz']},{checksums['pe_rev_R2.fastq.gz']}",
        f"PE_MERGED,tests/testdata/reads/pe_lane1_R1.fastq.gz,tests/testdata/reads/pe_lane1_R2.fastq.gz,paired,reverse,{checksums['pe_lane1_R1.fastq.gz']},{checksums['pe_lane1_R2.fastq.gz']}",
        f"PE_MERGED,tests/testdata/reads/pe_lane2_R1.fastq.gz,tests/testdata/reads/pe_lane2_R2.fastq.gz,paired,reverse,{checksums['pe_lane2_R1.fastq.gz']},{checksums['pe_lane2_R2.fastq.gz']}",
        f"SE_FWD,tests/testdata/reads/se_fwd.fastq.gz,,single,forward,{checksums['se_fwd.fastq.gz']},",
        f"ONT_LONG,tests/testdata/reads/ont_long.fastq.gz,,nanopore,forward,{checksums['ont_long.fastq.gz']},",
    ]
    (out_dir / "samplesheet_test.csv").write_text("\n".join(samplesheet_lines) + "\n")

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
