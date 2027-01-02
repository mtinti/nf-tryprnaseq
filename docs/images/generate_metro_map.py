#!/usr/bin/env python3
"""Generate animated nf-core-style metro-map SVG diagrams (light & dark) for mtinti/nf-tryprnaseq.

Sized and typographically tuned for crisp legibility at GitHub README width (~900 px).
Uses pure SVG CSS @keyframes (stroke-dashoffset flow streaks) + SMIL <animateMotion>
data packets — zero JavaScript, so animations run natively inside GitHub README
<picture>/<img> elements across Chrome, Safari, Firefox, and Edge.
"""

from __future__ import annotations

import html
from pathlib import Path

THEMES = {
    "light": {
        "bg": "#FFFFFF",
        "band_a": "#F8FAFC",
        "band_b": "#F1F5F9",
        "band_border": "#E2E8F0",
        "title": "#0F172A",
        "subtitle": "#475569",
        "stage_text": "#475569",
        "label": "#0F172A",
        "sublabel": "#475569",
        "station_fill": "#FFFFFF",
        "pill_fill": "#FFFFFF",
        "pill_stroke": "#CBD5E1",
        "legend_bg": "#F8FAFC",
        "legend_border": "#E2E8F0",
        "flow_streak": "#FFFFFF",
        "flow_streak_opacity": "0.65",
        "packet_core": "#FFFFFF",
        "illumina": "#16A34A",
        "nanopore": "#7C3AED",
        "sra": "#D97706",
        "reference": "#2563EB",
        "quant": "#E11D48",
        "qc": "#0891B2",
    },
    "dark": {
        "bg": "#0D1117",
        "band_a": "#161B22",
        "band_b": "#11161D",
        "band_border": "#30363D",
        "title": "#F0F6FC",
        "subtitle": "#9CA3AF",
        "stage_text": "#9CA3AF",
        "label": "#F0F6FC",
        "sublabel": "#A5B4C6",
        "station_fill": "#0D1117",
        "pill_fill": "#161B22",
        "pill_stroke": "#30363D",
        "legend_bg": "#161B22",
        "legend_border": "#30363D",
        "flow_streak": "#FFFFFF",
        "flow_streak_opacity": "0.52",
        "packet_core": "#FFFFFF",
        "illumina": "#22C55E",
        "nanopore": "#A78BFA",
        "sra": "#F59E0B",
        "reference": "#60A5FA",
        "quant": "#FB7185",
        "qc": "#22D3EE",
    },
}


def esc(text: str) -> str:
    return html.escape(text, quote=True)


def build_svg(theme_name: str) -> str:
    c = THEMES[theme_name]
    w, h = 1460, 1020

    # Canonical forward-directed paths (every d runs strictly source -> destination)
    p_ref_main = "M 90 774 H 478"
    p_ref_bt2 = "M 478 774 H 484 Q 496 774 496 762 V 344 Q 496 330 510 330 H 560"
    p_ref_mm2 = "M 478 774 H 484 Q 496 774 496 762 V 602 Q 496 588 510 588 H 570"
    p_ref_gtf = (
        "M 484 774 H 872 Q 886 774 886 788 V 846 Q 886 860 900 860 "
        "H 1196 Q 1208 860 1208 848 V 252 Q 1208 240 1196 240"
    )
    p_ref_to_bt2_full = (
        "M 90 774 H 484 Q 496 774 496 762 V 344 Q 496 330 510 330 H 560"
    )
    p_ref_to_mm2_full = (
        "M 90 774 H 484 Q 496 774 496 762 V 602 Q 496 588 510 588 H 570"
    )
    p_ref_to_gtf_full = (
        "M 90 774 H 872 Q 886 774 886 788 V 846 Q 886 860 900 860 "
        "H 1196 Q 1208 860 1208 848 V 252 Q 1208 240 1196 240"
    )

    p_mqc_rail = (
        "M 438 330 V 166 Q 438 154 452 154 H 1210 Q 1220 154 1220 166 "
        "V 782 Q 1220 794 1228 794 H 1236"
    )
    p_mqc_nanoplot = "M 438 588 V 330"
    p_mqc_bt2 = "M 560 330 V 154"
    p_mqc_picard = "M 818 376 V 154"
    p_mqc_fc = "M 1084 240 V 154"
    p_mqc_nanoplot_full = (
        "M 438 588 V 166 Q 438 154 452 154 H 1210 Q 1220 154 1220 166 "
        "V 782 Q 1220 794 1228 794 H 1236"
    )
    p_mqc_bt2_full = (
        "M 560 330 V 166 Q 560 154 572 154 H 1210 Q 1220 154 1220 166 "
        "V 782 Q 1220 794 1228 794 H 1236"
    )
    p_mqc_picard_full = (
        "M 818 376 V 166 Q 818 154 830 154 H 1210 Q 1220 154 1220 166 "
        "V 782 Q 1220 794 1228 794 H 1236"
    )

    # SRA / ENA accession line (Amber) feeds BOTH Illumina (fastp) and Nanopore (minimap2)
    p_sra_illumina = "M 84 224 H 352 Q 372 224 372 244 V 310 Q 372 330 392 330 H 438"
    p_sra_ont_draw = "M 372 310 V 568 Q 372 588 392 588 H 570"
    p_sra_ont_full = "M 84 224 H 352 Q 372 224 372 244 V 568 Q 372 588 392 588 H 570"

    p_illumina = (
        "M 88 330 H 584 Q 602 330 612 354 L 630 432 Q 636 456 656 456 H 700 "
        "Q 718 456 730 432 L 744 396 Q 754 376 772 376 H 810 "
        "Q 828 376 836 398 L 848 436 Q 854 456 870 456"
    )

    p_nanopore = (
        "M 88 588 H 584 Q 602 588 612 564 L 630 506 Q 636 488 656 488 H 870"
    )

    p_fc_all = "M 870 456 H 902 Q 920 456 920 438 V 258 Q 920 240 938 240 H 1236"
    p_fc_uniq_draw = "M 920 342 H 1084 Q 1102 342 1102 324 V 258 Q 1102 240 1120 240"
    p_fc_uniq_full = (
        "M 870 456 H 902 Q 920 456 920 438 V 360 Q 920 342 938 342 "
        "H 1084 Q 1102 342 1102 324 V 258 Q 1102 240 1120 240 H 1236"
    )

    p_bw_all = "M 870 456 H 1236"
    p_bw_uniq_draw = (
        "M 920 456 V 556 Q 920 574 938 574 H 1150 "
        "Q 1168 574 1168 556 V 474 Q 1168 456 1186 456"
    )
    p_bw_uniq_full = (
        "M 870 456 H 902 Q 920 456 920 474 V 556 Q 920 574 938 574 "
        "H 1150 Q 1168 574 1168 556 V 474 Q 1168 456 1186 456 H 1236"
    )

    p_archive = "M 870 488 H 902 Q 920 488 920 506 V 666 Q 920 684 938 684 H 1236"
    p_qc_draw = "M 920 666 V 776 Q 920 794 938 794 H 1236"
    p_qc_full = "M 870 488 H 902 Q 920 488 920 506 V 776 Q 920 794 938 794 H 1236"

    def track(path_d: str, color: str, flow_speed: str = "flow-med") -> str:
        return (
            f'<path class="line" stroke="{color}" d="{path_d}"/>\n'
            f'  <path class="flow-overlay {flow_speed}" d="{path_d}"/>'
        )

    def packet(
        path_d: str,
        color: str,
        dur: float,
        begin: float,
        radius: float = 6.2,
    ) -> str:
        halo_r = round(radius * 2.0, 1)
        return (
            f'    <g class="data-packet" opacity="0">\n'
            f'      <circle r="{halo_r}" fill="{color}" opacity="0.36"/>\n'
            f'      <circle r="{radius}" fill="{c["packet_core"]}" stroke="{color}" stroke-width="3.2"/>\n'
            f'      <animate attributeName="opacity" values="0;1;1;0" keyTimes="0;0.05;0.95;1" '
            f'dur="{dur}s" begin="{begin}s" repeatCount="indefinite"/>\n'
            f'      <animateMotion dur="{dur}s" begin="{begin}s" repeatCount="indefinite" '
            f'calcMode="linear" path="{path_d}"/>\n'
            f'    </g>'
        )

    def station(
        x: int,
        y: int,
        color: str,
        label: str,
        sub: str = "",
        pos: str = "below",
        r: float = 13.5,
        dx: int = 0,
    ) -> str:
        l_esc = esc(label)
        s_esc = esc(sub)
        tx = x + dx
        out = [
            f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c["station_fill"]}" stroke="{color}" stroke-width="6"/>'
        ]
        if pos == "above":
            ly = y - (43 if sub else 26)
            out.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                out.append(f'<text x="{tx}" y="{ly + 19}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        elif pos == "below":
            ly = y + 36
            out.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                out.append(f'<text x="{tx}" y="{ly + 19}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        return "\n    ".join(out)

    def interchange(
        x: int,
        y1: int,
        y2: int,
        label: str,
        sub: str = "",
        pos: str = "below",
        dx: int = 0,
    ) -> str:
        top, bot = min(y1, y2), max(y1, y2)
        height = (bot - top) + 32
        l_esc = esc(label)
        s_esc = esc(sub)
        tx = x + dx
        parts = [
            f'<rect x="{x - 16}" y="{top - 16}" width="32" height="{height}" rx="16" '
            f'fill="{c["station_fill"]}" stroke="{c["label"]}" stroke-width="4.5"/>',
            f'<circle cx="{x}" cy="{top}" r="6.5" fill="{c["label"]}"/>',
            f'<circle cx="{x}" cy="{bot}" r="6.5" fill="{c["label"]}"/>',
        ]
        if pos == "above":
            ly = top - (45 if sub else 28)
            parts.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                parts.append(f'<text x="{tx}" y="{ly + 19}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        elif pos == "below":
            ly = bot + 39
            parts.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                parts.append(f'<text x="{tx}" y="{ly + 19}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        return "\n    ".join(parts)

    def output_badge(x: int, y: int, text: str, sub: str, color: str) -> str:
        bw = 196
        bh = 62 if sub else 42
        ty = y - 4 if sub else y + 6
        t_esc = esc(text)
        s_esc = esc(sub)
        lines = [
            f'<rect x="{x}" y="{y - bh // 2}" width="{bw}" height="{bh}" rx="14" '
            f'fill="{c["pill_fill"]}" stroke="{color}" stroke-width="3.2"/>',
            f'<text x="{x + bw / 2}" y="{ty}" text-anchor="middle" class="badge-txt" fill="{color}">{t_esc}</text>',
        ]
        if sub:
            lines.append(
                f'<text x="{x + bw / 2}" y="{ty + 20}" text-anchor="middle" class="st-sub">{s_esc}</text>'
            )
        return "\n    ".join(lines)

    packets = "\n".join(
        [
            # SRA / ENA accession -> fastp & minimap2 (Amber)
            packet(p_sra_illumina, c["sra"], dur=4.4, begin=-0.4),
            packet(p_sra_ont_full, c["sra"], dur=5.8, begin=-2.7),
            # Illumina PE/SE (Local / ENA FTP·HTTPS) -> Index (Green)
            packet(p_illumina, c["illumina"], dur=6.4, begin=-0.8),
            packet(p_illumina, c["illumina"], dur=6.4, begin=-4.0),
            # Nanopore ONT (Local / ENA FTP·HTTPS) -> Index (Purple)
            packet(p_nanopore, c["nanopore"], dur=6.0, begin=-1.5),
            packet(p_nanopore, c["nanopore"], dur=6.0, begin=-4.5),
            # Reference Prep -> Bowtie2, minimap2, GTF quant (Blue)
            packet(p_ref_to_bt2_full, c["reference"], dur=7.2, begin=-1.2, radius=4.8),
            packet(p_ref_to_mm2_full, c["reference"], dur=6.4, begin=-3.6, radius=4.8),
            packet(p_ref_to_gtf_full, c["reference"], dur=9.5, begin=-2.2, radius=4.8),
            # Quantification & BigWig Coverage (Rose)
            packet(p_fc_all, c["quant"], dur=4.8, begin=-0.6),
            packet(p_fc_uniq_full, c["quant"], dur=5.2, begin=-2.8),
            packet(p_bw_all, c["quant"], dur=4.4, begin=-1.6),
            packet(p_bw_uniq_full, c["quant"], dur=5.4, begin=-3.9),
            # Archival & QC (Cyan)
            packet(p_archive, c["qc"], dur=4.8, begin=-1.0),
            packet(p_qc_full, c["qc"], dur=5.0, begin=-3.2),
            # MultiQC overhead metrics collector (Cyan)
            packet(p_mqc_rail, c["qc"], dur=8.8, begin=-0.9, radius=4.4),
            packet(p_mqc_nanoplot_full, c["qc"], dur=9.8, begin=-2.2, radius=4.4),
            packet(p_mqc_bt2_full, c["qc"], dur=7.8, begin=-3.7, radius=4.4),
            packet(p_mqc_picard_full, c["qc"], dur=6.6, begin=-5.2, radius=4.4),
        ]
    )

    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">
  <defs>
    <style>
      .title        {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 36px; font-weight: 800; fill: {c["title"]}; }}
      .subtitle     {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 17.5px; font-weight: 500; fill: {c["subtitle"]}; }}
      .stage        {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 14.5px; font-weight: 800; letter-spacing: 0.9px; fill: {c["stage_text"]}; }}
      .st-label     {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 17px; font-weight: 700; fill: {c["label"]}; paint-order: stroke; stroke: {c["band_b"]}; stroke-width: 5.5px; stroke-linejoin: round; }}
      .st-sub       {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 13.5px; font-weight: 500; fill: {c["sublabel"]}; paint-order: stroke; stroke: {c["band_b"]}; stroke-width: 4.5px; stroke-linejoin: round; }}
      .badge-txt    {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 15.8px; font-weight: 800; }}
      .legend-txt   {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 16.5px; font-weight: 600; fill: {c["label"]}; }}
      .line         {{ fill: none; stroke-width: 10.5; stroke-linecap: round; stroke-linejoin: round; }}
      .flow-overlay {{ fill: none; stroke: {c["flow_streak"]}; stroke-opacity: {c["flow_streak_opacity"]}; stroke-width: 3.8; stroke-linecap: round; stroke-linejoin: round; stroke-dasharray: 12 44; }}
      .flow-fast    {{ animation: metro-flow 1.4s linear infinite; }}
      .flow-med     {{ animation: metro-flow 1.8s linear infinite; }}
      .flow-slow    {{ animation: metro-flow 2.3s linear infinite; }}
      .line-dash    {{ fill: none; stroke-width: 4.2; stroke-linecap: round; stroke-linejoin: round; stroke-dasharray: 9 7; opacity: 0.8; animation: dash-flow 1.6s linear infinite; }}
      .line-dash-s  {{ fill: none; stroke-width: 4.2; stroke-linecap: round; stroke-linejoin: round; stroke-dasharray: 9 7; opacity: 0.85; }}
      @keyframes metro-flow {{
        from {{ stroke-dashoffset: 56; }}
        to   {{ stroke-dashoffset: 0; }}
      }}
      @keyframes dash-flow {{
        from {{ stroke-dashoffset: 32; }}
        to   {{ stroke-dashoffset: 0; }}
      }}
      @media (prefers-reduced-motion: reduce) {{
        .flow-overlay, .line-dash {{ animation: none; }}
      }}
    </style>
  </defs>

  <!-- Background -->
  <rect width="{w}" height="{h}" rx="20" fill="{c["bg"]}"/>

  <!-- Header -->
  <text x="26" y="48" class="title">mtinti/nf-tryprnaseq</text>
  <text x="26" y="78" class="subtitle">Kinetoplastid &amp; intronless-genome RNA-seq · Nextflow DSL2 + nf-core/modules · ENA/SRA, Bowtie2, Nanopore minimap2, dual all/unique</text>

  <!-- Stage Columns -->
  <g>
    <rect x="24"   y="100" width="356" height="776" rx="14" fill="{c["band_a"]}" stroke="{c["band_border"]}" stroke-width="1.2"/>
    <rect x="392"  y="100" width="298" height="776" rx="14" fill="{c["band_b"]}" stroke="{c["band_border"]}" stroke-width="1.2"/>
    <rect x="702"  y="100" width="174" height="776" rx="14" fill="{c["band_a"]}" stroke="{c["band_border"]}" stroke-width="1.2"/>
    <rect x="888"  y="100" width="328" height="776" rx="14" fill="{c["band_b"]}" stroke="{c["band_border"]}" stroke-width="1.2"/>
    <rect x="1228" y="100" width="208" height="776" rx="14" fill="{c["band_a"]}" stroke="{c["band_border"]}" stroke-width="1.2"/>

    <text x="202"  y="128" text-anchor="middle" class="stage">1. INPUT &amp; REF PREP</text>
    <text x="541"  y="128" text-anchor="middle" class="stage">2. QC, ALIGN &amp; MERGE</text>
    <text x="789"  y="128" text-anchor="middle" class="stage">3. DEDUP &amp; INDEX</text>
    <text x="1052" y="128" text-anchor="middle" class="stage">4. QUANT, COV &amp; QC</text>
    <text x="1332" y="128" text-anchor="middle" class="stage">5. OUTPUTS</text>
  </g>

  <!-- ====================================================================== -->
  <!-- METRO LINES (WITH ANIMATED FLOW STREAKS)                               -->
  <!-- ====================================================================== -->

  <!-- REFERENCE PREP LINE (Blue) along bottom y=774; feeds aligners & featureCounts -->
  {track(p_ref_main, c["reference"], "flow-slow")}
  <path class="line-dash" stroke="{c["reference"]}" d="{p_ref_bt2}"/>
  <path class="line-dash" stroke="{c["reference"]}" d="{p_ref_mm2}"/>
  <path class="line-dash" stroke="{c["reference"]}" d="{p_ref_gtf}"/>

  <!-- MULTIQC METRICS COLLECTOR (Cyan dashed overhead rail y=154 -> right gutter x=1220) -->
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_rail}"/>
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_nanoplot}"/>
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_bt2}"/>
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_picard}"/>
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_fc}"/>

  <!-- SRA / ENA ACCESSION LINE (Amber) y=224 -> feeds Illumina (y=330) & Nanopore (y=588) -->
  {track(p_sra_ont_draw, c["sra"], "flow-fast")}
  {track(p_sra_illumina, c["sra"], "flow-fast")}

  <!-- ILLUMINA PE/SE LINE (Green) y=330 -> merge -> Picard -> Index -->
  {track(p_illumina, c["illumina"], "flow-med")}

  <!-- NANOPORE ONT LINE (Purple) y=588 -> merge -> bypass Picard -> Index -->
  {track(p_nanopore, c["nanopore"], "flow-med")}

  <!-- QUANTIFICATION & COVERAGE LINE (Rose) from Index (856, 456) -->
  {track(p_fc_all, c["quant"], "flow-med")}
  {track(p_fc_uniq_draw, c["quant"], "flow-med")}
  {track(p_bw_all, c["quant"], "flow-med")}
  {track(p_bw_uniq_draw, c["quant"], "flow-med")}

  <!-- QC & ARCHIVAL LINE (Cyan) from Index (856, 488) -->
  {track(p_archive, c["qc"], "flow-med")}
  {track(p_qc_draw, c["qc"], "flow-med")}

  <!-- ====================================================================== -->
  <!-- ANIMATED DATA PACKETS (SMIL animateMotion, pure SVG, zero JS)          -->
  <!-- ====================================================================== -->
  <g>
{packets}
  </g>

  <!-- ====================================================================== -->
  <!-- STATIONS                                                               -->
  <!-- ====================================================================== -->
  <g>
    <!-- Stage 1: Inputs (SRA/ENA accessions, ENA FTP/HTTPS + Local FASTQs) & Reference Prep -->
    {station(84,  224, c["sra"],       "SRA / ENA",       "SRR / ERR / DRR",      "above")}
    {station(198, 224, c["sra"],       "prefetch",        "vdb-validate",         "above")}
    {station(312, 224, c["sra"],       "fasterq-dump",    "+ pigz",               "above")}

    {station(88,  330, c["illumina"],  "Illumina FASTQ",  "Local / ENA",          "below", dx=6)}
    {station(206, 330, c["illumina"],  "DOWNLOAD",        "ENA FTP / HTTPS",      "above")}
    {station(314, 330, c["illumina"],  "CHECK_MD5",       "optional",             "below", dx=-4)}

    {station(88,  588, c["nanopore"],  "Nanopore FASTQ",  "Local / ENA ONT",      "below", dx=6)}
    {station(206, 588, c["nanopore"],  "DOWNLOAD",        "ENA FTP / HTTPS",      "above")}
    {station(314, 588, c["nanopore"],  "CHECK_MD5",       "optional",             "below", dx=-4)}

    {station(90,  774, c["reference"], "FASTA + GTF",     ".fa/.gz & .gff3",      "below", dx=6)}
    {station(206, 774, c["reference"], "gunzip + gffread","auto .gz & GFF3->GTF", "above", dx=-4)}
    {station(320, 774, c["reference"], "VALIDATE_GTF",    "fail-fast check",      "below", dx=-4)}
    {station(426, 774, c["reference"], "faidx + bt2-build","or --bowtie2_index",  "above", dx=-12)}

    <!-- Stage 2: Trimming, Alignment & Merge -->
    {station(438, 330, c["illumina"],  "fastp",           "QC & trimming",        "below")}
    {station(560, 330, c["illumina"],  "Bowtie2",         "align + @RG",          "below")}
    {station(438, 588, c["nanopore"],  "NanoPlot",        "ONT read QC",          "below")}
    {station(570, 588, c["nanopore"],  "minimap2",        "-x map-ont + @RG",     "below", dx=8)}
    {interchange(656, 456, 488,        "samtools merge",  "multi-lane",           "above", dx=12)}

    <!-- Stage 3: Dedup & Index -->
    {station(776, 376, c["illumina"],  "MarkDuplicates",  "samtools pipe / Picard", "above")}
    {interchange(856, 456, 488,        "samtools index",  "BAM + BAI",              "below", dx=-22)}

    <!-- Stage 4: Parallel Quantification, Coverage, QC & Archival -->
    {station(990,  240, c["quant"],    "featureCounts (all)",    "-M -O / -L --primary", "above", dx=10)}
    {station(1150, 240, c["quant"],    "Matrix + TPM",           "counts/TPM/RPKM",      "above")}
    {station(1020, 342, c["quant"],    "featureCounts (unique)", "-Q MAPQ (2 / 60)",     "below", dx=14)}

    {station(1046, 456, c["quant"],    "Coverage (all)",         "mosdepth / deepTools", "below")}
    {station(1046, 574, c["quant"],    "Coverage (unique)",      "-Q MAPQ -> bigWig",    "below")}

    {station(992,  684, c["qc"],       "PUBLISH_BAM",            "opt. --save_bam",      "below", dx=6)}
    {station(1142, 684, c["qc"],       "CRAM_ARCHIVE",           "6-check CRAM",         "below")}

    {station(992,  794, c["qc"],       "flagstat + idxstats",    "BAM & contig QC",      "below", dx=6)}
    {station(1142, 794, c["qc"],       "samtools stats",         "insert & error",       "below", dx=4)}

    <!-- Stage 5: Final Outputs -->
    {output_badge(1236, 240, "Counts / TPM / RPKM", "all & unique matrices",  c["quant"])}
    {output_badge(1236, 456, "BigWig Tracks",       "all & unique coverage",  c["quant"])}
    {output_badge(1236, 684, "BAM / Verified CRAM", "6 checks + MD5 pass",    c["qc"])}
    {output_badge(1236, 794, "MultiQC Report",      "+ QC flags & versions",  c["qc"])}
  </g>

  <!-- ====================================================================== -->
  <!-- TWO-ROW LEGEND BAR (crisp large text)                                  -->
  <!-- ====================================================================== -->
  <g transform="translate(24, 892)">
    <rect width="1412" height="106" rx="14" fill="{c["legend_bg"]}" stroke="{c["legend_border"]}" stroke-width="1.2"/>

    <!-- Row 1 -->
    <line x1="34"  y1="34" x2="82"  y2="34" class="line" stroke="{c["illumina"]}"/>
    <text x="96"   y="40" class="legend-txt">Illumina (Local / ENA)</text>

    <line x1="382" y1="34" x2="430" y2="34" class="line" stroke="{c["nanopore"]}"/>
    <text x="444"  y="40" class="legend-txt">Nanopore (Local / ENA)</text>

    <line x1="736" y1="34" x2="784" y2="34" class="line" stroke="{c["sra"]}"/>
    <text x="798"  y="40" class="legend-txt">SRA / ENA Accessions</text>

    <line x1="1096" y1="34" x2="1144" y2="34" class="line" stroke="{c["reference"]}"/>
    <text x="1158" y="40" class="legend-txt">Reference Prep</text>

    <!-- Row 2 -->
    <line x1="34"  y1="76" x2="82"  y2="76" class="line" stroke="{c["quant"]}"/>
    <text x="96"   y="82" class="legend-txt">Quantification &amp; BigWigs</text>

    <line x1="382" y1="76" x2="430" y2="76" class="line" stroke="{c["qc"]}"/>
    <text x="444"  y="82" class="legend-txt">QC, Archival &amp; MultiQC</text>

    <line x1="736" y1="76" x2="784" y2="76" class="line-dash-s" stroke="{c["qc"]}"/>
    <text x="798"  y="82" class="legend-txt">Metrics / Reference feed</text>
  </g>
</svg>
'''
    return svg


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    for theme in ("light", "dark"):
        out_path = out_dir / f"tryprnaseq_metro_map_{theme}.svg"
        out_path.write_text(build_svg(theme), encoding="utf-8")
        print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
