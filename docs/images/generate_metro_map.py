#!/usr/bin/env python3
"""Generate animated nf-core-style metro-map SVG diagrams (light & dark) for mtinti/tryprnaseq.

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
        "stage_text": "#64748B",
        "label": "#0F172A",
        "sublabel": "#475569",
        "station_fill": "#FFFFFF",
        "pill_fill": "#FFFFFF",
        "pill_stroke": "#CBD5E1",
        "legend_bg": "#F8FAFC",
        "legend_border": "#E2E8F0",
        "flow_streak": "#FFFFFF",
        "flow_streak_opacity": "0.62",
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
        "subtitle": "#8B949E",
        "stage_text": "#8B949E",
        "label": "#F0F6FC",
        "sublabel": "#9CA3AF",
        "station_fill": "#0D1117",
        "pill_fill": "#161B22",
        "pill_stroke": "#30363D",
        "legend_bg": "#161B22",
        "legend_border": "#30363D",
        "flow_streak": "#FFFFFF",
        "flow_streak_opacity": "0.48",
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
    w, h = 1540, 800

    # Canonical forward-directed paths (every d runs strictly source -> destination)
    p_ref_main = "M 96 640 H 472"
    p_ref_bt2 = "M 472 640 H 480 Q 492 640 492 628 V 262 Q 492 248 506 248 H 566"
    p_ref_mm2 = "M 472 640 H 480 Q 492 640 492 628 V 482 Q 492 470 506 470 H 566"
    p_ref_gtf = "M 480 640 H 1252 Q 1266 640 1266 626 V 206 Q 1266 194 1252 194"
    p_ref_to_bt2_full = (
        "M 96 640 H 480 Q 492 640 492 628 V 262 Q 492 248 506 248 H 566"
    )
    p_ref_to_mm2_full = (
        "M 96 640 H 480 Q 492 640 492 628 V 482 Q 492 470 506 470 H 566"
    )
    p_ref_to_gtf_full = (
        "M 96 640 H 1252 Q 1266 640 1266 626 V 206 Q 1266 194 1252 194"
    )

    p_mqc_rail = (
        "M 432 248 V 148 Q 432 136 446 136 H 1264 Q 1276 136 1276 148 "
        "V 556 Q 1276 568 1290 568 H 1306"
    )
    p_mqc_bt2 = "M 566 248 V 136"
    p_mqc_picard = "M 840 294 V 136"
    p_mqc_fc = "M 1114 194 V 136"
    p_mqc_bt2_full = (
        "M 566 248 V 148 Q 566 136 578 136 H 1264 Q 1276 136 1276 148 "
        "V 556 Q 1276 568 1290 568 H 1306"
    )
    p_mqc_picard_full = (
        "M 840 294 V 148 Q 840 136 852 136 H 1264 Q 1276 136 1276 148 "
        "V 556 Q 1276 568 1290 568 H 1306"
    )

    p_sra = "M 96 178 H 324 Q 344 178 344 198 V 228 Q 344 248 364 248 H 432"

    p_illumina = (
        "M 96 248 H 600 Q 618 248 628 268 L 646 326 Q 652 344 672 344 H 720 "
        "Q 738 344 750 326 L 766 306 Q 776 294 794 294 H 840 "
        "Q 858 294 868 312 L 884 334 Q 892 344 908 344"
    )

    p_nanopore = (
        "M 96 470 H 600 Q 618 470 628 450 L 646 384 Q 652 366 672 366 H 908"
    )

    p_fc_all = "M 908 344 H 954 Q 972 344 972 326 V 212 Q 972 194 990 194 H 1306"
    p_fc_uniq_draw = "M 972 260 H 1134 Q 1152 260 1152 242 V 212 Q 1152 194 1170 194"
    p_fc_uniq_full = (
        "M 908 344 H 954 Q 972 344 972 326 V 278 Q 972 260 990 260 "
        "H 1134 Q 1152 260 1152 242 V 212 Q 1152 194 1170 194 H 1306"
    )

    p_bw_all = "M 908 344 H 1306"
    p_bw_uniq_draw = (
        "M 972 344 V 400 Q 972 416 990 416 H 1174 "
        "Q 1192 416 1192 400 V 360 Q 1192 344 1210 344"
    )
    p_bw_uniq_full = (
        "M 908 344 H 954 Q 972 344 972 362 V 400 Q 972 416 990 416 "
        "H 1174 Q 1192 416 1192 400 V 360 Q 1192 344 1210 344 H 1306"
    )

    p_archive = "M 908 366 H 954 Q 972 366 972 384 V 478 Q 972 496 990 496 H 1306"
    p_qc_draw = "M 972 478 V 550 Q 972 568 990 568 H 1306"
    p_qc_full = "M 908 366 H 954 Q 972 366 972 384 V 550 Q 972 568 990 568 H 1306"

    def track(path_d: str, color: str, flow_speed: str = "flow-med") -> str:
        """Draw a solid metro line with an animated directional flow-streak overlay."""
        return (
            f'<path class="line" stroke="{color}" d="{path_d}"/>\n'
            f'  <path class="flow-overlay {flow_speed}" d="{path_d}"/>'
        )

    def packet(
        path_d: str,
        color: str,
        dur: float,
        begin: float,
        radius: float = 4.2,
    ) -> str:
        """Draw a glowing data packet gliding smoothly along path_d via SMIL animateMotion.

        Starts at opacity="0" and fades in/out via <animate> so static SVG renderers
        never show a stray dot at (0,0) while live browsers get smooth station departures
        and arrivals.
        """
        halo_r = round(radius * 2.05, 1)
        return (
            f'    <g class="data-packet" opacity="0">\n'
            f'      <circle r="{halo_r}" fill="{color}" opacity="0.34"/>\n'
            f'      <circle r="{radius}" fill="{c["packet_core"]}" stroke="{color}" stroke-width="2.4"/>\n'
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
        r: int = 9,
        dx: int = 0,
    ) -> str:
        l_esc = esc(label)
        s_esc = esc(sub)
        tx = x + dx
        out = [
            f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c["station_fill"]}" stroke="{color}" stroke-width="4.5"/>'
        ]
        if pos == "above":
            ly = y - (27 if sub else 16)
            out.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                out.append(f'<text x="{tx}" y="{ly + 13}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        elif pos == "below":
            ly = y + 23
            out.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                out.append(f'<text x="{tx}" y="{ly + 13}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        return "\n    ".join(out)

    def interchange(x: int, y1: int, y2: int, label: str, sub: str = "", pos: str = "below", dx: int = 0) -> str:
        top, bot = min(y1, y2), max(y1, y2)
        height = (bot - top) + 22
        l_esc = esc(label)
        s_esc = esc(sub)
        tx = x + dx
        parts = [
            f'<rect x="{x - 11}" y="{top - 11}" width="22" height="{height}" rx="11" '
            f'fill="{c["station_fill"]}" stroke="{c["label"]}" stroke-width="3.5"/>',
            f'<circle cx="{x}" cy="{top}" r="4.5" fill="{c["label"]}"/>',
            f'<circle cx="{x}" cy="{bot}" r="4.5" fill="{c["label"]}"/>',
        ]
        if pos == "above":
            ly = top - (29 if sub else 18)
            parts.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                parts.append(f'<text x="{tx}" y="{ly + 13}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        elif pos == "below":
            ly = bot + 27
            parts.append(f'<text x="{tx}" y="{ly}" text-anchor="middle" class="st-label">{l_esc}</text>')
            if sub:
                parts.append(f'<text x="{tx}" y="{ly + 13}" text-anchor="middle" class="st-sub">{s_esc}</text>')
        return "\n    ".join(parts)

    def output_badge(x: int, y: int, text: str, sub: str, color: str) -> str:
        bw = 186
        bh = 42 if sub else 30
        ty = y - 3 if sub else y + 4
        t_esc = esc(text)
        s_esc = esc(sub)
        lines = [
            f'<rect x="{x}" y="{y - bh // 2}" width="{bw}" height="{bh}" rx="12" '
            f'fill="{c["pill_fill"]}" stroke="{color}" stroke-width="2.4"/>',
            f'<text x="{x + bw / 2}" y="{ty}" text-anchor="middle" class="badge-txt" fill="{color}">{t_esc}</text>',
        ]
        if sub:
            lines.append(
                f'<text x="{x + bw / 2}" y="{ty + 14}" text-anchor="middle" class="st-sub">{s_esc}</text>'
            )
        return "\n    ".join(lines)

    # Flowing data packets across every route (negative begin = already mid-transit on first paint)
    packets = "\n".join(
        [
            # SRA -> fastp (Amber)
            packet(p_sra, c["sra"], dur=4.4, begin=-0.4),
            packet(p_sra, c["sra"], dur=4.4, begin=-2.6),
            # Illumina PE/SE -> Index (Green)
            packet(p_illumina, c["illumina"], dur=6.4, begin=-0.8),
            packet(p_illumina, c["illumina"], dur=6.4, begin=-4.0),
            # Nanopore ONT -> Index (Purple)
            packet(p_nanopore, c["nanopore"], dur=6.0, begin=-1.5),
            packet(p_nanopore, c["nanopore"], dur=6.0, begin=-4.5),
            # Reference Prep -> Bowtie2, minimap2, GTF quant (Blue, slightly smaller)
            packet(p_ref_to_bt2_full, c["reference"], dur=7.2, begin=-1.2, radius=3.4),
            packet(p_ref_to_mm2_full, c["reference"], dur=6.4, begin=-3.6, radius=3.4),
            packet(p_ref_to_gtf_full, c["reference"], dur=9.5, begin=-2.2, radius=3.4),
            # Quantification & BigWig Coverage (Rose)
            packet(p_fc_all, c["quant"], dur=4.8, begin=-0.6),
            packet(p_fc_uniq_full, c["quant"], dur=5.2, begin=-2.8),
            packet(p_bw_all, c["quant"], dur=4.4, begin=-1.6),
            packet(p_bw_uniq_full, c["quant"], dur=5.4, begin=-3.9),
            # Archival & QC (Cyan)
            packet(p_archive, c["qc"], dur=4.8, begin=-1.0),
            packet(p_qc_full, c["qc"], dur=5.0, begin=-3.2),
            # MultiQC overhead metrics collector (Cyan, subtle smaller beads)
            packet(p_mqc_rail, c["qc"], dur=8.8, begin=-0.9, radius=3.0),
            packet(p_mqc_bt2_full, c["qc"], dur=7.8, begin=-3.7, radius=3.0),
            packet(p_mqc_picard_full, c["qc"], dur=6.6, begin=-5.2, radius=3.0),
        ]
    )

    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">
  <defs>
    <style>
      .title        {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 26px; font-weight: 800; fill: {c["title"]}; }}
      .subtitle     {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 13.5px; font-weight: 500; fill: {c["subtitle"]}; }}
      .stage        {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 11px; font-weight: 700; letter-spacing: 1.1px; fill: {c["stage_text"]}; }}
      .st-label     {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 12px; font-weight: 700; fill: {c["label"]}; paint-order: stroke; stroke: {c["band_b"]}; stroke-width: 4.5px; stroke-linejoin: round; }}
      .st-sub       {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 10px; font-weight: 500; fill: {c["sublabel"]}; paint-order: stroke; stroke: {c["band_b"]}; stroke-width: 3.5px; stroke-linejoin: round; }}
      .badge-txt    {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 12px; font-weight: 700; }}
      .legend-txt   {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; font-size: 12px; font-weight: 600; fill: {c["label"]}; }}
      .line         {{ fill: none; stroke-width: 7.5; stroke-linecap: round; stroke-linejoin: round; }}
      .flow-overlay {{ fill: none; stroke: {c["flow_streak"]}; stroke-opacity: {c["flow_streak_opacity"]}; stroke-width: 2.6; stroke-linecap: round; stroke-linejoin: round; stroke-dasharray: 10 38; }}
      .flow-fast    {{ animation: metro-flow 1.4s linear infinite; }}
      .flow-med     {{ animation: metro-flow 1.8s linear infinite; }}
      .flow-slow    {{ animation: metro-flow 2.3s linear infinite; }}
      .line-dash    {{ fill: none; stroke-width: 3.2; stroke-linecap: round; stroke-linejoin: round; stroke-dasharray: 7 6; opacity: 0.78; animation: dash-flow 1.6s linear infinite; }}
      .line-dash-s  {{ fill: none; stroke-width: 3.2; stroke-linecap: round; stroke-linejoin: round; stroke-dasharray: 7 6; opacity: 0.78; }}
      @keyframes metro-flow {{
        from {{ stroke-dashoffset: 48; }}
        to   {{ stroke-dashoffset: 0; }}
      }}
      @keyframes dash-flow {{
        from {{ stroke-dashoffset: 26; }}
        to   {{ stroke-dashoffset: 0; }}
      }}
      @media (prefers-reduced-motion: reduce) {{
        .flow-overlay, .line-dash {{ animation: none; }}
      }}
    </style>
  </defs>

  <!-- Background -->
  <rect width="{w}" height="{h}" rx="18" fill="{c["bg"]}"/>

  <!-- Header -->
  <text x="36" y="44" class="title">mtinti/tryprnaseq</text>
  <text x="36" y="66" class="subtitle">Kinetoplastid &amp; intronless-genome RNA-seq workflow · Nextflow DSL2 + nf-core/modules · Genomic Bowtie2, Nanopore minimap2, dual all/unique quantification</text>

  <!-- Stage Columns -->
  <g>
    <rect x="36"   y="88" width="328" height="614" rx="12" fill="{c["band_a"]}" stroke="{c["band_border"]}" stroke-width="1"/>
    <rect x="376"  y="88" width="340" height="614" rx="12" fill="{c["band_b"]}" stroke="{c["band_border"]}" stroke-width="1"/>
    <rect x="728"  y="88" width="212" height="614" rx="12" fill="{c["band_a"]}" stroke="{c["band_border"]}" stroke-width="1"/>
    <rect x="952"  y="88" width="328" height="614" rx="12" fill="{c["band_b"]}" stroke="{c["band_border"]}" stroke-width="1"/>
    <rect x="1292" y="88" width="212" height="614" rx="12" fill="{c["band_a"]}" stroke="{c["band_border"]}" stroke-width="1"/>

    <text x="200"  y="112" text-anchor="middle" class="stage">1. INPUT &amp; REFERENCE PREP</text>
    <text x="546"  y="112" text-anchor="middle" class="stage">2. QC, ALIGNMENT &amp; MERGE</text>
    <text x="834"  y="112" text-anchor="middle" class="stage">3. DEDUP &amp; INDEX</text>
    <text x="1116" y="112" text-anchor="middle" class="stage">4. QUANT, COVERAGE &amp; QC</text>
    <text x="1398" y="112" text-anchor="middle" class="stage">5. OUTPUTS</text>
  </g>

  <!-- ====================================================================== -->
  <!-- METRO LINES (WITH ANIMATED FLOW STREAKS)                               -->
  <!-- ====================================================================== -->

  <!-- REFERENCE PREP LINE (Blue) along bottom y=640; feeds aligners & featureCounts -->
  {track(p_ref_main, c["reference"], "flow-slow")}
  <path class="line-dash" stroke="{c["reference"]}" d="{p_ref_bt2}"/>
  <path class="line-dash" stroke="{c["reference"]}" d="{p_ref_mm2}"/>
  <path class="line-dash" stroke="{c["reference"]}" d="{p_ref_gtf}"/>

  <!-- MULTIQC METRICS COLLECTOR (Cyan dashed overhead rail y=136 -> right gutter x=1276) -->
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_rail}"/>
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_bt2}"/>
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_picard}"/>
  <path class="line-dash" stroke="{c["qc"]}" d="{p_mqc_fc}"/>

  <!-- SRA LINE (Amber) y=178 -> merges cleanly into Illumina (y=248) -->
  {track(p_sra, c["sra"], "flow-fast")}

  <!-- ILLUMINA PE/SE LINE (Green) y=248 -> merge -> Picard -> Index -->
  {track(p_illumina, c["illumina"], "flow-med")}

  <!-- NANOPORE ONT LINE (Purple) y=470 -> merge -> bypass Picard -> Index -->
  {track(p_nanopore, c["nanopore"], "flow-med")}

  <!-- QUANTIFICATION & COVERAGE LINE (Rose) from Index (904, 344) -->
  {track(p_fc_all, c["quant"], "flow-med")}
  {track(p_fc_uniq_draw, c["quant"], "flow-med")}
  {track(p_bw_all, c["quant"], "flow-med")}
  {track(p_bw_uniq_draw, c["quant"], "flow-med")}

  <!-- QC & ARCHIVAL LINE (Cyan) from Index (904, 366) -->
  {track(p_archive, c["qc"], "flow-med")}
  {track(p_qc_draw, c["qc"], "flow-med")}

  <!-- ====================================================================== -->
  <!-- ANIMATED DATA PACKETS (SMIL animateMotion, pure SVG, zero JS)          -->
  <!-- ====================================================================== -->
  <g>
{packets}
  </g>

  <!-- ====================================================================== -->
  <!-- STATIONS (rendered above tracks & packets for crisp readability)       -->
  <!-- ====================================================================== -->
  <g>
    <!-- Stage 1: Inputs & Reference Prep -->
    {station(96,  178, c["sra"],       "SRA Accessions",  "SRR / ERR / DRR",      "above")}
    {station(206, 178, c["sra"],       "prefetch",        "vdb-validate",         "above")}
    {station(302, 178, c["sra"],       "fasterq-dump",    "+ pigz",               "above")}

    {station(96,  248, c["illumina"],  "Illumina FASTQ",  "Local / HTTPS / FTP",  "below")}
    {station(238, 248, c["illumina"],  "CHECK_MD5",       "optional",             "below")}

    {station(96,  470, c["nanopore"],  "Nanopore FASTQ",  "Long reads (ONT)",     "below")}
    {station(238, 470, c["nanopore"],  "CHECK_MD5",       "optional",             "below")}

    {station(96,  640, c["reference"], "FASTA + GTF/GFF3",".fa/.gz & .gtf/.gff3", "below")}
    {station(214, 640, c["reference"], "gunzip + gffread","auto .gz & GFF3->GTF", "below")}
    {station(330, 640, c["reference"], "VALIDATE_GTF",    "fail-fast check",      "below")}
    {station(440, 640, c["reference"], "faidx + bt2-build","or --bowtie2_index",  "below")}

    <!-- Stage 2: Trimming, Alignment & Merge -->
    {station(432, 248, c["illumina"],  "fastp",           "QC & trimming",        "below")}
    {station(566, 248, c["illumina"],  "Bowtie2",         "genomic align + @RG",  "below")}
    {station(566, 470, c["nanopore"],  "minimap2",        "-x map-ont + @RG",     "below")}
    {interchange(666, 344, 366,        "samtools merge",  "multi-lane run_tag",   "above")}

    <!-- Stage 3: Dedup & Index -->
    {station(804, 294, c["illumina"],  "Picard MarkDup",  "mark / optional rm",   "above")}
    {interchange(904, 344, 366,        "samtools index",  "sample BAM + BAI",     "below")}

    <!-- Stage 4: Parallel Quantification, Coverage, QC & Archival -->
    {station(1044, 194, c["quant"],    "featureCounts (all)",    "-M -O / -L --primary", "above")}
    {station(1044, 260, c["quant"],    "featureCounts (unique)", "-Q MAPQ (10 / 60)",    "below")}
    {station(1204, 194, c["quant"],    "Matrix + TPM",           "counts / TPM / RPKM",  "above")}

    {station(1070, 344, c["quant"],    "bamCoverage (all)",      "RPKM / CPM bigWig",    "below")}
    {station(1070, 416, c["quant"],    "bamCoverage (unique)",   "--minMappingQuality",  "below")}

    {station(1044, 496, c["qc"],       "PUBLISH_BAM",            "opt. --save_bam",      "below")}
    {station(1176, 496, c["qc"],       "CRAM_ARCHIVE",           "verified --write_cram","below")}

    {station(1044, 568, c["qc"],       "samtools flagstat",      "alignment metrics",    "below")}
    {station(1176, 568, c["qc"],       "samtools stats",         "insert & error QC",    "below")}

    <!-- Stage 5: Final Outputs -->
    {output_badge(1306, 194, "Counts / TPM / RPKM", "all & unique matrices",  c["quant"])}
    {output_badge(1306, 344, "BigWig Tracks",       "all & unique coverage",  c["quant"])}
    {output_badge(1306, 496, "BAM / Verified CRAM", "checksum + flagstat OK", c["qc"])}
    {output_badge(1306, 568, "MultiQC Report",      "+ software versions",    c["qc"])}
  </g>

  <!-- ====================================================================== -->
  <!-- LEGEND BAR                                                             -->
  <!-- ====================================================================== -->
  <g transform="translate(36, 720)">
    <rect width="1468" height="52" rx="10" fill="{c["legend_bg"]}" stroke="{c["legend_border"]}" stroke-width="1"/>
    <line x1="24"  y1="26" x2="58"  y2="26" class="line" stroke="{c["illumina"]}"/>
    <text x="68"   y="30" class="legend-txt">Illumina (PE / SE)</text>

    <line x1="216" y1="26" x2="250" y2="26" class="line" stroke="{c["nanopore"]}"/>
    <text x="260"  y="30" class="legend-txt">Nanopore (ONT)</text>

    <line x1="406" y1="26" x2="440" y2="26" class="line" stroke="{c["sra"]}"/>
    <text x="450"  y="30" class="legend-txt">NCBI SRA Download</text>

    <line x1="612" y1="26" x2="646" y2="26" class="line" stroke="{c["reference"]}"/>
    <text x="656"  y="30" class="legend-txt">Reference Prep</text>

    <line x1="792" y1="26" x2="826" y2="26" class="line" stroke="{c["quant"]}"/>
    <text x="836"  y="30" class="legend-txt">Quantification &amp; BigWigs</text>

    <line x1="1032" y1="26" x2="1066" y2="26" class="line" stroke="{c["qc"]}"/>
    <text x="1076" y="30" class="legend-txt">QC, Archival &amp; MultiQC</text>

    <line x1="1266" y1="26" x2="1300" y2="26" class="line-dash-s" stroke="{c["qc"]}"/>
    <text x="1310" y="30" class="legend-txt">Metrics / Ref feed</text>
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
