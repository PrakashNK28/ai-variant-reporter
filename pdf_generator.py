# pdf_generator.py
# SpectralG — Clinical PDF Report Generator v2.2
# Style: MedGenome / CeGaT inspired
#
# v2.2 changes:
#   - GAP 10: NM_ RefSeq transcript ID shown in variant card
#   - GAP 11: rsID shown in variant card
#   - GAP 4+5: REVEL and CADD phred shown in variant card detail grid
#   - GAP 1: Common Benign variants shown in separate PDF section (never dropped)
#   - Summary box correctly counts all variants including common Benign ones

import io
import os
import re
from datetime import date
from pathlib import Path

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor, white, black
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_RIGHT, TA_JUSTIFY
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle,
    HRFlowable, KeepTogether, PageBreak
)
from reportlab.platypus.flowables import BalancedColumns
from reportlab.lib import colors

# ── COLOUR PALETTE ────────────────────────────────────────────────────────────
NAVY      = HexColor("#1F3864")
BLUE      = HexColor("#2E75B6")
TEAL      = HexColor("#1B7A8C")
LIGHTBLUE = HexColor("#D6E4F0")
LIGHTGRAY = HexColor("#F5F5F5")
MIDGRAY   = HexColor("#E0E0E0")
DARKGRAY  = HexColor("#595959")
RED       = HexColor("#C62828")
AMBER     = HexColor("#F9A825")
GREEN     = HexColor("#2E7D32")
LIGHTRED  = HexColor("#FFEBEE")
LIGHTAMB  = HexColor("#FFF8E1")
LIGHTGRN  = HexColor("#E8F5E9")

PAGE_W, PAGE_H = A4
MARGIN = 18 * mm

ACMG_COLOURS = {
    "Pathogenic":        (RED,                    HexColor("#FFEBEE")),
    "Likely Pathogenic": (HexColor("#E53935"),    HexColor("#FFF3E0")),
    "VUS":               (AMBER,                  HexColor("#FFF8E1")),
    "Likely Benign":     (HexColor("#43A047"),    HexColor("#E8F5E9")),
    "Benign":            (GREEN,                  HexColor("#E8F5E9")),
}
PRIORITY_COLOURS = {
    "HIGH":   RED,
    "MEDIUM": AMBER,
    "LOW":    GREEN,
}


# ── PARAGRAPH STYLES ──────────────────────────────────────────────────────────
def make_styles():
    return {
        "title": ParagraphStyle(
            "title", fontName="Helvetica-Bold", fontSize=20,
            textColor=NAVY, spaceAfter=4, alignment=TA_LEFT
        ),
        "section": ParagraphStyle(
            "section", fontName="Helvetica-Bold", fontSize=12,
            textColor=NAVY, spaceBefore=10, spaceAfter=4
        ),
        "body": ParagraphStyle(
            "body", fontName="Helvetica", fontSize=9,
            textColor=DARKGRAY, spaceAfter=3, leading=13, alignment=TA_JUSTIFY
        ),
        "small": ParagraphStyle(
            "small", fontName="Helvetica", fontSize=8,
            textColor=DARKGRAY, spaceAfter=2, leading=11
        ),
        "bold": ParagraphStyle(
            "bold", fontName="Helvetica-Bold", fontSize=9,
            textColor=DARKGRAY, spaceAfter=2
        ),
        "label": ParagraphStyle(
            "label", fontName="Helvetica-Bold", fontSize=8,
            textColor=NAVY, spaceAfter=1
        ),
        "value": ParagraphStyle(
            "value", fontName="Helvetica", fontSize=9,
            textColor=DARKGRAY, spaceAfter=2
        ),
        "center": ParagraphStyle(
            "center", fontName="Helvetica", fontSize=9,
            textColor=DARKGRAY, alignment=TA_CENTER
        ),
        "disclaimer": ParagraphStyle(
            "disclaimer", fontName="Helvetica", fontSize=7.5,
            textColor=DARKGRAY, spaceAfter=2, leading=11, alignment=TA_JUSTIFY
        ),
    }


# ── HELPERS ───────────────────────────────────────────────────────────────────
def hline(color=MIDGRAY, thickness=0.5):
    return HRFlowable(width="100%", thickness=thickness,
                      color=color, spaceAfter=4, spaceBefore=4)


def section_header(text, styles):
    return [
        Paragraph(text, styles["section"]),
        HRFlowable(width="100%", thickness=1.5, color=BLUE,
                   spaceAfter=6, spaceBefore=0),
    ]


def fmt_af(gnomad_af):
    if gnomad_af is None:
        return "Not in gnomAD"
    if isinstance(gnomad_af, dict):
        sas = gnomad_af.get("south_asian")
        glb = gnomad_af.get("global")
        if sas is not None:
            return f"SAS: {sas:.6f} ({sas*100:.3f}%)"
        if glb is not None:
            return f"Global: {glb:.6f} ({glb*100:.3f}%)"
        return "Not in gnomAD"
    try:
        return f"{float(gnomad_af):.6f}"
    except Exception:
        return "Not in gnomAD"


# ── PAGE 1: HEADER ────────────────────────────────────────────────────────────
def build_header(patient_id, clinical_info, styles):
    today    = date.today().strftime("%d %B %Y")
    elements = []

    header_data = [[
        Paragraph("🧬 SpectralG", styles["title"]),
        Paragraph(
            f"<b>Clinical Variant Report</b><br/>"
            f"Sample ID: {patient_id}<br/>Date: {today}",
            styles["value"]
        ),
        Paragraph(
            f"<b>{clinical_info.get('report_type','Clinical WES')}</b><br/>"
            f"Framework: ACMG/AMP 2015 + 2023<br/>"
            f"PP5 not applied | REVEL-primary PP3",
            ParagraphStyle("right", fontName="Helvetica", fontSize=8,
                           textColor=DARKGRAY, alignment=TA_RIGHT)
        ),
    ]]
    ht = Table(header_data,
               colWidths=[(PAGE_W-2*MARGIN)*f for f in [0.35,0.38,0.27]])
    ht.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,-1),LIGHTBLUE),
        ("TOPPADDING",(0,0),(-1,-1),8),("BOTTOMPADDING",(0,0),(-1,-1),8),
        ("LEFTPADDING",(0,0),(-1,-1),8),("RIGHTPADDING",(0,0),(-1,-1),8),
        ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
    ]))
    elements.append(ht)
    elements.append(Spacer(1,6*mm))

    info_data = [[
        Paragraph(f"<b>Patient:</b> {clinical_info.get('patient_name','[De-identified]')}", styles["small"]),
        Paragraph(f"<b>Age:</b> {clinical_info.get('age','Not provided')}", styles["small"]),
        Paragraph(f"<b>Sex:</b> {clinical_info.get('sex','Not provided')}", styles["small"]),
        Paragraph(f"<b>Indication:</b> {clinical_info.get('indication','Not provided')[:60]}", styles["small"]),
        Paragraph(f"<b>Referring:</b> {clinical_info.get('referring_clinician','Not provided')[:30]}", styles["small"]),
    ]]
    it = Table(info_data, colWidths=[(PAGE_W-2*MARGIN)/5]*5)
    it.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,-1),LIGHTGRAY),
        ("TOPPADDING",(0,0),(-1,-1),5),("BOTTOMPADDING",(0,0),(-1,-1),5),
        ("LEFTPADDING",(0,0),(-1,-1),6),("RIGHTPADDING",(0,0),(-1,-1),6),
        ("GRID",(0,0),(-1,-1),0.3,MIDGRAY),
        ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
    ]))
    elements.append(it)
    elements.append(Spacer(1,6*mm))
    return elements


# ── PAGE 1: SUMMARY BOX ───────────────────────────────────────────────────────
def build_summary_box(variants, clinical_info, styles):
    """
    v2.2: variants = ALL variants (rare + common combined).
    Summary correctly reflects total including Benign common variants.
    """
    elements = []
    elements += section_header("SUMMARY", styles)

    high_p  = [v for v in variants if v.get("priority") == "HIGH"]
    path_v  = [v for v in variants if v.get("acmg") in ("Pathogenic","Likely Pathogenic")]
    vus_v   = [v for v in variants if v.get("acmg") == "VUS"]
    benign_v= [v for v in variants if v.get("acmg") in ("Benign","Likely Benign")]
    common_v= [v for v in variants if v.get("filtered_common")]

    if path_v:
        key_finding = (f"{len(path_v)} Pathogenic/Likely Pathogenic variant(s) identified. "
                       f"Clinical review and correlation required.")
        box_color   = LIGHTRED
    elif high_p:
        key_finding = (f"{len(high_p)} HIGH priority variant(s) identified. "
                       f"Further investigation recommended.")
        box_color   = LIGHTAMB
    elif vus_v:
        key_finding = (f"{len(vus_v)} VUS identified. "
                       f"Annual reclassification review recommended.")
        box_color   = LIGHTAMB
    elif common_v:
        key_finding = (f"No rare variants identified. {len(common_v)} common variant(s) "
                       f"classified as Benign — these do not explain the clinical indication. "
                       f"Consider expanded panel or alternative diagnosis.")
        box_color   = LIGHTGRN
    else:
        key_finding = ("No Pathogenic or Likely Pathogenic variants identified. "
                       "Clinical correlation with presenting phenotype is essential.")
        box_color   = LIGHTGRN

    metrics = [
        ["Total Variants",  str(len(variants))],
        ["Pathogenic / LP", str(len(path_v))],
        ["VUS",             str(len(vus_v))],
        ["Benign / LB",     str(len(benign_v))],
        ["HIGH Priority",   str(len(high_p))],
    ]
    mt = Table([[Paragraph(f"<b>{m[0]}</b><br/>{m[1]}", styles["center"])
                 for m in metrics]],
               colWidths=[(PAGE_W-2*MARGIN)/5]*5)
    mt.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,-1),LIGHTBLUE),
        ("GRID",(0,0),(-1,-1),0.5,white),
        ("TOPPADDING",(0,0),(-1,-1),8),("BOTTOMPADDING",(0,0),(-1,-1),8),
        ("ALIGN",(0,0),(-1,-1),"CENTER"),("VALIGN",(0,0),(-1,-1),"MIDDLE"),
    ]))
    elements.append(mt)
    elements.append(Spacer(1,4*mm))

    elements.append(Table(
        [[Paragraph(f"<b>KEY FINDING:</b> {key_finding}", styles["body"])]],
        colWidths=[PAGE_W-2*MARGIN]
    ))
    elements.append(Spacer(1,4*mm))
    elements += build_classification_spectrum(variants, styles)
    elements.append(Spacer(1,4*mm))
    elements += section_header("ACTION POINTS", styles)

    if path_v:
        actions = [
            "1. Confirm Pathogenic/LP variants by Sanger sequencing before cascade family testing.",
            "2. Refer to relevant specialist — standard-of-care per guideline.",
            "3. Offer genetic counselling for inheritance and reproductive options.",
        ]
    elif high_p:
        actions = [
            "1. Parental testing recommended — de novo status may upgrade VUS classification.",
            "2. Annual reclassification review as ClinVar and gnomAD databases update.",
            "3. Do not make clinical management decisions based on VUS alone.",
        ]
    elif common_v and not vus_v and not path_v:
        actions = [
            "1. Variants identified are all common polymorphisms — they do not explain the clinical indication.",
            "2. Consider expanded gene panel (SLC26A4, OTOF, MYO7A for hearing loss; gene-specific VCEPs).",
            "3. GJB6 deletion screening recommended if GJB2 variants found as common alleles.",
        ]
    else:
        actions = [
            "1. VUS findings to be reviewed annually.",
            "2. Clinical correlation with presenting phenotype is essential.",
            "3. Store sample for future reclassification if new evidence emerges.",
        ]

    for action in actions:
        elements.append(Paragraph(action, styles["body"]))
    elements.append(Spacer(1,4*mm))
    return elements


# ── CLASSIFICATION SPECTRUM BAR ───────────────────────────────────────────────
def build_classification_spectrum(variants, styles):
    elements = []
    elements.append(Paragraph("<b>Classification Spectrum</b>", styles["label"]))
    elements.append(Spacer(1,2*mm))

    categories = [
        ("Pathogenic",        RED),
        ("Likely Pathogenic", HexColor("#E53935")),
        ("VUS",               AMBER),
        ("Likely Benign",     HexColor("#43A047")),
        ("Benign",            GREEN),
    ]
    acmg_counts = {}
    for v in variants:
        label = v.get("acmg","VUS")
        acmg_counts[label] = acmg_counts.get(label, 0) + 1

    bar_styles = [
        ("ALIGN",(0,0),(-1,-1),"CENTER"),
        ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
        ("TOPPADDING",(0,0),(-1,-1),4),
        ("BOTTOMPADDING",(0,0),(-1,-1),4),
        ("GRID",(0,0),(-1,-1),0.5,white),
    ]
    row = []
    for i,(label,color) in enumerate(categories):
        count      = acmg_counts.get(label, 0)
        is_present = count > 0
        bg  = color if is_present else HexColor("#E0E0E0")
        txt = f"<b>{label}</b><br/>{count if is_present else '—'}"
        row.append(Paragraph(
            txt,
            ParagraphStyle("bar", fontName="Helvetica", fontSize=8,
                           alignment=TA_CENTER,
                           textColor=white if is_present else HexColor("#9E9E9E"))
        ))
        bar_styles.append(("BACKGROUND",(i,0),(i,0),bg))

    bt = Table([row], colWidths=[(PAGE_W-2*MARGIN)/5]*5)
    bt.setStyle(TableStyle(bar_styles))
    elements.append(bt)
    elements.append(Spacer(1,2*mm))

    legend_parts = []
    for v in variants:
        gene  = v.get("gene","Unknown")
        hgvsp = v.get("hgvsp","") or ""
        acmg  = v.get("acmg","VUS")
        legend_parts.append(f"{gene} {hgvsp}→ {acmg}")
    if legend_parts:
        elements.append(Paragraph(" | ".join(legend_parts), styles["small"]))
    return elements


# ── PAGE 2: VARIANT INTERPRETATION CARDS ─────────────────────────────────────
def build_variant_cards(variants, styles):
    elements = []
    elements += section_header("VARIANT INTERPRETATIONS", styles)
    for i, v in enumerate(variants):
        elements += build_single_variant_card(v, i, styles)
        if i < len(variants) - 1:
            elements.append(Spacer(1,4*mm))
    return elements


def build_single_variant_card(v, index, styles):
    """
    v2.2 additions:
    - rsID shown in header (GAP 11)
    - NM_ transcript ID shown in detail grid (GAP 10)
    - REVEL + CADD row added to detail grid (GAP 4+5)
    - Common Benign variants flagged with amber note
    """
    elements  = []
    ann       = v.get("annotation", {})
    gene      = v.get("gene","Unknown")
    acmg      = v.get("acmg","VUS")
    conf      = v.get("confidence_level","Limited")
    prior     = v.get("priority","LOW")
    zygosity  = v.get("zygosity","Not provided")
    rsid      = v.get("id","") or v.get("rsid","")
    refseq_id = v.get("refseq_id","")
    revel     = v.get("revel")
    cadd      = v.get("cadd_phred")
    is_common = v.get("filtered_common", False)

    acmg_bg   = ACMG_COLOURS.get(acmg,(AMBER,LIGHTAMB))[1]
    acmg_fg   = ACMG_COLOURS.get(acmg,(AMBER,DARKGRAY))[0]
    prior_col = PRIORITY_COLOURS.get(prior, AMBER)

    # HGVS with transcript prefix if available
    hgvsc_raw = v.get("hgvsc","Not available")
    hgvsc_display = (f"{refseq_id}:{hgvsc_raw}"
                     if refseq_id and hgvsc_raw not in ("Not available","Not available (VEP missing)","Not available (VEP failed)")
                     else hgvsc_raw)

    # Card header — includes rsID
    rsid_display = f" | {rsid}" if rsid and rsid not in (".","",'None') else ""
    header_data = [[
        Paragraph(
            f"<b>Variant {index+1}: {gene}</b>  "
            f"chr{v.get('chrom','?')}:{v.get('pos','?')} "
            f"{v.get('ref','?')}>{v.get('alt','?')}"
            f"{rsid_display}"
            f"  <font size=8>({zygosity})</font>",
            ParagraphStyle("vh", fontName="Helvetica-Bold",
                           fontSize=10, textColor=white)
        ),
        Paragraph(f"<b>{acmg}</b>",
                  ParagraphStyle("vac", fontName="Helvetica-Bold",
                                 fontSize=10, textColor=white, alignment=TA_CENTER)),
        Paragraph(f"Priority: <b>{prior}</b>",
                  ParagraphStyle("vpr", fontName="Helvetica-Bold",
                                 fontSize=9, textColor=white, alignment=TA_RIGHT)),
    ]]
    ht = Table(header_data,
               colWidths=[(PAGE_W-2*MARGIN)*f for f in [0.55,0.25,0.20]])
    ht.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,-1),NAVY),
        ("BACKGROUND",(1,0),(1,0),acmg_fg),
        ("BACKGROUND",(2,0),(2,0),prior_col),
        ("TOPPADDING",(0,0),(-1,-1),6),("BOTTOMPADDING",(0,0),(-1,-1),6),
        ("LEFTPADDING",(0,0),(-1,-1),8),("RIGHTPADDING",(0,0),(-1,-1),8),
        ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
    ]))
    elements.append(ht)

    # Format REVEL and CADD for display (GAP 4+5)
    revel_display = (
        f"{revel:.3f} ({'≥0.644 PP3 range' if revel >= 0.644 else '≤0.290 BP4 range' if revel <= 0.290 else 'indeterminate'})"
        if revel is not None else "Not available"
    )
    cadd_display = (
        f"{cadd:.1f} ({'≥15 potentially del.' if cadd >= 15 else '<15 tolerated'})"
        if cadd is not None else "Not available"
    )

    # Detail grid — 7 rows including REVEL/CADD and Transcript
    details = [
        ["HGVS c.", hgvsc_display,
         "HGVS p.", v.get("hgvsp","Not available")],
        ["Zygosity", zygosity,
         "Consequence", ann.get("consequence","unknown")],
        ["VEP Impact", ann.get("impact","UNKNOWN"),
         "SIFT", str(ann.get("sift","N/A"))],
        ["PolyPhen-2", str(ann.get("polyphen","N/A")),
         "REVEL", revel_display],
        ["CADD phred", cadd_display,
         "gnomAD SAS", fmt_af(v.get("gnomad_af"))],
        ["ClinVar", v.get("clinvar","Unknown"),
         "Confidence", conf],
        ["Applied Criteria", ", ".join(v.get("acmg_evidence",[])) or "None",
         "", ""],
    ]

    detail_rows = []
    for row in details:
        detail_rows.append([
            Paragraph(f"<b>{row[0]}</b>", styles["label"]),
            Paragraph(str(row[1]), styles["value"]),
            Paragraph(f"<b>{row[2]}</b>", styles["label"]),
            Paragraph(str(row[3]), styles["value"]),
        ])

    detail_table_style = [
        ("BACKGROUND",(0,0),(-1,-1),acmg_bg),
        ("ROWBACKGROUNDS",(0,0),(-1,-1),[acmg_bg, white]),
        ("GRID",(0,0),(-1,-1),0.3,MIDGRAY),
        ("TOPPADDING",(0,0),(-1,-1),4),("BOTTOMPADDING",(0,0),(-1,-1),4),
        ("LEFTPADDING",(0,0),(-1,-1),6),("RIGHTPADDING",(0,0),(-1,-1),6),
        ("VALIGN",(0,0),(-1,-1),"TOP"),
    ]
    # Homozygous highlight (amber on Zygosity row = row index 1)
    if zygosity == "Homozygous":
        detail_table_style.append(("BACKGROUND",(0,1),(1,1), LIGHTAMB))
        detail_table_style.append(("TEXTCOLOR",(1,1),(1,1), HexColor("#B26A00")))
    # Common variant highlight on gnomAD SAS row (row index 4)
    if is_common:
        detail_table_style.append(("BACKGROUND",(2,4),(3,4), LIGHTGRN))

    dt = Table(detail_rows,
               colWidths=[(PAGE_W-2*MARGIN)*f for f in [0.18,0.32,0.18,0.32]])
    dt.setStyle(TableStyle(detail_table_style))
    elements.append(dt)

    # PP5 note + common variant note
    notes = [
        "<b>Note on PP5:</b> PP5 not applied per ACMG 2023 (Biesecker & Harrison). "
        "ClinVar data documented for reference only. "
        "<b>PP3:</b> REVEL-primary (Pejaver et al. 2022 — ≥0.644 Supporting, ≥0.773 Moderate, ≥0.932 Strong)."
    ]
    if is_common:
        notes.append(
            "<b>⚪ Common variant:</b> gnomAD AF > 1% — classified as Benign/Likely Benign. "
            "This variant does NOT explain the clinical indication. "
            "Included in report for complete transparency — never silently dropped (SpectralG v2.2)."
        )
    note_row = Table(
        [[Paragraph(" | ".join(notes), styles["small"])]],
        colWidths=[PAGE_W-2*MARGIN]
    )
    note_row.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,-1), LIGHTBLUE if not is_common else LIGHTGRN),
        ("TOPPADDING",(0,0),(-1,-1),3),
        ("BOTTOMPADDING",(0,0),(-1,-1),3),
        ("LEFTPADDING",(0,0),(-1,-1),6),
    ]))
    elements.append(note_row)
    return elements


# ── PAGE 3: ACMG CRITERIA TABLE ───────────────────────────────────────────────
def build_acmg_table(variants, styles):
    """Show ACMG table for top 2 rare variants (or all if all are common)."""
    elements = []
    elements.append(PageBreak())
    elements += section_header("ACMG/AMP 2015 EVIDENCE TABLE", styles)

    # Prefer rare/clinical variants; fall back to common if none
    rare    = [v for v in variants if not v.get("filtered_common")]
    to_show = (rare[:2] if rare else variants[:2])

    for v in to_show:
        gene = v.get("gene","Unknown")
        acmg = v.get("acmg","VUS")
        ct   = v.get("acmg_criteria_table",[])
        if not ct:
            continue

        revel_label = f"{v['revel']:.3f}" if v.get("revel") is not None else "N/A"
        elements.append(Paragraph(
            f"<b>{gene}</b> — {v.get('hgvsc','N/A')} | "
            f"<b>Classification: {acmg}</b> | "
            f"Confidence: {v.get('confidence_level','N/A')} | "
            f"REVEL: {revel_label}",
            styles["bold"]
        ))
        elements.append(Spacer(1,2*mm))

        tbl_data = [[
            Paragraph("<b>Criterion</b>", styles["label"]),
            Paragraph("<b>Weight</b>",    styles["label"]),
            Paragraph("<b>Applied</b>",   styles["label"]),
            Paragraph("<b>Evidence</b>",  styles["label"]),
        ]]
        tbl_styles = [
            ("BACKGROUND",(0,0),(-1,0),NAVY),
            ("TEXTCOLOR",(0,0),(-1,0),white),
            ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),
            ("FONTSIZE",(0,0),(-1,-1),7.5),
            ("GRID",(0,0),(-1,-1),0.3,MIDGRAY),
            ("TOPPADDING",(0,0),(-1,-1),3),("BOTTOMPADDING",(0,0),(-1,-1),3),
            ("LEFTPADDING",(0,0),(-1,-1),4),("RIGHTPADDING",(0,0),(-1,-1),4),
            ("VALIGN",(0,0),(-1,-1),"TOP"),
        ]
        for row_idx, c in enumerate(ct):
            applied  = c.get("applied",False)
            code     = c.get("code","")
            weight   = c.get("weight","")
            evid     = c.get("evidence","")
            evid_trunc = evid[:130] + "..." if len(evid) > 130 else evid
            applied_str = "✓ YES" if applied else "No"
            row_bg = LIGHTGRN if applied else (LIGHTRED if code in {"PP5","BP6"} else white)
            tbl_data.append([
                Paragraph(f"<b>{code}</b>", styles["small"]),
                Paragraph(weight, styles["small"]),
                Paragraph(
                    f"<b>{applied_str}</b>",
                    ParagraphStyle("ap", fontName="Helvetica-Bold", fontSize=7.5,
                                   textColor=GREEN if applied else DARKGRAY)
                ),
                Paragraph(evid_trunc, styles["small"]),
            ])
            if applied or code in {"PP5","BP6"}:
                tbl_styles.append(("BACKGROUND",(0,row_idx+1),(-1,row_idx+1),row_bg))

        ct_table = Table(tbl_data,
                         colWidths=[(PAGE_W-2*MARGIN)*f for f in [0.08,0.22,0.08,0.62]])
        ct_table.setStyle(TableStyle(tbl_styles))
        elements.append(ct_table)
        elements.append(Spacer(1,6*mm))

    return elements


# ── PAGE 4: EVIDENCE PANEL ────────────────────────────────────────────────────
def build_evidence_panel_page(variants, styles):
    elements = []
    elements += section_header("EVIDENCE PANEL", styles)

    rare    = [v for v in variants if not v.get("filtered_common")]
    to_show = (rare[:2] if rare else variants[:2])

    for v in to_show:
        panel = v.get("evidence_panel",{})
        gene  = v.get("gene","Unknown")
        if not panel:
            continue

        elements.append(Paragraph(
            f"<b>{gene}</b> — {v.get('hgvsc','N/A')} | "
            f"Classification: {v.get('acmg','VUS')}",
            styles["bold"]
        ))
        elements.append(Spacer(1,2*mm))

        panel_rows = []
        for label, content in panel.items():
            panel_rows.append([
                Paragraph(f"<b>{label}</b>", styles["label"]),
                Paragraph(str(content)[:350], styles["small"]),
            ])

        pt = Table(panel_rows,
                   colWidths=[(PAGE_W-2*MARGIN)*f for f in [0.22,0.78]])
        pt.setStyle(TableStyle([
            ("ROWBACKGROUNDS",(0,0),(-1,-1),[LIGHTGRAY, white]),
            ("GRID",(0,0),(-1,-1),0.3,MIDGRAY),
            ("TOPPADDING",(0,0),(-1,-1),4),("BOTTOMPADDING",(0,0),(-1,-1),4),
            ("LEFTPADDING",(0,0),(-1,-1),6),("RIGHTPADDING",(0,0),(-1,-1),6),
            ("VALIGN",(0,0),(-1,-1),"TOP"),
            ("BACKGROUND",(0,0),(0,-1),LIGHTBLUE),
        ]))
        elements.append(pt)
        elements.append(Spacer(1,6*mm))

    # Common Benign section in evidence panel (GAP 1)
    common = [v for v in variants if v.get("filtered_common")]
    if common:
        elements += section_header("COMMON VARIANTS — CLASSIFIED AS BENIGN", styles)
        elements.append(Paragraph(
            "The following variants were identified in this sample but are common "
            "in the South Asian population (gnomAD AF > 1%). They are classified as "
            "Benign or Likely Benign and do NOT explain the clinical indication. "
            "They are included here for complete clinical transparency — "
            "SpectralG v2.2 never silently drops variants from the report.",
            styles["body"]
        ))
        elements.append(Spacer(1,3*mm))

        common_rows = [[
            Paragraph("<b>Gene</b>",              styles["label"]),
            Paragraph("<b>HGVS c.</b>",           styles["label"]),
            Paragraph("<b>HGVS p.</b>",           styles["label"]),
            Paragraph("<b>gnomAD SAS</b>",        styles["label"]),
            Paragraph("<b>Classification</b>",    styles["label"]),
            Paragraph("<b>Applied Criteria</b>",  styles["label"]),
        ]]
        for v in common:
            common_rows.append([
                Paragraph(v.get("gene","Unknown"), styles["small"]),
                Paragraph(v.get("hgvsc","N/A"), styles["small"]),
                Paragraph(v.get("hgvsp","N/A"), styles["small"]),
                Paragraph(fmt_af(v.get("gnomad_af")), styles["small"]),
                Paragraph(f"<b>{v.get('acmg','Benign')}</b>", styles["small"]),
                Paragraph(", ".join(v.get("acmg_evidence",[])) or "None", styles["small"]),
            ])

        com_table = Table(
            common_rows,
            colWidths=[(PAGE_W-2*MARGIN)*f for f in [0.12,0.22,0.18,0.18,0.14,0.16]]
        )
        com_table.setStyle(TableStyle([
            ("BACKGROUND",(0,0),(-1,0),NAVY),
            ("TEXTCOLOR",(0,0),(-1,0),white),
            ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),
            ("ROWBACKGROUNDS",(0,1),(-1,-1),[LIGHTGRN, white]),
            ("GRID",(0,0),(-1,-1),0.3,MIDGRAY),
            ("FONTSIZE",(0,0),(-1,-1),7.5),
            ("TOPPADDING",(0,0),(-1,-1),3),("BOTTOMPADDING",(0,0),(-1,-1),3),
            ("LEFTPADDING",(0,0),(-1,-1),4),("RIGHTPADDING",(0,0),(-1,-1),4),
            ("VALIGN",(0,0),(-1,-1),"TOP"),
        ]))
        elements.append(com_table)
        elements.append(Spacer(1,4*mm))

    return elements


# ── PAGE 5: RECOMMENDATIONS + METHODS ────────────────────────────────────────
def build_recommendations_methods(variants, clinical_info, report_text, styles):
    elements = []
    elements.append(PageBreak())
    elements += section_header("CLINICAL RECOMMENDATIONS", styles)

    path_v  = [v for v in variants if v.get("acmg") in ("Pathogenic","Likely Pathogenic")]
    high_p  = [v for v in variants if v.get("priority") == "HIGH"]
    common_v= [v for v in variants if v.get("filtered_common")]
    rare_v  = [v for v in variants if not v.get("filtered_common")]

    if path_v:
        recs = [
            "• Confirm Pathogenic/LP variants by Sanger sequencing prior to cascade family testing.",
            "• Refer to relevant specialist for disease-specific management — "
            "standard-of-care per guideline, to be implemented by the treating team.",
            "• Offer genetic counselling to discuss inheritance, recurrence risk, "
            "and reproductive options.",
            "• Store sample for future reclassification as evidence evolves.",
        ]
    elif high_p:
        recs = [
            "• Parental testing recommended — de novo confirmation (PS2) would strengthen classification.",
            "• Annual reclassification review recommended as ClinVar and gnomAD update.",
            "• Do NOT make clinical management decisions based on VUS classification alone.",
            "• Consider functional studies (PS3) for HIGH priority VUS variants.",
        ]
    elif common_v and not rare_v:
        recs = [
            "• All identified variants are common polymorphisms in the South Asian population "
            "— they are classified as Benign and do NOT explain the clinical indication.",
            "• Clinical diagnosis cannot be explained by the variants analysed in this report.",
            "• Consider expanded gene panel or alternative molecular diagnosis.",
            "• Refer to appropriate specialist based on clinical phenotype.",
        ]
    else:
        recs = [
            "• VUS findings to be re-evaluated annually.",
            "• Clinical correlation with presenting phenotype is essential.",
            "• Negative or Benign result does not exclude a genetic diagnosis — "
            "consider panel expansion or WGS if clinical suspicion remains.",
        ]

    for rec in recs:
        elements.append(Paragraph(rec, styles["body"]))
    elements.append(Spacer(1,4*mm))

    # G-P correlation
    elements += section_header("GENOTYPE-PHENOTYPE CORRELATION", styles)
    gp_status = clinical_info.get("genotype_phenotype_correlation","Not assessed")
    elements.append(Paragraph(f"<b>Status:</b> {gp_status}", styles["bold"]))
    elements.append(Paragraph(
        clinical_info.get("gp_narrative",
            "Not assessed — clinical features were not provided. "
            "The ordering clinician should assess whether identified variants "
            "are consistent with the clinical presentation."),
        styles["body"]
    ))
    elements.append(Spacer(1,4*mm))

    # Methods
    elements += section_header("METHODS NOTE", styles)
    today = date.today().strftime("%d %B %Y")
    methods_text = (
        f"Variant annotation: Ensembl VEP REST API, release 115, GRCh38/hg38, "
        f"MANE Select transcript preferred (mane=1, refseq=1 parameters). "
        f"Gene identification fallback: Ensembl Overlap API. "
        f"Population frequencies: gnomAD v4.1 — South Asian (SAS) subpopulation "
        f"prioritised for Indian patients. SAS homozygote count extracted for BS2 criterion. "
        f"Computational scores: REVEL and CADD phred fetched from MyVariant.info (hg38). "
        f"PP3 REVEL-primary: ≥0.644 Supporting, ≥0.773 Moderate, ≥0.932 Strong (Pejaver et al. 2022, AJHG). "
        f"Classification framework: ACMG/AMP 2015 (Richards et al., Genet Med 2015) + "
        f"2023 updates (Biesecker & Harrison) + ACGS Best Practice Guidelines v4.1 (2024). "
        f"PP5 not applied per ACMG 2023 guidance. "
        f"Common variants (AF > 1%): classified as Benign/Likely Benign and included in report "
        f"— never silently dropped (SpectralG v2.2). "
        f"ClinVar lookup: rsID-primary, chrpos38 fallback, chrpos37 legacy fallback. "
        f"Database access date: {today}. SpectralG version: v2.2."
    )
    elements.append(Paragraph(methods_text, styles["body"]))

    # AI report summary
    if report_text and len(report_text) > 100:
        elements.append(Spacer(1,4*mm))
        elements += section_header("AI INTERPRETATION SUMMARY", styles)
        elements.append(Paragraph(
            "<i>Generated by Claude AI (Anthropic) at temperature=0.1. "
            "Requires clinical geneticist review before use.</i>",
            styles["small"]
        ))
        elements.append(Spacer(1,2*mm))
        preview = report_text[:1200]
        preview = re.sub(r'\|[^\n]+\|', '', preview)
        preview = re.sub(r'[-]{3,}',    '', preview)
        preview = re.sub(r'#{1,3}\s+',  '', preview)
        preview = re.sub(r'\*\*(.+?)\*\*', r'\1', preview)
        preview = re.sub(r'\*(.+?)\*',     r'\1', preview)
        preview = re.sub(r'`(.+?)`',       r'\1', preview)
        preview = re.sub(r'\n{3,}', '\n\n', preview)
        preview = preview.strip()
        for para_text in preview.split('\n\n'):
            para_text = para_text.strip()
            if para_text and len(para_text) > 5:
                elements.append(Paragraph(para_text, styles["body"]))

    return elements


# ── PAGE 6: DISCLAIMER + SIGNATURE ────────────────────────────────────────────
def build_disclaimer_signature(patient_id, styles):
    elements = []
    elements.append(PageBreak())
    elements += section_header("DISCLAIMER", styles)

    disclaimer = (
        "This report was generated by SpectralG v2.2 (Prakash NK, MSc Human Genetics, "
        "Hyderabad, India), an AI-assisted research and workflow support tool. "
        "This report does NOT constitute a clinical diagnostic test result, medical "
        "diagnosis, or clinical advice. All findings require review and validation "
        "by a qualified clinical geneticist before any clinical use. "
        "Variant classifications may change as evidence accumulates — VUS findings "
        "should be re-evaluated annually. PP5 has not been applied per ACMG 2023 "
        "(Biesecker & Harrison, Genetics in Medicine 2023). "
        "gnomAD South Asian (SAS) subpopulation frequency was used as the primary "
        "allele frequency reference for Indian patients. "
        "REVEL scores fetched from MyVariant.info — PP3 applied at supporting strength "
        "per Pejaver et al. 2022 (AJHG). "
        "Common variants (gnomAD AF > 1%) are classified as Benign/Likely Benign and "
        "included in this report for clinical transparency — they are never silently dropped."
    )
    elements.append(Paragraph(disclaimer, styles["disclaimer"]))
    elements.append(Spacer(1,8*mm))

    elements += section_header("PREPARED BY", styles)
    today = date.today().strftime("%d %B %Y")

    sig_data = [[
        Paragraph(
            "<b>Prakash NK</b><br/>"
            "MSc Human Genetics<br/>"
            "Sri Ramachandra University, Chennai<br/>"
            "SpectralG | Hyderabad, India",
            styles["body"]
        ),
        Paragraph(
            "<b>ORCID:</b> 0009-0003-9055-9595<br/>"
            "<b>GitHub:</b> github.com/PrakashNK28<br/>"
            f"<b>Report date:</b> {today}<br/>"
            f"<b>Report ID:</b> {patient_id}<br/>"
            f"<b>SpectralG version:</b> v2.2",
            styles["body"]
        ),
        Paragraph(
            "<b>Classification Framework</b><br/>"
            "ACMG/AMP 2015 + 2023<br/>"
            "ACGS Best Practice v4.1<br/>"
            "PP5 not applied (ACMG 2023)<br/>"
            "REVEL PP3 (Pejaver et al. 2022)",
            styles["body"]
        ),
    ]]
    st = Table(sig_data, colWidths=[(PAGE_W-2*MARGIN)/3]*3)
    st.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,-1),LIGHTGRAY),
        ("GRID",(0,0),(-1,-1),0.5,MIDGRAY),
        ("TOPPADDING",(0,0),(-1,-1),10),("BOTTOMPADDING",(0,0),(-1,-1),10),
        ("LEFTPADDING",(0,0),(-1,-1),10),("RIGHTPADDING",(0,0),(-1,-1),10),
        ("VALIGN",(0,0),(-1,-1),"TOP"),
    ]))
    elements.append(st)
    elements.append(Spacer(1,4*mm))

    wpv_data = [[
        Paragraph("<b>Written by</b><br/>Prakash NK<br/>MSc Human Genetics", styles["center"]),
        Paragraph("<b>Reviewed by</b><br/>Prakash NK<br/>SpectralG", styles["center"]),
        Paragraph(f"<b>Date</b><br/>{today}<br/>SpectralG v2.2", styles["center"]),
    ]]
    wt = Table(wpv_data, colWidths=[(PAGE_W-2*MARGIN)/3]*3)
    wt.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,-1),LIGHTBLUE),
        ("GRID",(0,0),(-1,-1),1,BLUE),
        ("TOPPADDING",(0,0),(-1,-1),8),("BOTTOMPADDING",(0,0),(-1,-1),8),
        ("ALIGN",(0,0),(-1,-1),"CENTER"),("VALIGN",(0,0),(-1,-1),"MIDDLE"),
    ]))
    elements.append(wt)
    elements.append(Spacer(1,4*mm))

    elements.append(Paragraph(
        "SpectralG v2.2 | Ensembl VEP · ACMG/AMP 2015+2023 · "
        "Anthropic Claude · gnomAD SAS · MyVariant.info (REVEL+CADD) | "
        "github.com/PrakashNK28/ai-variant-reporter",
        ParagraphStyle("footer", fontName="Helvetica", fontSize=7,
                       textColor=HexColor("#9E9E9E"), alignment=TA_CENTER)
    ))
    return elements


# ── PAGE NUMBER CANVAS ────────────────────────────────────────────────────────
def add_page_number(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 7)
    canvas.setFillColor(DARKGRAY)
    canvas.drawString(
        MARGIN, 10*mm,
        f"SpectralG Clinical Variant Report v2.2  |  "
        f"Confidential — For clinical use only with qualified geneticist review  |  "
        f"Page {doc.page}"
    )
    canvas.setStrokeColor(BLUE)
    canvas.setLineWidth(0.5)
    canvas.line(MARGIN, 14*mm, PAGE_W-MARGIN, 14*mm)
    canvas.restoreState()


# ── MAIN PDF GENERATOR ────────────────────────────────────────────────────────
def generate_pdf_download(variants, clinical_info, report_text="",
                           patient_id="SAMPLE_001"):
    """
    Generate complete clinical PDF report.
    v2.2: variants should be ALL variants (rare + common combined).
    Common Benign variants appear in their own section — never omitted.

    Returns (pdf_bytes, filename) tuple for Streamlit download button.
    """
    if clinical_info is None:
        clinical_info = {}

    buffer   = io.BytesIO()
    styles   = make_styles()
    filename = f"{patient_id}_SpectralG_clinical_report.pdf"

    doc = SimpleDocTemplate(
        buffer,
        pagesize=A4,
        leftMargin=MARGIN, rightMargin=MARGIN,
        topMargin=20*mm, bottomMargin=20*mm,
        title=f"SpectralG Clinical Report v2.2 — {patient_id}",
        author="SpectralG | Prakash NK | github.com/PrakashNK28",
        subject="Clinical Variant Interpretation Report",
    )

    story = []
    story += build_header(patient_id, clinical_info, styles)
    story += build_summary_box(variants, clinical_info, styles)
    story.append(PageBreak())
    story += build_variant_cards(variants, styles)
    story += build_acmg_table(variants, styles)
    story += build_evidence_panel_page(variants, styles)
    story += build_recommendations_methods(variants, clinical_info, report_text, styles)
    story += build_disclaimer_signature(patient_id, styles)

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)

    pdf_bytes = buffer.getvalue()
    buffer.close()
    print(f"✅ PDF generated: {filename} ({len(pdf_bytes):,} bytes)")
    return pdf_bytes, filename
