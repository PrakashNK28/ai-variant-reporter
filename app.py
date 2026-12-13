# app.py
# SpectralG — AI-Powered Clinical Variant Interpretation
# Version 2.2 — Universal input + Full ACMG engine + Clinical PDF output
#
# v2.2 changes:
#   - Pipeline now handles common variants correctly (GAP 1)
#     filter_rare_variants() returns (rare, common) — both shown in report
#   - Common variants displayed in "Benign / Common Variants" section
#   - Summary dashboard includes common variant count
#   - JSON download includes both rare and common variants
#   - rsID and transcript ID columns added to variant table (GAP 10, 11)

import streamlit as st
import json
import pandas as pd
import os
from datetime import date

# ── IMPORTS ───────────────────────────────────────────────────────────────────
from parser import parse_vcf

APP_MAX_VARIANTS = 50  # cap for live web annotation; the CLI pipeline has no cap
from annotator import (annotate_all, filter_rare_variants,
                       rank_variants, apply_acmg_classification)
from report_generator import generate_report, generate_word_report
from input_handler import (
    parse_plain_text, parse_pdf_report, parse_csv_excel,
    lookup_rsid, parse_clinical_info
)

try:
    from pdf_generator import generate_pdf_download
    PDF_AVAILABLE = True
except ImportError:
    PDF_AVAILABLE = False

# ── CONFIG ────────────────────────────────────────────────────────────────────
MAX_VARIANTS = 10

st.set_page_config(
    page_title="SpectralG",
    page_icon="🧬",
    layout="wide"
)

# ── TITLE ─────────────────────────────────────────────────────────────────────
st.title("🧬 SpectralG")
st.markdown(
    "**AI-powered clinical variant interpretation** — "
    "from any input to clinical report in minutes.\n\n"
    "*Ensembl VEP · ACMG/AMP 2015 + 2023 · Claude AI · gnomAD SAS · "
    "REVEL via MyVariant.info*"
)
st.caption(
    "Research tool — requires review by a qualified clinical geneticist "
    "before clinical use | v2.2"
)
st.divider()

# ── SIDEBAR ───────────────────────────────────────────────────────────────────
with st.sidebar:
    st.header("🔑 Claude API Key")
    user_api_key = st.text_input(
        "Enter your Claude API key",
        type="password",
        placeholder="sk-ant-api03-...",
        help="Get a key at console.anthropic.com"
    )
    if user_api_key:
        os.environ["ANTHROPIC_API_KEY"] = user_api_key
        st.success("✅ API key loaded")
    else:
        st.info("ℹ️ Enter API key to generate AI interpretation")

    st.divider()

    st.header("📋 Report Settings")
    report_type = st.selectbox(
        "Test / Report Type",
        ["Clinical Exome (WES)", "Whole Genome Sequencing (WGS)",
         "Disease Panel", "Carrier Screening",
         "Pharmacogenomics (PGx)", "CNV / Chromosomal",
         "Oncology Somatic Panel", "Prenatal",
         "Mitochondrial Panel"],
        index=0
    )
    report_language = st.selectbox(
        "Report Language",
        ["English", "Tamil (தமிழ்)", "Malayalam (മലയാളം)",
         "Kannada (ಕನ್ನಡ)", "Telugu (తెలుగు)", "Hindi (हिंदी)"],
        index=0
    )

    st.divider()

    st.header("👤 Patient Information")
    patient_id   = st.text_input("Sample / Report ID", value="VC-2026-001")
    patient_name = st.text_input("Patient Name (optional)", value="",
                                 help="Leave blank for de-identified report")
    age          = st.text_input("Age", value="",
                                 placeholder="e.g. 34 years / 6 months")
    sex          = st.selectbox(
        "Biological Sex",
        ["Not provided","Female","Male","Indeterminate / Not specified"],
        index=0,
        help="Enter only if explicitly documented. Never assumed from name."
    )
    indication     = st.text_area("Clinical Indication", value="", height=80,
                                  placeholder="e.g. Bilateral renal cysts, hypertension")
    clinical_features = st.text_area("Clinical Features / History", value="", height=80,
                                     placeholder="Presenting symptoms, family history...")
    referring_clinician = st.text_input("Referring Clinician", value="")
    gp_correlation = st.selectbox(
        "Genotype-Phenotype Correlation",
        ["Not assessed","Present","Absent","Partial"], index=0
    )

    st.divider()

    st.header("🧬 Clinical Evidence Input")
    st.caption("These inputs directly apply PS2, PS3, PP1, PP4, BS4 criteria.")
    de_novo = st.selectbox(
        "De novo status",
        ["Unknown","Confirmed de novo (PS2)",
         "Assumed de novo — unconfirmed (PM6)",
         "Inherited","Not applicable"],
        index=0
    )
    phenotype_match = st.selectbox(
        "Phenotype-genotype match",
        ["Not assessed",
         "Strong match — highly specific phenotype (PP4)",
         "Partial match","No match (BP5)"],
        index=0
    )
    family_affected = st.selectbox(
        "Affected family members with same variant",
        ["Unknown",
         "Multiple affected family members (PP1_Moderate)",
         "One affected family member (PP1_Supporting)",
         "Unaffected family members carry variant (BS4)"],
        index=0
    )
    functional_data = st.selectbox(
        "Functional study data available",
        ["None",
         "Published studies show damaging effect (PS3)",
         "Published studies show no damaging effect (BS3)"],
        index=0
    )

    clinical_evidence = {
        "de_novo":         de_novo,
        "phenotype_match": phenotype_match,
        "family_affected": family_affected,
        "functional_data": functional_data,
    }

    st.divider()
    st.header("⚙️ Advanced Settings")
    show_raw  = st.checkbox("Show raw variant data", False)
    fetch_sas = st.checkbox("Fetch gnomAD SAS", True,
                            help="Recommended for Indian patients.")
    show_common = st.checkbox("Show Benign/Common variants in table", True,
                              help="v2.2: Common variants are never dropped — "
                                   "they appear as Benign in a separate section.")

    st.divider()
    st.warning("⚠️ Do NOT upload real patient data to public apps.")
    st.caption("SpectralG v2.2 | ACMG/AMP 2015 + 2023 | PP5 not applied | "
               "REVEL via MyVariant.info")


# ── BUILD CLINICAL INFO DICT ──────────────────────────────────────────────────
clinical_info = parse_clinical_info({
    "patient_id":        patient_id,
    "patient_name":      patient_name or "[Not provided]",
    "age":               age or "Not provided",
    "sex":               sex,
    "indication":        indication,
    "clinical_features": clinical_features,
    "family_history":    "",
    "report_type":       report_type,
    "referring_clinician": referring_clinician or "Not provided",
    "genotype_phenotype_correlation": gp_correlation,
    "gp_narrative": (
        f"Genotype-phenotype correlation: {gp_correlation}. "
        f"Clinical features: "
        f"{clinical_features[:200] if clinical_features else 'not provided.'}"
    ),
    "clinical_evidence": clinical_evidence,
})


# ── INPUT METHOD SELECTOR ─────────────────────────────────────────────────────
st.subheader("📥 Input Method")
input_method = st.radio(
    "Choose how to provide variant data:",
    ["VCF File","Plain Text / Gene Name","PDF Lab Report","CSV / Excel","SNP / rsID"],
    horizontal=True
)

source_variants = None

if input_method == "VCF File":
    col1, col2 = st.columns([3,1])
    with col1:
        uploaded_file = st.file_uploader("Upload VCF file (.vcf)", type=["vcf"])
    with col2:
        st.write(""); st.write("")
        if st.button("📋 Use Demo Data"):
            st.session_state["demo"] = True
    if uploaded_file:
        source_variants = parse_vcf(uploaded_file)
        if len(source_variants) > APP_MAX_VARIANTS:
            st.warning(
                f"⚠️ This file has {len(source_variants)} variants. The web app annotates "
                f"only the first {APP_MAX_VARIANTS} (each needs a live VEP lookup). "
                f"Filter the VCF first (e.g. bcftools view -i 'QUAL>30' -R genes.bed) "
                f"or run the command-line pipeline for the full file."
            )
            source_variants = source_variants[:APP_MAX_VARIANTS]
    elif st.session_state.get("demo"):
        demo_vcf = b"""##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
17\t43071077\t.\tA\tT\t50\tPASS\t.
17\t7674220\t.\tC\tT\t45\tPASS\t.
7\t117548628\t.\tA\tG\t60\tPASS\t.
"""
        source_variants = parse_vcf(demo_vcf.splitlines(keepends=True))

elif input_method == "Plain Text / Gene Name":
    st.info("💡 Enter any variant description: gene name, HGVS notation, or mixed text")
    text_input = st.text_area("Variant description",
                              placeholder="BRCA1 c.5266dup p.Gln1756fs Heterozygous",
                              height=120)
    if st.button("🔍 Parse Variant", type="primary") and text_input.strip():
        with st.spinner("Parsing..."):
            source_variants = parse_plain_text(text_input, user_api_key)
        if source_variants and not source_variants[0].get("error"):
            st.success(f"✅ Extracted {len(source_variants)} variant(s)")
        else:
            err = source_variants[0].get("error","Parse failed") if source_variants else "Parse failed"
            st.error(f"❌ {err}"); source_variants = None

elif input_method == "PDF Lab Report":
    st.info("📄 Upload a lab report PDF — variant data extracted via AI")
    pdf_file = st.file_uploader("Upload PDF report", type=["pdf"])
    if pdf_file:
        with st.spinner("Extracting..."):
            source_variants = parse_pdf_report(pdf_file.read(), user_api_key)
        if source_variants and not source_variants[0].get("error"):
            st.success(f"✅ Extracted {len(source_variants)} variant(s) from PDF")
        else:
            err = source_variants[0].get("error","Extraction failed") if source_variants else "Extraction failed"
            st.error(f"❌ {err}"); source_variants = None

elif input_method == "CSV / Excel":
    st.info("📊 Upload spreadsheet with columns: Gene, HGVS_c, HGVS_p, Zygosity, Classification")
    csv_file = st.file_uploader("Upload CSV or Excel", type=["csv","xlsx","xls"])
    if csv_file:
        with st.spinner("Parsing..."):
            source_variants = parse_csv_excel(csv_file.read(), csv_file.name)
        if source_variants and not source_variants[0].get("error"):
            st.success(f"✅ Loaded {len(source_variants)} variant(s)")
        else:
            err = source_variants[0].get("error","Parse failed") if source_variants else "Parse failed"
            st.error(f"❌ {err}"); source_variants = None

elif input_method == "SNP / rsID":
    rsid_input = st.text_input("Enter rsID", placeholder="rs80357914")
    if st.button("🔍 Look Up SNP", type="primary") and rsid_input.strip():
        with st.spinner(f"Fetching {rsid_input}..."):
            source_variants = lookup_rsid(rsid_input.strip())
        if source_variants and not source_variants[0].get("error"):
            st.success(f"✅ Found: {source_variants[0].get('gene','Unknown')} | rsID: {rsid_input}")
        else:
            err = source_variants[0].get("error","Not found") if source_variants else "Lookup failed"
            st.error(f"❌ {err}"); source_variants = None


# ── PIPELINE ──────────────────────────────────────────────────────────────────
if source_variants:

    valid = [v for v in source_variants if not v.get("error") and isinstance(v,dict)]
    if not valid:
        st.error("❌ No valid variants to process")
        st.stop()
    if len(valid) > MAX_VARIANTS:
        st.warning(f"⚠️ Processing first {MAX_VARIANTS} variants only.")
        valid = valid[:MAX_VARIANTS]

    # Inject clinical evidence into each variant so BS4/PP4 can use it
    for v in valid:
        v["clinical_evidence"] = clinical_evidence

    st.success(f"✅ {len(valid)} variant(s) ready for annotation")
    if show_raw:
        st.subheader("Raw Variant Data")
        st.json(valid)

    try:
        progress = st.progress(0, text="Starting annotation pipeline...")

        progress.progress(15, "Step 1/5: Fetching REVEL + CADD from MyVariant.info...")
        # (REVEL/CADD fetched inside annotate_variant — no separate step needed)

        progress.progress(25, "Step 2/5: Annotating via Ensembl VEP + MANE Select...")
        needs_vep = [v for v in valid
                     if v.get("source") not in ("plain_text","csv_excel","rsid_lookup")]
        manual    = [v for v in valid
                     if v.get("source") in ("plain_text","csv_excel","rsid_lookup")]
        annotated_vep = annotate_all(needs_vep) if needs_vep else []
        annotated     = annotated_vep + manual

        if fetch_sas:
            progress.progress(50, "Step 3/5: gnomAD SAS frequencies extracted...")
            from annotator import enrich_gnomad_sas
            annotated = enrich_gnomad_sas(annotated)

        progress.progress(65, "Step 4/5: Splitting rare vs common variants...")

        # ── GAP 1 FIX: filter_rare_variants now returns BOTH lists ────────────
        filtered_rare, filtered_common = filter_rare_variants(annotated)

        # Rank and classify rare variants (clinical priority order)
        ranked = rank_variants(filtered_rare)
        final  = apply_acmg_classification(ranked)

        # Classify common variants so they appear with proper Benign evidence
        # (BA1/BS1/BS2 will fire correctly on these)
        common_final = apply_acmg_classification(filtered_common)

        progress.progress(85, "Step 5/5: Applying ACMG criteria (PP5 not applied)...")
        progress.progress(100, "✅ Annotation complete")
        progress.empty()

    except Exception as e:
        st.error(f"❌ Annotation pipeline failed: {str(e)}")
        st.stop()

    # ── Status messages ───────────────────────────────────────────────────────
    if filtered_common:
        st.info(
            f"ℹ️ {len(filtered_common)} common variant(s) identified "
            f"(gnomAD AF > 1% in SAS or global population). "
            f"These are classified as Benign/Likely Benign and shown separately below. "
            f"**They are included in the clinical report — no variants are silently dropped.**"
        )
    st.success("✅ Annotation complete")

    # ── SUMMARY DASHBOARD ────────────────────────────────────────────────────
    st.subheader("📊 Summary Dashboard")

    # Count across ALL variants (rare + common)
    all_variants = final + common_final
    m1, m2, m3, m4, m5, m6 = st.columns(6)
    total   = len(all_variants)
    high    = len([v for v in final if v.get("priority") == "HIGH"])
    path    = len([v for v in all_variants if v.get("acmg") in ["Pathogenic","Likely Pathogenic"]])
    vus     = len([v for v in all_variants if v.get("acmg") == "VUS"])
    benign  = len([v for v in all_variants if v.get("acmg") in ["Likely Benign","Benign"]])
    common_count = len(common_final)

    m1.metric("Total Variants",     total)
    m2.metric("🔴 HIGH Priority",   high)
    m3.metric("⚠️ Pathogenic / LP", path)
    m4.metric("🟡 VUS",             vus)
    m5.metric("🟢 Benign / LB",     benign)
    m6.metric("⚪ Common (Benign)",  common_count,
              help="Common variants (AF>1%) — classified as Benign, included in report")
    st.divider()

    # ACMG pie chart — all variants
    import plotly.express as px
    acmg_counts = {}
    for v in all_variants:
        label = v.get("acmg","VUS")
        acmg_counts[label] = acmg_counts.get(label, 0) + 1

    if acmg_counts:
        col_chart, col_info = st.columns([2,1])
        with col_chart:
            fig = px.pie(
                names=list(acmg_counts.keys()),
                values=list(acmg_counts.values()),
                title="ACMG Classification Distribution (all variants)",
                color=list(acmg_counts.keys()),
                color_discrete_map={
                    "Pathogenic":"#c62828","Likely Pathogenic":"#e53935",
                    "VUS":"#f9a825","Likely Benign":"#43a047","Benign":"#1b5e20"
                }
            )
            fig.update_layout(height=280, margin=dict(t=40,b=0,l=0,r=0))
            st.plotly_chart(fig, use_container_width=True)
        with col_info:
            st.markdown("**Note on PP5:**")
            st.info(
                "PP5 (external assertion) **not applied** per ACMG 2023 "
                "(Biesecker & Harrison). Classifications based on primary evidence only."
            )
            st.markdown("**v2.2 — REVEL integrated:**")
            st.info(
                "REVEL scores fetched from MyVariant.info. "
                "PP3 now REVEL-primary (≥0.5 threshold per Pejaver et al. 2022). "
                "Common variants shown below as Benign — never silently dropped."
            )

    st.divider()

    # ── RARE VARIANT TABLE ────────────────────────────────────────────────────
    def _fmt_af(v):
        af = v.get("gnomad_af",{})
        if isinstance(af,dict):
            sas = af.get("south_asian")
            glb = af.get("global")
            if sas is not None: return f"SAS:{sas:.5f}"
            if glb is not None: return f"Global:{glb:.5f}"
        try: return f"{float(af):.5f}"
        except: return "N/A"

    def _make_table_rows(variants_list):
        rows = []
        for v in variants_list:
            ann = v.get("annotation",{})
            rows.append({
                "Gene":        v.get("gene","Unknown"),
                "rsID":        v.get("id","") or v.get("rsid",""),
                "HGVS c.":     v.get("hgvsc","") or ann.get("hgvsc",""),
                "HGVS p.":     v.get("hgvsp","") or ann.get("hgvsp",""),
                "Transcript":  v.get("refseq_id",""),
                "Zygosity":    v.get("zygosity",""),
                "Consequence": v.get("consequence","?"),
                "gnomAD SAS":  _fmt_af(v),
                "REVEL":       f"{v['revel']:.3f}" if v.get("revel") is not None else "N/A",
                "ACMG":        v.get("acmg","VUS"),
                "Confidence":  v.get("confidence_level","N/A"),
                "Priority":    v.get("priority","NA"),
                "Evidence":    ", ".join(v.get("acmg_evidence",[])),
            })
        return rows

    if final:
        st.subheader("🔬 Clinically Significant Variants (Rare / VUS / Pathogenic)")
        df_rare = pd.DataFrame(_make_table_rows(final))

        def _colour_row(row):
            p = row.get("Priority","")
            if p == "HIGH":   return ["background-color:#ffebee;color:#c62828"] * len(row)
            if p == "MEDIUM": return ["background-color:#fff3e0;color:#e65100"] * len(row)
            if p == "LOW":    return ["background-color:#e8f5e9;color:#2e7d32"] * len(row)
            return [""] * len(row)

        st.dataframe(df_rare.style.apply(_colour_row, axis=1), use_container_width=True)
        st.caption("🟢 Low | 🟡 Medium | 🔴 High priority | gnomAD SAS = South Asian subpopulation")
    else:
        st.info(
            "ℹ️ No rare variants found in this sample. "
            "All variants identified were classified as common (Benign) — see section below."
        )

    # ── COMMON VARIANT TABLE (GAP 1 — never silently dropped) ────────────────
    if common_final and show_common:
        st.divider()
        st.subheader("⚪ Common Variants — Classified as Benign / Likely Benign")
        st.caption(
            "These variants have gnomAD allele frequency > 1% (SAS or global population). "
            "BA1 (stand-alone Benign, AF > 5%) or BS1 (strong Benign, AF 1-5%) applied. "
            "They are included in the clinical report as Benign — they do NOT explain the "
            "clinical indication. They were **not** silently removed from this analysis."
        )
        df_common = pd.DataFrame(_make_table_rows(common_final))

        def _colour_benign(row):
            acmg = row.get("ACMG","")
            if acmg == "Benign":
                return ["background-color:#e8f5e9;color:#1b5e20"] * len(row)
            if acmg == "Likely Benign":
                return ["background-color:#f1f8e9;color:#33691e"] * len(row)
            return [""] * len(row)

        st.dataframe(df_common.style.apply(_colour_benign, axis=1), use_container_width=True)

    st.divider()

    # ── ACMG DETAIL EXPANDERS ─────────────────────────────────────────────────
    display_top = final[0] if final else (common_final[0] if common_final else None)
    if display_top:
        with st.expander("🔬 View Full ACMG Criteria Evidence (Top Variant)", expanded=False):
            criteria = display_top.get("acmg_criteria_table",[])
            if criteria:
                crit_rows = []
                for c in criteria:
                    crit_rows.append({
                        "Criterion": c["code"],
                        "Weight":    c.get("weight",""),
                        "Applied":   "✓ YES" if c.get("applied") else "No",
                        "Evidence":  c.get("evidence","")[:250],
                    })
                st.dataframe(pd.DataFrame(crit_rows), use_container_width=True)
                st.caption("PP5 not applied per ACMG 2023. REVEL-primary PP3 (Pejaver et al. 2022).")
            else:
                st.info("ACMG criteria table not available.")

        with st.expander("📋 Evidence Panel (3billion-style)", expanded=False):
            panel = display_top.get("evidence_panel",{})
            if panel:
                for label, content in panel.items():
                    st.markdown(f"**{label}**")
                    st.markdown(content)
                    st.divider()
            else:
                st.info("Evidence panel not available.")

    st.divider()

    # ── REPORT GENERATION ─────────────────────────────────────────────────────
    st.subheader("📋 Generate Clinical Report")
    has_api_key = bool(user_api_key or os.environ.get("ANTHROPIC_API_KEY"))

    col_gen1, col_gen2 = st.columns(2)
    with col_gen1:
        generate_btn = st.button("🤖 Generate AI Report", type="primary",
                                 disabled=not has_api_key)
    with col_gen2:
        if not has_api_key:
            st.warning("API key required for AI report generation")

    # Combine all variants for report — rare first, common at bottom
    all_for_report = final + common_final

    if generate_btn:
        try:
            with st.spinner("Generating clinical report..."):
                # Pass all_for_report so common Benign variants appear in report
                report = generate_report(
                    all_for_report, patient_id, clinical_info, report_language
                )
        except Exception as e:
            st.error(f"❌ Report generation failed: {str(e)}")
            st.stop()

        st.subheader("Clinical Interpretation")
        st.markdown(report)

        st.warning(
            "⚠️ The interpretation above was generated by Claude AI "
            "using only the computational data in this report. "
            "All findings require manual verification before clinical use."
        )
        st.divider()

        st.subheader("⬇️ Download Report")
        dl1, dl2, dl3, dl4 = st.columns(4)

        with dl1:
            st.download_button("📄 Download TXT",
                               data=report,
                               file_name=f"{patient_id}_report.txt",
                               mime="text/plain")
        with dl2:
            st.download_button(
                "📊 Download JSON",
                data=json.dumps(all_for_report, indent=2, default=str),
                file_name=f"{patient_id}_variants.json",
                mime="application/json"
            )
        with dl3:
            try:
                word_file = generate_word_report(
                    all_for_report, report, patient_id, report_language
                )
                with open(word_file,"rb") as f:
                    st.download_button(
                        "📝 Download Word",
                        data=f.read(), file_name=word_file,
                        mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document"
                    )
            except Exception as e:
                st.error(f"Word generation failed: {e}")
        with dl4:
            if PDF_AVAILABLE:
                try:
                    pdf_bytes, pdf_filename = generate_pdf_download(
                        all_for_report, clinical_info, report, patient_id
                    )
                    st.download_button(
                        "📕 Download Clinical PDF",
                        data=pdf_bytes, file_name=pdf_filename,
                        mime="application/pdf", type="primary"
                    )
                except Exception as e:
                    st.error(f"PDF generation failed: {e}")
            else:
                st.warning("Install reportlab for PDF: `pip install reportlab`")

    elif PDF_AVAILABLE:
        if st.button("📕 Generate PDF Report (no AI text)", type="secondary"):
            try:
                with st.spinner("Generating clinical PDF..."):
                    pdf_bytes, pdf_filename = generate_pdf_download(
                        all_for_report, clinical_info, "", patient_id
                    )
                st.download_button(
                    "⬇️ Download Clinical PDF",
                    data=pdf_bytes, file_name=pdf_filename,
                    mime="application/pdf"
                )
                st.success(
                    "✅ PDF generated — includes all variants (rare + common Benign), "
                    "ACMG table, evidence panel, REVEL scores, and summary box"
                )
            except Exception as e:
                st.error(f"PDF generation failed: {str(e)}")


# ── FOOTER ────────────────────────────────────────────────────────────────────
st.divider()
st.caption(
    "SpectralG v2.2 | Streamlit · Ensembl VEP · Anthropic Claude · "
    "MyVariant.info (REVEL+CADD) · gnomAD SAS | India\n\n"
    "ACMG/AMP 2015 + 2023 + ACGS-2024v1.2 | PP5 not applied (ACMG 2023) | "
    "REVEL-primary PP3 (Pejaver et al. 2022) | "
    "Common variants classified as Benign — never silently dropped"
)
