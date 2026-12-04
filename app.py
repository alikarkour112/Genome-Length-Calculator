
import streamlit as st
import pandas as pd
import plotly.express as px
import numpy as np
import re

# ============================================================
# 1. PAGE CONFIGURATION
# ============================================================

st.set_page_config(
    page_title="Genome Length Calculator",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# ============================================================
# 2. CUSTOM CSS - PROFESSIONAL BIOINFORMATICS THEME
# ============================================================

st.markdown("""
<style>

.stApp {
    background: #F3F6FB;
    color: #172B4D;
}

.block-container {
    padding-top: 2rem;
    padding-bottom: 3rem;
    max-width: 1500px;
}

[data-testid="stSidebar"] {
    background: linear-gradient(180deg, #102A43 0%, #173F5F 100%);
}

[data-testid="stSidebar"] * {
    color: #FFFFFF !important;
}

[data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p {
    color: #D8E8F5 !important;
}

.main-title {
    background: linear-gradient(120deg, #102A43, #087E8B);
    padding: 30px 34px;
    border-radius: 18px;
    color: white;
    margin-bottom: 22px;
    box-shadow: 0 8px 25px rgba(16, 42, 67, 0.15);
}

.main-title h1 {
    color: white !important;
    font-size: 34px;
    margin: 0;
    font-weight: 750;
}

.main-title p {
    color: #D8F3F0 !important;
    font-size: 15px;
    margin-top: 10px;
    margin-bottom: 0;
}

.section-heading {
    color: #123B5D;
    font-size: 23px;
    font-weight: 750;
    padding-bottom: 10px;
    border-bottom: 3px solid #19A7A0;
    margin-top: 12px;
    margin-bottom: 20px;
}

.metric-card {
    background: white;
    border: 1px solid #E1EAF2;
    border-left: 5px solid #0D9488;
    border-radius: 13px;
    padding: 19px 20px;
    min-height: 115px;
    box-shadow: 0 4px 14px rgba(16, 42, 67, 0.055);
}

.metric-label {
    color: #64748B;
    font-size: 13px;
    font-weight: 650;
    margin-bottom: 9px;
}

.metric-value {
    color: #123B5D;
    font-size: 25px;
    font-weight: 800;
    overflow-wrap: anywhere;
}

.metric-caption {
    color: #8293A6;
    font-size: 11px;
    margin-top: 5px;
}

.info-panel {
    background: white;
    border: 1px solid #E1EAF2;
    border-radius: 13px;
    padding: 19px;
    margin-bottom: 15px;
}

.custom-label {
    color: #087E8B;
    font-weight: 700;
    font-size: 13px;
    text-transform: uppercase;
    letter-spacing: 0.5px;
}

.stButton > button,
.stDownloadButton > button {
    background: linear-gradient(120deg, #087E8B, #0D9488);
    color: white;
    border: none;
    border-radius: 9px;
    padding: 9px 18px;
    font-weight: 650;
    transition: 0.2s ease;
}

.stButton > button:hover,
.stDownloadButton > button:hover {
    background: linear-gradient(120deg, #065F73, #087E8B);
    color: white;
    border: none;
    transform: translateY(-1px);
}

.stTabs [data-baseweb="tab-list"] {
    gap: 8px;
    background: #E7EEF6;
    padding: 7px;
    border-radius: 12px;
}

.stTabs [data-baseweb="tab"] {
    background: transparent;
    border-radius: 8px;
    color: #34536F;
    font-weight: 650;
    padding: 10px 15px;
}

.stTabs [aria-selected="true"] {
    background: #FFFFFF !important;
    color: #087E8B !important;
}

[data-testid="stDataFrame"] {
    border: 1px solid #E1EAF2;
    border-radius: 10px;
    overflow: hidden;
}

.stTextArea textarea {
    background: #FFFFFF;
    border: 1px solid #CBD8E5;
    border-radius: 10px;
    color: #172B4D;
}

.stSelectbox > div > div,
.stFileUploader {
    border-radius: 9px;
}

.footer {
    text-align: center;
    color: #8293A6;
    font-size: 12px;
    padding: 20px;
    border-top: 1px solid #DCE5EE;
    margin-top: 35px;
}

div[data-testid="stAlert"] {
    border-radius: 10px;
}

/* Sequence viewer styling */
.sequence-viewer-info {
    background: #E8F4F6;
    border-left: 4px solid #087E8B;
    padding: 12px 16px;
    border-radius: 8px;
    margin-bottom: 12px;
    color: #23415C;
    font-size: 13px;
}

@media (max-width: 768px) {
    .main-title h1 {
        font-size: 25px;
    }

    .metric-value {
        font-size: 20px;
    }

    .block-container {
        padding-left: 1rem;
        padding-right: 1rem;
    }
}

</style>
""", unsafe_allow_html=True)


# ============================================================
# 3. HEADER
# ============================================================

st.markdown("""
<div class="main-title">
    <h1>🧬 Genome Length Calculator</h1>
    <p>
        Advanced genome length characterization, nucleotide composition,
        comparative analysis and statistical outlier detection.
    </p>
</div>
""", unsafe_allow_html=True)

st.markdown("""
**Bioinformatics Analysis Platform**  
Analyze DNA, RNA, single FASTA records, and multiple genome sequences.
""")


# ============================================================
# 4. BIOLOGICAL CONSTANTS
# ============================================================

DNA_ALPHABET = set("ACGTNRYKMSWBDHV-")
RNA_ALPHABET = set("ACGUNRYKMSWBDHV-")

AMBIGUOUS_BASES = set("NRYKMSWBDHV")

DNA_COMPLEMENT = str.maketrans(
    "ACGTRYKMSWBDHVN",
    "TGCAYRMKSWVHDBN"
)

RNA_COMPLEMENT = str.maketrans(
    "ACGURYKMSWBDHVN",
    "UGCAYRMKSWVHDBN"
)


# ============================================================
# 5. HELPER FUNCTIONS
# ============================================================

def metric_card(label, value, caption="", accent="#0D9488"):

    st.markdown(
        f"""
        <div class="metric-card" style="border-left-color:{accent};">
            <div class="metric-label">{label}</div>
            <div class="metric-value">{value}</div>
            <div class="metric-caption">{caption}</div>
        </div>
        """,
        unsafe_allow_html=True
    )


def section_title(title):

    st.markdown(
        f'<div class="section-heading">{title}</div>',
        unsafe_allow_html=True
    )


def parse_fasta(text):

    records = []
    name = None
    sequence = []

    for line in text.splitlines():

        line = line.strip()

        if not line or line.startswith(";"):
            continue

        if line.startswith(">"):

            if name is not None:
                records.append(
                    (name, "".join(sequence).upper())
                )

            name = line[1:].strip() or f"Sequence_{len(records) + 1}"
            sequence = []

        else:

            if name is None:
                name = "Sequence_1"

            sequence.append(
                re.sub(r"\s+", "", line)
            )

    if name is not None:
        records.append(
            (name, "".join(sequence).upper())
        )

    return [
        (name, seq)
        for name, seq in records
        if seq
    ]


def clean_sequence(sequence):

    return re.sub(
        r"[\s0-9]",
        "",
        sequence
    ).upper()


def detect_sequence_type(sequence):

    if "U" in sequence and "T" not in sequence:
        return "RNA"

    if "T" in sequence and "U" not in sequence:
        return "DNA"

    if "T" in sequence and "U" in sequence:
        return "Mixed T/U"

    return "DNA-like"


# ============================================================
# 6. SEQUENCE ANALYSIS
# ============================================================

def analyze_sequence(name, sequence):

    seq = clean_sequence(sequence)

    sequence_type = detect_sequence_type(seq)

    gaps = seq.count("-")

    ungapped = seq.replace("-", "")

    length = len(ungapped)

    if sequence_type == "RNA":
        alphabet = RNA_ALPHABET
    else:
        alphabet = DNA_ALPHABET

    invalid = sorted(set(seq) - alphabet)

    counts = {
        "A": ungapped.count("A"),
        "C": ungapped.count("C"),
        "G": ungapped.count("G"),
        "T": ungapped.count("T"),
        "U": ungapped.count("U")
    }

    canonical_total = sum(counts.values())

    gc_count = counts["G"] + counts["C"]

    gc_percentage = (
        gc_count / canonical_total * 100
        if canonical_total > 0
        else 0
    )

    ambiguous_count = sum(
        ungapped.count(base)
        for base in AMBIGUOUS_BASES
    )

    return {

        "Sequence": name,

        "Type": sequence_type,

        "Genome Length (nt)": length,

        "Length Including Gaps": len(seq),

        "A": counts["A"],

        "C": counts["C"],

        "G": counts["G"],

        "T": counts["T"],

        "U": counts["U"],

        "GC Content (%)": round(gc_percentage, 3),

        "Ambiguous Bases": ambiguous_count,

        "N Count": ungapped.count("N"),

        "Gap Count": gaps,

        "Invalid Symbols": ", ".join(invalid) if invalid else "None",

        "Valid Sequence": len(seq) > 0 and not invalid,

        "_sequence": seq

    }


# ============================================================
# 7. REVERSE COMPLEMENT
# ============================================================

def reverse_complement(sequence):

    sequence_type = detect_sequence_type(sequence)

    if sequence_type == "RNA":

        return sequence.translate(
            RNA_COMPLEMENT
        )[::-1]

    return sequence.translate(
        DNA_COMPLEMENT
    )[::-1]


# ============================================================
# 8. FASTA EXPORT
# ============================================================

def create_fasta(records):

    output = []

    for name, sequence in records:

        output.append(f">{name}")

        for i in range(0, len(sequence), 70):

            output.append(
                sequence[i:i + 70]
            )

    return "\n".join(output)


# ============================================================
# 9. SIDEBAR
# ============================================================

with st.sidebar:

    st.markdown("## 🧬 Genome Analyzer")

    st.markdown(
        "### Analysis Settings"
    )

    st.markdown("---")

    input_method = st.radio(
        "Input Method",
        [
            "Paste Sequence / FASTA",
            "Upload FASTA Files"
        ]
    )

    st.markdown("---")

    exclude_gaps = st.checkbox(
        "Exclude alignment gaps",
        value=True,
        help="When enabled, genome length excludes '-' characters."
    )

    st.markdown("---")

    st.markdown("### About")

    st.markdown("""
    **Genome Length Calculator**

    A bioinformatics tool for:

    - Genome length calculation
    - Nucleotide composition
    - GC content analysis
    - Genome comparison
    - Outlier detection
    """)

    st.info(
        "Sequence analysis is performed locally within this application."
    )


# ============================================================
# 10. INPUT INTERFACE
# ============================================================

raw_records = []

if input_method == "Paste Sequence / FASTA":

    raw_text = st.text_area(
        "Paste DNA, RNA, or FASTA sequences",
        height=220,
        placeholder=""">Virus_Strain_1
ATGCGTACGTAGCTAGCTAG

>Virus_Strain_2
ATGCGTACGTAGCTAGCTAGTT"""
    )

    if raw_text.strip():

        raw_records = [
            (name, sequence, "Pasted Input")
            for name, sequence in parse_fasta(raw_text)
        ]

else:

    uploaded_files = st.file_uploader(
        "Upload multiple FASTA files",
        type=["fasta", "fa", "fna", "fas", "txt"],
        accept_multiple_files=True,
        help="Each file can contain one or multiple FASTA records."
    )

    if uploaded_files:

        for uploaded_file in uploaded_files:

            try:

                file_content = uploaded_file.getvalue().decode(
                    "utf-8",
                    errors="replace"
                )

                file_records = parse_fasta(file_content)

                if not file_records:

                    st.warning(
                        f"No sequences found in {uploaded_file.name}"
                    )

                    continue

                for name, sequence in file_records:

                    raw_records.append(
                        (
                            name,
                            sequence,
                            uploaded_file.name
                        )
                    )

            except Exception as error:

                st.error(
                    f"Could not read {uploaded_file.name}: {error}"
                )

        if raw_records:

            st.success(
                f"Successfully loaded {len(uploaded_files)} files "
                f"containing {len(raw_records)} sequences."
            )


# ============================================================
# 11. MAIN ANALYSIS
# ============================================================

if raw_records:

    results = []

    for name, sequence, filename in raw_records:

        result = analyze_sequence(
            name,
            sequence
        )

        result["Source File"] = filename

        results.append(result)

    valid_results = [
        result for result in results
        if result["Valid Sequence"]
    ]

    # Unique labels distinguish identical names from different files.
    for index, result in enumerate(results):

        result["_display_label"] = (
            f"{result['Sequence']} | "
            f"{result['Source File']} | "
            f"Record {index + 1}"
        )

    # Consistent length definition throughout comparisons and statistics.
    length_key = (
        "Genome Length (nt)"
        if exclude_gaps
        else "Length Including Gaps"
    )

    for result in results:

        result["_comparison_length"] = result[length_key]

    valid_lengths = [
        result["_comparison_length"]
        for result in valid_results
    ]

    # ========================================================
    # 12. TABS
    # ========================================================

    tab_overview, tab_sequences, tab_comparison, tab_outliers, tab_details, tab_method = st.tabs(
        [
            "📊 Overview",
            "🧬 Sequence Analysis",
            "📈 Genome Comparison",
            "⚠️ Outlier Detection",
            "🔬 Sequence Inspection",
            "📘 Methodology"
        ]
    )

    # ========================================================
    # TAB 1 - OVERVIEW
    # ========================================================

    with tab_overview:

        section_title("Genome Analysis Overview")

        st.caption(
            "Summary statistics for all submitted sequences. "
            "Invalid sequences remain visible but are excluded "
            "from comparative statistics."
        )

        col1, col2, col3, col4 = st.columns(4)

        with col1:
            metric_card(
                "Total Sequences",
                f"{len(results):,}",
                "Submitted records",
                "#087E8B"
            )

        with col2:
            metric_card(
                "Valid Sequences",
                f"{len(valid_results):,}",
                "Passed nucleotide-symbol validation",
                "#16A085"
            )

        with col3:
            metric_card(
                "Total Genome Length",
                f"{sum(valid_lengths):,} nt",
                "Valid sequences only",
                "#3973AC"
            )

        with col4:
            metric_card(
                "Average Genome Length",
                (
                    f"{np.mean(valid_lengths):,.2f} nt"
                    if valid_lengths
                    else "N/A"
                ),
                "Valid sequences only",
                "#8B5CF6"
            )

        st.markdown("")

        col1, col2, col3 = st.columns(3)

        if valid_lengths:

            with col1:
                metric_card(
                    "Longest Genome",
                    f"{max(valid_lengths):,} nt",
                    "Maximum length",
                    "#16A085"
                )

            with col2:
                metric_card(
                    "Shortest Genome",
                    f"{min(valid_lengths):,} nt",
                    "Minimum length",
                    "#E69A25"
                )

            with col3:
                metric_card(
                    "Median Length",
                    f"{np.median(valid_lengths):,.2f} nt",
                    "Middle value",
                    "#3973AC"
                )

        st.markdown("")

        if len(valid_results) != len(results):

            st.warning(
                f"{len(results) - len(valid_results)} sequence(s) "
                "contain invalid nucleotide symbols. "
                "Check the Sequence Analysis tab."
            )

        if valid_lengths:

            st.markdown("### Genome Length Distribution")

            overview_df = pd.DataFrame({
                "Genome": [
                    result["_display_label"]
                    for result in valid_results
                ],
                "Length (nt)": valid_lengths,
                "Source File": [
                    result["Source File"]
                    for result in valid_results
                ]
            })

            fig = px.histogram(
                overview_df,
                x="Length (nt)",
                nbins=min(20, max(5, len(overview_df))),
                title="Distribution of Genome Lengths",
                color_discrete_sequence=["#0D9488"]
            )

            fig.update_layout(
                plot_bgcolor="white",
                paper_bgcolor="white",
                font_color="#23415C",
                xaxis_title="Genome Length (nt)",
                yaxis_title="Number of Sequences"
            )

            st.plotly_chart(
                fig,
                use_container_width=True
            )

        else:

            st.info(
                "No valid sequences are currently available for statistical analysis."
            )

    # ========================================================
    # TAB 2 - SEQUENCE ANALYSIS
    # ========================================================

    with tab_sequences:

        section_title("Individual Sequence Analysis")

        st.caption(
            "Nucleotide composition, sequence quality control, "
            "and genome length measurements."
        )

        df = pd.DataFrame(results)

        display_columns = [
            "Sequence",
            "Source File",
            "Type",
            "Genome Length (nt)",
            "Length Including Gaps",
            "A",
            "C",
            "G",
            "T",
            "U",
            "GC Content (%)",
            "Ambiguous Bases",
            "N Count",
            "Gap Count",
            "Invalid Symbols",
            "Valid Sequence"
        ]

        st.dataframe(
            df[display_columns],
            use_container_width=True,
            hide_index=True
        )

        st.markdown("### Export Analysis Results")

        csv = df[display_columns].to_csv(
            index=False
        )

        st.download_button(
            "⬇️ Download Analysis CSV",
            csv,
            "genome_length_analysis.csv",
            "text/csv",
            key="download_analysis_csv"
        )

    # ========================================================
    # TAB 3 - GENOME COMPARISON
    # ========================================================

    with tab_comparison:

        section_title("Genome Size Comparison")

        st.caption(
            "Compare genome lengths and nucleotide composition "
            "across the valid submitted sequences."
        )

        if len(valid_results) >= 2:

            comparison_metric = st.selectbox(
                "Select comparison parameter",
                [
                    "Genome Length",
                    "GC Content"
                ]
            )

            if comparison_metric == "Genome Length":

                y_values = [
                    result["_comparison_length"]
                    for result in valid_results
                ]

                y_title = "Genome Length (nt)"

            else:

                y_values = [
                    result["GC Content (%)"]
                    for result in valid_results
                ]

                y_title = "GC Content (%)"

            comparison_df = pd.DataFrame({

                "Genome": [
                    result["_display_label"]
                    for result in valid_results
                ],

                "Value": y_values,

                "Source File": [
                    result["Source File"]
                    for result in valid_results
                ]

            })

            fig = px.bar(
                comparison_df,
                x="Genome",
                y="Value",
                color="Source File",
                title=f"{comparison_metric} Comparison",
                text_auto=True,
                hover_data=["Source File"]
            )

            fig.update_layout(
                plot_bgcolor="white",
                paper_bgcolor="white",
                font_color="#23415C",
                xaxis_title="Genome",
                yaxis_title=y_title,
                legend_title="Source File",
                xaxis_tickangle=-35
            )

            st.plotly_chart(
                fig,
                use_container_width=True
            )

            # Pairwise comparisons

            st.markdown("### Pairwise Genome Length Differences")

            st.caption(
                "Each unique pair of valid sequences is compared once. "
                "Percentage difference is calculated relative to "
                "the shorter sequence."
            )

            pairwise = []

            for i in range(len(valid_results)):

                for j in range(i + 1, len(valid_results)):

                    a = valid_results[i]
                    b = valid_results[j]

                    length_a = a["_comparison_length"]
                    length_b = b["_comparison_length"]

                    difference = abs(length_b - length_a)

                    shorter = min(length_a, length_b)

                    percentage = (
                        difference / shorter * 100
                        if shorter > 0
                        else 0
                    )

                    longer_name = (
                        a["_display_label"]
                        if length_a > length_b
                        else b["_display_label"]
                        if length_b > length_a
                        else "Equal length"
                    )

                    pairwise.append({

                        "Sequence A": a["Sequence"],
                        "File A": a["Source File"],
                        "Length A (nt)": length_a,

                        "Sequence B": b["Sequence"],
                        "File B": b["Source File"],
                        "Length B (nt)": length_b,

                        "Longer Genome": longer_name,

                        "Difference (nt)": difference,

                        "Difference (%)": round(
                            percentage,
                            3
                        )

                    })

            pairwise_df = pd.DataFrame(pairwise)

            st.dataframe(
                pairwise_df,
                use_container_width=True,
                hide_index=True
            )

            pairwise_csv = pairwise_df.to_csv(
                index=False
            )

            st.download_button(
                "⬇️ Download Pairwise Comparison CSV",
                pairwise_csv,
                "pairwise_genome_comparison.csv",
                "text/csv",
                key="download_pairwise_csv"
            )

            st.markdown("### Comparative Statistics")

            stat1, stat2, stat3 = st.columns(3)

            with stat1:
                metric_card(
                    "Mean Genome Length",
                    f"{np.mean(valid_lengths):,.2f} nt",
                    "Valid sequences",
                    "#087E8B"
                )

            with stat2:
                metric_card(
                    "Median Genome Length",
                    f"{np.median(valid_lengths):,.2f} nt",
                    "Valid sequences",
                    "#3973AC"
                )

            with stat3:
                metric_card(
                    "Genome Length Range",
                    (
                        f"{min(valid_lengths):,}–"
                        f"{max(valid_lengths):,}"
                    ),
                    "Minimum to maximum",
                    "#8B5CF6"
                )

        else:

            st.info(
                "At least two valid sequences are required "
                "for genome comparison."
            )

    # ========================================================
    # TAB 4 - OUTLIER DETECTION
    # ========================================================

    with tab_outliers:

        section_title("Genome Length Outlier Detection")

        st.caption(
            "Potential statistical outliers are identified "
            "using the Interquartile Range (IQR) method."
        )

        if len(valid_lengths) >= 4:

            q1 = np.percentile(valid_lengths, 25)

            q3 = np.percentile(valid_lengths, 75)

            iqr = q3 - q1

            lower_bound = q1 - 1.5 * iqr

            upper_bound = q3 + 1.5 * iqr

            outliers = []

            for result in valid_results:

                length = result["_comparison_length"]

                if length < lower_bound or length > upper_bound:

                    outliers.append(result)

            col1, col2, col3 = st.columns(3)

            with col1:
                metric_card(
                    "Q1",
                    f"{q1:,.2f} nt",
                    "First quartile",
                    "#3973AC"
                )

            with col2:
                metric_card(
                    "Q3",
                    f"{q3:,.2f} nt",
                    "Third quartile",
                    "#087E8B"
                )

            with col3:
                metric_card(
                    "IQR",
                    f"{iqr:,.2f} nt",
                    "Interquartile range",
                    "#8B5CF6"
                )

            st.markdown("")

            col1, col2 = st.columns(2)

            with col1:
                metric_card(
                    "Lower Bound",
                    f"{lower_bound:,.2f} nt",
                    "Q1 - 1.5 × IQR",
                    "#E69A25"
                )

            with col2:
                metric_card(
                    "Upper Bound",
                    f"{upper_bound:,.2f} nt",
                    "Q3 + 1.5 × IQR",
                    "#16A085"
                )

            st.markdown("")

            if outliers:

                st.warning(
                    f"{len(outliers)} potential statistical "
                    "outlier(s) detected."
                )

                outlier_df = pd.DataFrame([

                    {
                        "Sequence": item["Sequence"],
                        "Source File": item["Source File"],
                        "Genome Length (nt)": item["_comparison_length"],
                        "Position": (
                            "Below lower bound"
                            if item["_comparison_length"] < lower_bound
                            else "Above upper bound"
                        )
                    }

                    for item in outliers

                ])

                st.dataframe(
                    outlier_df,
                    use_container_width=True,
                    hide_index=True
                )

            else:

                st.success(
                    "No statistical outliers were detected "
                    "using the 1.5 × IQR rule."
                )

            st.markdown("### Scientific Interpretation")

            st.info("""
            An outlier is a sequence whose genome length falls
            outside the statistical boundaries calculated from
            the submitted dataset.

            This does not necessarily indicate an incomplete genome,
            sequencing error, assembly problem, or biological abnormality.

            Genome length comparisons are most meaningful when the
            sequences represent biologically comparable organisms,
            strains, or genome segments.

            **Important:** IQR results can be unstable with small
            datasets. Four sequences are sufficient to calculate
            the rule, but do not guarantee reliable biological conclusions.
            """)

        else:

            st.info(
                "At least four valid sequences are required "
                "to calculate IQR-based outlier boundaries."
            )

    # ========================================================
    # TAB 5 - DETAILED SEQUENCE INSPECTION
    # ========================================================

    with tab_details:

        section_title("Detailed Sequence Inspection")

        selected_index = st.selectbox(
            "Select a sequence to inspect",
            range(len(results)),
            format_func=lambda i: results[i]["_display_label"]
        )

        selected = results[selected_index]

        sequence = selected["_sequence"]

        col1, col2 = st.columns([1, 1])

        with col1:

            st.markdown("### Sequence Information")

            st.markdown(
                f"""
                <div class="info-panel">
                    <div class="custom-label">Sequence Name</div>
                    <h4>{selected['Sequence']}</h4>
                    <div class="custom-label">Source File</div>
                    <p>{selected['Source File']}</p>
                    <div class="custom-label">Sequence Type</div>
                    <p>{selected['Type']}</p>
                    <div class="custom-label">Genome Length</div>
                    <h3>{selected['Genome Length (nt)']:,} nt</h3>
                    <div class="custom-label">Length Including Gaps</div>
                    <p>{selected['Length Including Gaps']:,} nt</p>
                    <div class="custom-label">Ambiguous Bases</div>
                    <p>{selected['Ambiguous Bases']}</p>
                    <div class="custom-label">Unknown Bases (N)</div>
                    <p>{selected['N Count']}</p>
                    <div class="custom-label">Gap Count</div>
                    <p>{selected['Gap Count']}</p>
                </div>
                """,
                unsafe_allow_html=True
            )

            if selected["Valid Sequence"]:

                st.success(
                    "Sequence passed nucleotide-symbol validation."
                )

            else:

                st.error(
                    f"Invalid symbols detected: {selected['Invalid Symbols']}"
                )

        with col2:

            st.markdown("### Nucleotide Composition")

            composition = pd.DataFrame({

                "Nucleotide": ["A", "C", "G", "T", "U"],

                "Count": [
                    selected["A"],
                    selected["C"],
                    selected["G"],
                    selected["T"],
                    selected["U"]
                ]

            })

            composition = composition[
                composition["Count"] > 0
            ]

            if not composition.empty:

                fig = px.pie(
                    composition,
                    names="Nucleotide",
                    values="Count",
                    hole=0.48,
                    title="Nucleotide Distribution",
                    color_discrete_sequence=[
                        "#087E8B",
                        "#3973AC",
                        "#16A085",
                        "#E69A25",
                        "#8B5CF6"
                    ]
                )

                fig.update_layout(
                    paper_bgcolor="white",
                    font_color="#23415C",
                    legend_title="Nucleotide"
                )

                st.plotly_chart(
                    fig,
                    use_container_width=True
                )

            else:

                st.info(
                    "No canonical nucleotides available for composition visualization."
                )

        # ----------------------------------------------------
        # SEQUENCE VIEWER - UPDATED
        # ----------------------------------------------------

        st.markdown("### Sequence Viewer")

        with st.expander(
            "View nucleotide sequence",
            expanded=False
        ):

            total_length = len(sequence)

            st.markdown(
                f"""
                <div class="sequence-viewer-info">
                    <strong>Total sequence length:</strong>
                    {total_length:,} nucleotides
                </div>
                """,
                unsafe_allow_html=True
            )

            # Choose how much of the sequence to display.
            display_mode = st.radio(
                "Sequence display mode",
                [
                    "Show first 5,000 nt",
                    "Show complete sequence"
                ],
                horizontal=True,
                key=f"sequence_display_mode_{selected_index}"
            )

            if display_mode == "Show complete sequence":

                displayed_sequence = sequence

                st.success(
                    f"Displaying the complete sequence "
                    f"({total_length:,} nucleotides)."
                )

            else:

                displayed_sequence = sequence[:5000]

                st.info(
                    f"Displaying {len(displayed_sequence):,} "
                    f"of {total_length:,} nucleotides."
                )

            # Display the selected sequence.
            st.code(
                displayed_sequence,
                language=None,
                wrap_lines=True
            )

            # Additional information for long sequences.
            if display_mode == "Show first 5,000 nt" and total_length > 5000:

                st.caption(
                    "The remaining sequence is hidden. "
                    "Select 'Show complete sequence' to display all nucleotides."
                )

            elif display_mode == "Show complete sequence" and total_length > 100000:

                st.warning(
                    "This is a very long sequence. Displaying it completely "
                    "may increase browser rendering time."
                )

        # ----------------------------------------------------
        # REVERSE COMPLEMENT
        # ----------------------------------------------------

        st.markdown("### Reverse Complement Analysis")

        if st.button(
            "🧬 Generate Reverse Complement",
            key="reverse_complement_button"
        ):

            if not selected["Valid Sequence"]:

                st.error(
                    "Cannot generate reverse complement because "
                    "the sequence contains invalid symbols."
                )

            elif selected["Type"] == "Mixed T/U":

                st.error(
                    "Mixed T/U sequences require manual clarification."
                )

            else:

                complement = reverse_complement(sequence)

                st.success(
                    "Reverse complement successfully generated."
                )

                st.code(
                    complement,
                    language=None,
                    wrap_lines=True
                )

        # ----------------------------------------------------
        # FASTA DOWNLOAD
        # ----------------------------------------------------

        st.markdown("### Export Selected Sequence")

        fasta_data = create_fasta([
            (selected["Sequence"], sequence)
        ])

        st.download_button(
            "⬇️ Download Selected FASTA",
            fasta_data,
            "selected_genome.fasta",
            "text/plain",
            key="download_selected_fasta"
        )

    # ========================================================
    # TAB 6 - METHODOLOGY
    # ========================================================

    with tab_method:

        section_title("Biological Interpretation and Methodology")

        st.markdown("""
        ### 1. Genome Length

        Genome length represents the number of nucleotide positions
        in a sequence.

        - **Excluding gaps:** Counts nucleotide positions after
          removing alignment gap characters.
        - **Including gaps:** Counts all sequence positions,
          including alignment gaps.

        ### 2. GC Content

        GC content represents the percentage of guanine and cytosine
        among canonical nucleotide positions.

        Formula:

        \[
        GC\\% = \\frac{G+C}{A+C+G+T\\ or\\ U}\\times100
        \]

        Ambiguous nucleotide symbols and alignment gaps are excluded
        from the denominator.

        ### 3. Ambiguous Nucleotide Symbols

        IUPAC ambiguity codes represent uncertainty in nucleotide
        identification.

        | Symbol | Meaning |
        |---|---|
        | N | A, C, G or T/U |
        | R | A or G |
        | Y | C or T/U |
        | K | G or T/U |
        | M | A or C |
        | S | G or C |
        | W | A or T/U |
        | B | C, G or T/U |
        | D | A, G or T/U |
        | H | A, C or T/U |
        | V | A, C or G |

        ### 4. Pairwise Genome Length Differences

        Each unique pair of valid sequences is compared.

        The absolute length difference is:

        \[
        Difference = |Length_A-Length_B|
        \]

        Percentage difference is calculated relative to the shorter
        sequence:

        \[
        Difference\\% =
        \\frac{|Length_A-Length_B|}{\\min(Length_A,Length_B)}
        \\times100
        \]

        ### 5. Outlier Detection

        The Interquartile Range method identifies values outside
        the following boundaries:

        \[
        IQR=Q3-Q1
        \]

        \[
        Lower=Q1-1.5(IQR)
        \]

        \[
        Upper=Q3+1.5(IQR)
        \]

        ### 6. Important Scientific Limitations

        - Genome length differences alone cannot identify the
          positions of insertions or deletions.
        - Genome length alone cannot establish genome completeness.
        - An outlier is not automatically a biological abnormality.
        - Comparisons should involve biologically comparable genomes.
        - Segmented viral genomes should be analyzed by segment
          before interpreting total genome length.
        - Sequence alignment is required to investigate the
          positions of sequence insertions, deletions, and substitutions.

        **This application is designed for preliminary genome
        characterization and comparative sequence analysis.**
        """)

else:

    # ========================================================
    # EMPTY STATE
    # ========================================================

    st.markdown("""
    <div class="info-panel" style="text-align:center; padding:45px 20px;">
        <div style="font-size:55px;">🧬</div>
        <h2 style="color:#123B5D;">Welcome to Genome Length Calculator</h2>
        <p style="color:#64748B; font-size:15px;">
            Start your analysis by pasting nucleotide sequences
            or uploading one or more FASTA files.
        </p>
        <p style="color:#087E8B; font-weight:650;">
            DNA • RNA • FASTA • Multi-sequence Analysis
        </p>
    </div>
    """, unsafe_allow_html=True)

    st.markdown("### Example FASTA Input")

    st.code("""
>Virus_Strain_A
ATGCGTACGTAGCTAGCTAG

>Virus_Strain_B
ATGCGTACGTAGCTAGCTAGTT
""")

    st.info(
        "Use the sidebar to select your preferred input method."
    )


# ============================================================
# 13. FOOTER
# ============================================================

st.markdown("""
<div class="footer">
    <strong>Genome Length Calculator</strong><br>
    Bioinformatics Toolkit | DNA and RNA Sequence Analysis<br>
    Preliminary Genome Characterization and Comparative Analysis
</div>
""", unsafe_allow_html=True)
