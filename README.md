
# Genome Length Calculator

A bioinformatics application for analyzing DNA and RNA sequences, calculating genome lengths, characterizing nucleotide composition, comparing multiple genomes, and identifying potential statistical outliers.

The application supports individual nucleotide sequences, FASTA records, and multiple FASTA files, providing an interactive environment for preliminary genome characterization and comparative sequence analysis.

---

## 1. Overview

The Genome Length Calculator is designed to simplify essential genome characterization tasks through an interactive web interface.

Users can paste nucleotide sequences or upload multiple FASTA files to perform:

- Genome length calculation.
- Nucleotide composition analysis.
- GC content calculation.
- DNA and RNA sequence classification.
- Ambiguous nucleotide identification.
- Alignment gap assessment.
- Pairwise genome length comparison.
- Statistical outlier detection using the Interquartile Range (IQR) method.
- Reverse complement generation.
- FASTA and CSV data export.

The application also provides interactive charts and detailed sequence inspection tools.

---

## 2. Main Features

### 2.1 Genome Length Calculation

Calculates the length of submitted DNA and RNA sequences.

Two length measurements are provided:

- **Genome Length (nt):** Number of nucleotide positions excluding alignment gaps.
- **Length Including Gaps:** Total sequence length including alignment gap characters (`-`).

Users can choose whether alignment gaps should be excluded from comparative statistics.

### 2.2 Nucleotide Composition Analysis

Calculates the frequency of canonical nucleotides:

| Nucleotide | Description |
|---|---|
| A | Adenine |
| C | Cytosine |
| G | Guanine |
| T | Thymine |
| U | Uracil |

The application generates interactive nucleotide distribution charts.

### 2.3 GC Content Calculation

Calculates the percentage of guanine and cytosine among canonical nucleotide positions.

**Formula:**

GC Content (%) = [(G + C) / (A + C + G + T or U)] × 100

Ambiguous nucleotides and alignment gaps are excluded from the denominator.

### 2.4 DNA and RNA Sequence Recognition

The application identifies sequence types based on nucleotide composition:

- DNA: Contains T but not U.
- RNA: Contains U but not T.
- Mixed T/U: Contains both T and U.
- DNA-like: Contains neither T nor U.

### 2.5 Ambiguous Nucleotide Detection

Supports standard IUPAC nucleotide ambiguity codes.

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

The application reports:

- Total ambiguous bases.
- Number of unknown bases (N).
- Invalid nucleotide symbols.
- Alignment gap count.

### 2.6 Multiple FASTA File Support

Users can upload multiple FASTA files simultaneously.

Each file may contain:
- A single sequence.
- Multiple FASTA records.

The application processes individual records and preserves their source filenames for identification during comparative analysis.

### 2.7 Genome Comparison

Provides interactive comparisons between valid submitted sequences.

Available comparison parameters:

- Genome Length.
- GC Content.

The application generates interactive bar charts to visualize differences among sequences.

### 2.8 Pairwise Genome Length Comparison

Compares every unique pair of valid sequences.

For each pair, the application calculates:

**Absolute Difference:**

Difference = |Length A − Length B|

**Percentage Difference:**

Difference (%) = [|Length A − Length B| / Shorter Sequence Length] × 100

The results include:

- Sequence A and Sequence B.
- Their corresponding source files.
- Individual genome lengths.
- Longer genome identification.
- Absolute length difference.
- Percentage length difference.

Pairwise comparison results can be exported as CSV.

### 2.9 Statistical Outlier Detection

Uses the Interquartile Range (IQR) method to identify potential statistical outliers in genome length measurements.

**IQR calculation:**

IQR = Q3 − Q1

**Lower Boundary:**

Lower Bound = Q1 − 1.5 × IQR

**Upper Boundary:**

Upper Bound = Q3 + 1.5 × IQR

Sequences falling outside these boundaries are flagged as potential statistical outliers.

At least four valid sequences are required to perform this analysis.

### 2.10 Sequence Inspection

Allows users to select individual sequences and inspect their characteristics.

The inspection interface provides:

- Sequence identification.
- Source filename.
- Sequence type.
- Genome length.
- Length including gaps.
- Ambiguous nucleotide count.
- Unknown nucleotide count.
- Gap count.
- Nucleotide composition chart.

**Interactive Sequence Viewer**

Two display modes are available:

1. Show first 5,000 nt.
2. Show complete sequence.

The viewer also reports the total sequence length and the number of nucleotides currently displayed.

### 2.11 Reverse Complement Generation

Generates the reverse complement of valid DNA or RNA sequences.

The application supports standard IUPAC ambiguity symbols and uses separate DNA and RNA complement tables.

Mixed T/U sequences are not processed automatically because their biological identity requires clarification.

### 2.12 Data Export

The application supports the following exports:

| Export | Format |
|---|---|
| Individual sequence analysis | CSV |
| Pairwise genome comparison | CSV |
| Selected nucleotide sequence | FASTA |

---

## 3. Application Interface

The application is organized into six main analytical sections.

| Section | Main Function |
|---|---|
| Overview | Summary statistics and genome length distribution |
| Sequence Analysis | Individual sequence measurements and validation |
| Genome Comparison | Genome length and GC content comparisons |
| Outlier Detection | IQR-based statistical analysis |
| Sequence Inspection | Detailed sequence information and visualization |
| Methodology | Biological definitions, formulas, and limitations |

---

## 4. Technologies and Dependencies

The application is developed using Python and the Streamlit framework.

| Technology | Purpose |
|---|---|
| Python | Main programming language |
| Streamlit | Interactive web application |
| Pandas | Data processing and tabular analysis |
| NumPy | Numerical calculations and statistical analysis |
| Plotly Express | Interactive data visualization |
| Regular Expressions (`re`) | Sequence cleaning and text processing |

---

## 5. Installation

### Step 1. Install Python

Download and install Python from:

https://www.python.org/downloads/

Python 3.9 or later is recommended.

### Step 2. Clone the Repository

```bash
git clone https://github.com/YOUR_USERNAME/genome-length-calculator.git
```

Navigate to the project directory:

```bash
cd genome-length-calculator
```

### Step 3. Install Dependencies

```bash
pip install streamlit pandas numpy plotly
```

### Step 4. Run the Application

```bash
streamlit run genome_length_calculator_app.py
```

The application will open in your default web browser.

If it does not open automatically, use the local URL displayed in your terminal.

---

## 6. How to Use

### Option 1: Paste Sequences

1. Open the application.
2. Select **Paste Sequence / FASTA** from the sidebar.
3. Paste a nucleotide sequence or FASTA records.
4. Explore the analytical tabs.

Example:

```fasta
>Virus_Strain_A
ATGCGTACGTAGCTAGCTAG

>Virus_Strain_B
ATGCGTACGTAGCTAGCTAGTT
```

### Option 2: Upload FASTA Files

1. Select **Upload FASTA Files** from the sidebar.
2. Upload one or multiple FASTA files.
3. The application automatically extracts individual records.
4. Explore the analysis results and comparisons.

Supported file extensions:

- `.fasta`
- `.fa`
- `.fna`
- `.fas`
- `.txt`

### Option 3: Inspect an Individual Sequence

1. Open the **Sequence Inspection** tab.
2. Select the desired sequence.
3. Review its nucleotide composition and sequence information.
4. Open the Sequence Viewer.
5. Choose between the first 5,000 nucleotides and the complete sequence.
6. Generate its reverse complement or export it as FASTA.

---

## 7. Scientific Methodology

### Genome Length

Genome length is calculated by counting nucleotide positions after removing alignment gap characters when the gap-exclusion setting is enabled.

### GC Content

GC content is calculated using canonical nucleotide counts only.

Ambiguous bases and gaps are excluded.

### Pairwise Comparison

Every unique pair of valid sequences is compared once. Percentage differences are normalized against the shorter sequence.

### Statistical Outlier Detection

The IQR method identifies observations outside the conventional 1.5 × IQR boundaries.

These results represent statistical deviations rather than confirmed biological abnormalities.

---

## 8. Scientific Limitations

The application is intended for preliminary genome characterization and comparative analysis.

Important limitations include:

- Genome length differences alone cannot identify insertions or deletions.
- Genome length alone cannot establish genome completeness.
- Statistical outliers are not necessarily biological abnormalities.
- Comparisons should involve biologically comparable organisms, strains, or genome segments.
- Segmented viral genomes should be evaluated segment by segment before interpreting total genome length.
- Sequence alignment is necessary to investigate the positions of insertions, deletions, and substitutions.
- GC content is calculated from canonical nucleotides and does not incorporate ambiguous nucleotide estimates.

**Important:** This application is not a substitute for genome assembly quality assessment, sequence alignment, genome annotation, or comprehensive phylogenetic analysis.

---

## 9. Future Development

Potential future improvements include:

- GC skew analysis.
- AT content calculation.
- Sliding-window nucleotide composition.
- GC content distribution along the genome.
- Genome length comparison against reference databases.
- NCBI accession integration.
- Sequence alignment integration using MAFFT.
- BLAST-based sequence similarity analysis.
- Genome completeness assessment.
- Automated genome annotation.
- Exportable PDF analytical reports.

---

## 10. Project Structure

```text
genome-length-calculator/
│
├── app.py
│
├── README.md
│
└── requirements.txt
```

Example `requirements.txt`:

```text
streamlit
pandas
numpy
plotly
```

---

## 11. Intended Applications

This tool can support preliminary analyses in:

- Microbiology.
- Virology.
- Molecular Biology.
- Comparative Genomics.
- Viral Genome Characterization.
- Bioinformatics Education.
- Research Training.

It is particularly useful for students and early-stage researchers learning how to characterize and compare nucleotide sequences.

---

## 12. Author and Project Information

**Project:** Genome Length Calculator  
**Category:** Bioinformatics / Genome Analysis  
**Programming Language:** Python  
**Framework:** Streamlit  
**Application Type:** Interactive Web Application

Developed as part of a bioinformatics toolkit for simplifying essential microbial and viral genome analysis tasks.

---

## License

Specify your preferred open-source license before distributing the project publicly.

For example, the MIT License permits reuse, modification, and distribution subject to its license conditions.
