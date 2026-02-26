# Two-PAM pegRNA Scanner (Streamlit)

A Streamlit-based interactive tool for designing and comparing prime editing guide RNAs (pegRNAs) across two PAM systems (e.g., SpCas9 benchmark vs. novel Cas variants).

This tool:

* Scans a user-provided DNA target sequence for two PAM types
* Designs pegRNAs for each valid site
* Identifies overlapping PAM sites between systems
* Generates full pegRNA constructs
* Exports results as Excel for downstream annotation
* Visualizes PAM positions using an interactive lollipop plot

---

## Features

### 1. Dual-PAM Scanning

* Supports a **Benchmark PAM** (default: NGG for SpCas9)
* Supports a **Novel PAM** (user-defined, IUPAC supported)
* Detects:

  * Benchmark-only sites
  * Novel-only sites
  * Overlap sites (shared PAM positions)

---

### 2. pegRNA Construction

For each valid site, the tool generates:

* Spacer
* RTT (Reverse Transcription Template)
* PBS (Primer Binding Site)
* Scaffold
* Full pegRNA sequence
* IDT-formatted output

RTT and PBS are defined relative to the nick position:

* PBS = upstream of nick
* RTT = downstream of nick

Nick position is defined as:

```
nick = pam_start - nick_from_pam
```

All coordinates are internally handled in 0-based indexing.

---

### 3. Overlap Detection

If both PAM systems recognize the same genomic position:

* They are labeled as `overlap`
* Each overlap site produces two rows:

  * One BENCH
  * One NOVEL
* Overlap site count is computed from unique overlap identifiers

---

### 4. Interactive Visualization

The tool includes a genome-style lollipop plot:

* X-axis: genomic position (1-based PAM start)
* * strand: upward stems
* − strand: downward stems
* Color-coded:

  * Benchmark-only
  * Novel-only
  * Overlap

For overlap sites:

* BENCH and NOVEL stems are visually separated by height to avoid stacking
* Hover reveals spacer, PAM, and pegRNA details

Plot styling:

* White background
* Black axes and fonts
* Publication-ready

---

### 5. Quality Control (QC)

Input validation warnings are provided:

| Field      | Allowed Characters |
| ---------- | ------------------ |
| Target DNA | A, T, C, G         |
| Insert DNA | A, T, C, G         |
| Scaffold   | A, U, C, G, T      |
| PAM        | IUPAC codes only   |

IUPAC supported codes:

```
A C G T
R Y S W K M
B D H V
N
```

Invalid characters trigger warnings but do not automatically block execution.

---

### 6. Excel Export

Results are exported as:

```
peg_candidates_multi.xlsx
```

Includes all computed fields for downstream:

* Filtering
* Ranking
* Annotation
* Statistical analysis

---

## Installation

### Requirements

Create `requirements.txt`:

```
streamlit
pandas
numpy
plotly
openpyxl
```

Install:

```bash
pip install -r requirements.txt
```

---

## Run Locally

Place:

```
streamlit_app.py
peg_scan_multi_vX.py
```

in the same directory.

Run:

```bash
streamlit run streamlit_app.py
```

---

## Workflow

1. Paste target DNA sequence
2. Enter insert sequence
3. Configure:

   * Spacer length
   * RTT length
   * PBS length
   * Nick offset
   * Scaffold sequences
   * PAM definitions
4. Click **Run scan**
5. Explore:

   * Summary counts
   * Lollipop visualization
   * Table preview
6. Download Excel file

---

## Biological Notes

* Benchmark system assumes SpCas9-style nicking logic.
* PAM scanning supports full IUPAC degeneracy.
* RTT and PBS orientation follows standard prime editing extension design.
* Overlap classification is based strictly on shared PAM genomic positions.

This tool does not predict editing efficiency. It is a design and visualization platform.

