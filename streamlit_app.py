import io
import pandas as pd
import streamlit as st
import importlib.util
from pathlib import Path
import plotly.express as px
import numpy as np

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]",
    "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]",
    "N": "[ACGT]",
}

def normalize_seq(s: str) -> str:
    """Uppercase and remove whitespace/newlines."""
    return "".join((s or "").split()).upper()

def warn_if_invalid(seq_raw: str, allowed: set[str], label: str):
    s = normalize_seq(seq_raw)
    bad = sorted(set([ch for ch in s if ch not in allowed]))
    if bad:
        st.warning(f"⚠️ {label}: contains invalid character(s): {', '.join(bad)}")
    return s  # return normalized (optional convenience)

# Put app.py next to peg_scan_multi_v3.py
MODULE_PATH = Path(__file__).parent / "peg_scan_multi_v3.py"

@st.cache_resource
def load_scanner_module():
    spec = importlib.util.spec_from_file_location("peg_scan_multi", str(MODULE_PATH))
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod

scanner = load_scanner_module()

SPCAS9_SCAFFOLD = (
    "GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGC"
)

def run_scan(
    seq: str,
    insertion: str,
    rtt: int,
    pbs: int,
    nick_from_pam: int,
    bench_pam: str,
    novel_pam: str,
    bench_spacer: int,
    novel_spacer: int,
    bench_scaffold: str,
    novel_scaffold: str,
    protect_n: int,
    pe7: bool,
):
    # Normalize inputs using your module utilities
    seq_plus = scanner.clean_dna(seq)
    insertion = scanner.clean_dna(insertion)

    bench_pam = bench_pam.upper().strip()
    novel_pam = novel_pam.upper().strip()

    bench_scaffold = scanner.clean_dna(bench_scaffold)
    novel_scaffold = scanner.clean_dna(novel_scaffold)

    seq_minus = scanner.revcomp_dna(seq_plus)

    # Overlap keys
    bench_keys = scanner.index_hit_keys(seq_plus, bench_pam)
    novel_keys = scanner.index_hit_keys(seq_plus, novel_pam)
    overlap_keys = bench_keys.intersection(novel_keys)

    bench_only = bench_keys - overlap_keys
    novel_only = novel_keys - overlap_keys

    overlap_key_list = sorted(list(overlap_keys), key=lambda k: (k[0], k[1]))
    overlap_name_map = {k: f"overlap{i+1}" for i, k in enumerate(overlap_key_list)}

    def cat_for(key):
        if key in overlap_keys:
            return "overlap"
        if key in bench_only:
            return "benchmark_only"
        if key in novel_only:
            return "novel_only"
        return "unknown"

    def ov_name_for(key):
        return overlap_name_map.get(key, "")

    hits = []

    # BENCH
    bench_len = len(bench_pam)
    for pam_start_plus, _ in scanner.scan_pams_overlapping(seq_plus, bench_pam):
        key = ("+", pam_start_plus)
        h = scanner.make_hit_plus(
            seq_plus_dna=seq_plus,
            pam_start_plus=pam_start_plus,
            pam_len=bench_len,
            insertion_dna=insertion,
            spacer_len=bench_spacer,
            nick_from_pam=nick_from_pam,
            rtt_len=rtt,
            pbs_len=pbs,
            scaffold_dna=bench_scaffold,
            pam_name=bench_pam,
            cas_label="BENCH",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=pe7,
            protect_n=protect_n,
        )
        if h:
            hits.append(h)

    for pam_start_minus, _ in scanner.scan_pams_overlapping(seq_minus, bench_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + bench_len)
        key = ("-", pam_start_plus)
        h = scanner.make_hit_minus(
            seq_plus_dna=seq_plus,
            seq_minus_dna=seq_minus,
            pam_start_minus=pam_start_minus,
            pam_len=bench_len,
            insertion_dna=insertion,
            spacer_len=bench_spacer,
            nick_from_pam=nick_from_pam,
            rtt_len=rtt,
            pbs_len=pbs,
            scaffold_dna=bench_scaffold,
            pam_name=bench_pam,
            cas_label="BENCH",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=pe7,
            protect_n=protect_n,
        )
        if h:
            hits.append(h)

    # NOVEL
    novel_len = len(novel_pam)
    for pam_start_plus, _ in scanner.scan_pams_overlapping(seq_plus, novel_pam):
        key = ("+", pam_start_plus)
        h = scanner.make_hit_plus(
            seq_plus_dna=seq_plus,
            pam_start_plus=pam_start_plus,
            pam_len=novel_len,
            insertion_dna=insertion,
            spacer_len=novel_spacer,
            nick_from_pam=nick_from_pam,
            rtt_len=rtt,
            pbs_len=pbs,
            scaffold_dna=novel_scaffold,
            pam_name=novel_pam,
            cas_label="NOVEL",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=pe7,
            protect_n=protect_n,
        )
        if h:
            hits.append(h)

    for pam_start_minus, _ in scanner.scan_pams_overlapping(seq_minus, novel_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + novel_len)
        key = ("-", pam_start_plus)
        h = scanner.make_hit_minus(
            seq_plus_dna=seq_plus,
            seq_minus_dna=seq_minus,
            pam_start_minus=pam_start_minus,
            pam_len=novel_len,
            insertion_dna=insertion,
            spacer_len=novel_spacer,
            nick_from_pam=nick_from_pam,
            rtt_len=rtt,
            pbs_len=pbs,
            scaffold_dna=novel_scaffold,
            pam_name=novel_pam,
            cas_label="NOVEL",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=pe7,
            protect_n=protect_n,
        )
        if h:
            hits.append(h)

    hits.sort(key=lambda x: (x.cas_label, x.pam_start_plus))

    summary = {
        "n_rows": len(hits),
        "bench_sites": len(bench_keys),
        "novel_sites": len(novel_keys),
        "overlap_sites": len(overlap_keys),
    }
    return hits, summary


# ---------------- UI ----------------
st.set_page_config(page_title="Two-PAM pegRNA Scanner", layout="wide")
st.title("Two-PAM pegRNA Scanner")

# Row 1: Target DNA sequence (full width)
st.subheader("Target DNA sequence")
seq = st.text_area(
    "",
    height=120,
    placeholder="Paste target DNA sequence here (A/C/G/T).",
    label_visibility="collapsed",
)
_ = warn_if_invalid(seq, allowed=set("ATCG"), label="Expects A/T/C/G only")

# Row: Insert / RTT / PBS (3 columns)
c1, c2, c3 = st.columns(3)
with c1:
    insertion = st.text_input("Insert sequence", value="", placeholder="e.g., ATG...")
with c2:
    rtt = st.number_input("RTT length", min_value=1, max_value=200, value=15)
with c3:
    pbs = st.number_input("PBS length", min_value=1, max_value=200, value=15)
_ = warn_if_invalid(insertion, allowed=set("ATCG"), label="Expects A/T/C/G only")
# Row: Nick / ChemMod / PE7 (3 columns)
c1, c2, c3 = st.columns(3)
with c1:
    nick_from_pam = st.number_input("Nick from PAM", min_value=0, max_value=50, value=3)
with c2:
    protect_n = st.number_input(
        "ChemMod",
        min_value=0,
        max_value=20,
        value=3,
        help="Number of bases to chemically protect at the oligo ends in the IDT-style format (implemented as protect_n in the script).",
    )
with c3:
    pe7 = st.toggle(
        "PE7 option",
        value=True,
        help="If enabled, appends the PE7 tail (e.g., UUUUUU) and shifts 3' modifications according to the script's PE7 behavior.",
    )

# Benchmark vs Novel headers
c1, c2 = st.columns(2)
with c1:
    st.markdown("### Benchmark",
    help="The benchmark SpCas9 with its PAM and stanadard scaffold.")
with c2:
    st.markdown("### Novel")

# Row: Scaffold
c1, c2 = st.columns(2)
with c1:
    bench_scaffold = st.text_area(
        "Benchmark scaffold",
        value=SPCAS9_SCAFFOLD,
        height=120,
        help="Default is SpCas9 standard scaffold.",
    )
    _ = warn_if_invalid(bench_scaffold, allowed=set("AUCGT"), label="Expects A/U/C/G/T only")

with c2:
    novel_scaffold = st.text_area(
        "Novel scaffold",
        value="",
        height=120,
        placeholder="User should paste the novel Cas scaffold here",
        help="Scaffold sequence for the novel Cas system (expects A/U/C/G/T).",
    )
    _ = warn_if_invalid(novel_scaffold, allowed=set("AUCGT"), label="Expects A/U/C/G/T only")

# Row: PAM
c1, c2 = st.columns(2)
with c1:
    bench_pam = st.text_input("Benchmark PAM", value="NGG")
    iupac_allowed = set(IUPAC.keys())
    _ = warn_if_invalid(
        bench_pam,
        allowed=iupac_allowed,
        label="Expects IUPAC codes only  \n"
            "IUPAC reference: https://www.bioinformatics.org/sms/iupac.html  \n"
    )

with c2:
    novel_pam = st.text_input(
        "Novel PAM",
        value="",
        placeholder="Paste novel PAM DNA sequence here (e.g., NNNRRT)"
    )
    iupac_allowed = set(IUPAC.keys())
    _ = warn_if_invalid(
        novel_pam,
        allowed=iupac_allowed,
        label="Expects IUPAC codes only  \n"
            "IUPAC reference: https://www.bioinformatics.org/sms/iupac.html  \n"
    )

# Row: Spacer length
c1, c2 = st.columns(2)
with c1:
    bench_spacer = st.number_input("Benchmark spacer length", min_value=1, max_value=60, value=20)
with c2:
    novel_spacer = st.number_input("Novel spacer length", min_value=1, max_value=60, value=20)



PE7_TAIL_LEN = 6

def seq_len(s: str) -> int:
    return len("".join((s or "").split()))


# --- length preview row ---
c1, c2 = st.columns(2)
with c1:
    bench_full_len = (
        int(bench_spacer)
        + seq_len(bench_scaffold)
        + seq_len(insertion)
        + int(rtt)
        + int(pbs)
        + (PE7_TAIL_LEN if pe7 else 0)
    )
    st.caption(f"Full pegRNA length (nt): **{bench_full_len}**")

with c2:
    novel_full_len = (
        int(novel_spacer)
        + seq_len(novel_scaffold)
        + seq_len(insertion)
        + int(rtt)
        + int(pbs)
        + (PE7_TAIL_LEN if pe7 else 0)
    )
    st.caption(f"Full pegRNA length (nt): **{novel_full_len}**")

st.divider()

run = st.button("Run scan", type="primary")

if run:
    errors = []
    if not seq.strip():
        errors.append("Target DNA sequence is required.")
    if not insertion.strip():
        errors.append("Insert sequence is required.")
    if not bench_scaffold.strip():
        errors.append("Benchmark scaffold is required.")
    if not novel_pam.strip():
        errors.append("Novel PAM is required.")
    if not novel_scaffold.strip():
        errors.append("Novel scaffold is required.")

    if errors:
        st.error("Please fix the following:\n- " + "\n- ".join(errors))
    else:
        with st.spinner("Scanning PAMs and building pegRNAs..."):
            hits, summary = run_scan(
                seq=seq,
                insertion=insertion,
                rtt=int(rtt),
                pbs=int(pbs),
                nick_from_pam=int(nick_from_pam),
                bench_pam=bench_pam,
                novel_pam=novel_pam,
                bench_spacer=int(bench_spacer),
                novel_spacer=int(novel_spacer),
                bench_scaffold=bench_scaffold,
                novel_scaffold=novel_scaffold,
                protect_n=int(protect_n),
                pe7=bool(pe7),
            )

        # Convert hits -> DataFrame
        df = pd.DataFrame([h.__dict__ for h in hits])

        # Build XLSX in memory
        xlsx_buf = io.BytesIO()
        with pd.ExcelWriter(xlsx_buf, engine="openpyxl") as writer:
            df.to_excel(writer, index=False, sheet_name="peg_candidates")

        # --------- NEW: persist results + workbook in session state ---------
        st.session_state["df_results"] = df
        st.session_state["summary"] = summary
        st.session_state["xlsx_bytes"] = xlsx_buf.getvalue()

        # Initialize filter state once (or reset to all after rerun scan)
        all_cats = ["benchmark_only", "novel_only", "overlap"]
        st.session_state["cat_filter"] = all_cats


# ===================== Results section lives outside `if run` =====================
if "df_results" in st.session_state:
    df = st.session_state["df_results"]
    summary = st.session_state.get("summary", {})

    bench_rows = int((df["cas_label"] == "BENCH").sum()) if "cas_label" in df.columns else 0
    novel_rows = int((df["cas_label"] == "NOVEL").sum()) if "cas_label" in df.columns else 0

    # Unique overlap *sites* (not rows): count unique overlap_name values (excluding empty)
    if "overlap_name" in df.columns:
        overlap_sites = int(df.loc[df["overlap_name"].astype(str).str.len() > 0, "overlap_name"].nunique())
    else:
        overlap_sites = 0

    total_rows = len(df)

    st.success(
        f"{total_rows} rows | "
        f"Benchmark rows: {bench_rows} | "
        f"Novel rows: {novel_rows} | "
        f"Overlap sites: {overlap_sites}"
    )

    # Download button BEFORE preview/plot (from cached bytes)
    if "xlsx_bytes" in st.session_state:
        st.download_button(
            label="Download Excel (.xlsx)",
            data=st.session_state["xlsx_bytes"],
            file_name="peg_candidates_multi.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )

    st.subheader("PAM-site lollipop view")

    # Color map
    color_map = {
        "benchmark_only": "#1f77b4",
        "novel_only": "#ff7f0e",
        "overlap": "#2ca02c",
    }
    all_cats = list(color_map.keys())

    # Initialize filter state once (BEFORE widget is created)
    if "cat_filter" not in st.session_state:
        st.session_state["cat_filter"] = all_cats

    cats = st.multiselect(
        "Show categories (clearing shows all)",
        options=all_cats,
        key="cat_filter",
    )

    # If user clears selection, treat as "show all"
    cats_effective = cats if len(cats) > 0 else all_cats

    # 1-based coordinate for display
    df_plot = df.copy()
    df_plot["pos_1based"] = df_plot["pam_start_plus"] + 1

    # + strand up, - strand down
    df_plot["y_sign"] = df_plot["strand"].map({"+": 1, "-": -1}).fillna(0)

    # Make NOVEL shorter than BENCH so overlap doesn't perfectly stack
    height_map = {"BENCH": 1.0, "NOVEL": 0.5}
    df_plot["height"] = df_plot["cas_label"].map(height_map).fillna(0.85)

    df_plot["y"] = df_plot["y_sign"] * df_plot["height"]

    # de-overlap identical positions by adding small jitter
    rng = np.random.default_rng(0)
    df_plot["y_jitter"] = df_plot["y"] + rng.normal(0, 0.04, size=len(df_plot))

    # Apply filter
    df_plot = df_plot[df_plot["category"].isin(cats_effective)]

    # Nice ordering for legend
    cat_order = ["benchmark_only", "novel_only", "overlap"]
    df_plot["category"] = pd.Categorical(df_plot["category"], categories=cat_order, ordered=True)

    # Build plot: stems + points
    fig = px.scatter(
        df_plot,
        x="pos_1based",
        y="y_jitter",
        color="category",
        color_discrete_map=color_map,
        hover_data={
            "cas_label": True,
            "strand": True,
            "pos_1based": True,
            "pam_name": True,
            "pam_seq_plus": True,
            "spacer": True,
            "spacer_len": True,
            "nick_plus": True,
            "overlap_name": True,
            "y_jitter": False,
            "pam_start_plus": False,
        },
    )

    # Add lollipop stems (vertical lines from 0 to point)
    for _, r in df_plot.iterrows():
        fig.add_shape(
            type="line",
            x0=r["pos_1based"],
            x1=r["pos_1based"],
            y0=0,
            y1=r["y_jitter"],
            line=dict(width=1),
            opacity=0.5,
        )

    fig.update_traces(marker=dict(size=10, line=dict(width=0.5)))
    fig.update_layout(
        height=300,
        xaxis_title="Target position (1-based PAM start)",
        yaxis_title="Strand",
        xaxis=dict(
            gridcolor="lightgray",
            tickfont=dict(color="black"),
            title_font=dict(color="black"),
            linecolor="black",
            showline=True,
        ),
        yaxis=dict(
            tickmode="array",
            tickvals=[-1, 1],
            ticktext=["− strand", "+ strand"],
            range=[-1.35, 1.35],
            zeroline=True,
            zerolinewidth=2,
            gridcolor="lightgray",
            tickfont=dict(color="black"),
            title_font=dict(color="black"),
            linecolor="black",
            showline=True,
        ),
        legend=dict(
            font=dict(color="black"),
            title_font=dict(color="black"),
        ),
        font=dict(color="black"),
        plot_bgcolor="white",
        paper_bgcolor="white",
        margin=dict(l=20, r=20, t=10, b=20),
    )

    # Helpful axis range
    target_len = len("".join((seq or "").split()))
    if target_len > 0:
        fig.update_xaxes(range=[1, target_len])

    st.plotly_chart(fig, use_container_width=True)

    st.subheader("Results preview")
    st.dataframe(df, use_container_width=True, height=520)

st.caption("Run with: streamlit run app.py (place app.py next to peg_scan_multi_v3.py)")