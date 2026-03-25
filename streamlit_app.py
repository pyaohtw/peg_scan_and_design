import csv
import io
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import importlib.util
import pandas as pd
import plotly.express as px
import streamlit as st

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]",
    "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]",
    "N": "[ACGT]",
}

MODULE_PATH = Path(__file__).parent / "peg_scan_multi_v3_updated.py"
SPCAS9_SCAFFOLD = (
    "GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGC"
)
PE7_TAIL_LEN = 6


@st.cache_resource

def load_scanner_module():
    spec = importlib.util.spec_from_file_location("peg_scan_multi", str(MODULE_PATH))
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


scanner = load_scanner_module()


def normalize_seq(s: str) -> str:
    return "".join((s or "").split()).upper()



def warn_if_invalid(seq_raw: str, allowed: set[str], label: str):
    s = normalize_seq(seq_raw)
    bad = sorted({ch for ch in s if ch not in allowed})
    if bad:
        st.warning(f"⚠️ {label}: contains invalid character(s): {', '.join(bad)}")
    return s



def parse_rtt_lengths(text: str) -> List[int]:
    vals: List[int] = []
    for part in str(text).split(","):
        part = part.strip()
        if not part:
            continue
        vals.append(int(part))
    vals = sorted(set(vals))
    if not vals:
        raise ValueError("Please enter at least one RTT length.")
    return vals



def reorder_output_columns(df: pd.DataFrame) -> pd.DataFrame:
    desired_block = [
        "spcas9_rtt_no_c_rule_applied",
        "spcas9_rtt_no_c_rule_satisfied",
        "rtt_len",
        "ins_len",
        "pbs_len",
        "rnadna_tm",
    ]

    cols = list(df.columns)
    present_block = [c for c in desired_block if c in cols]
    remaining = [c for c in cols if c not in present_block]

    anchor = "nick_plus" if "nick_plus" in remaining else None
    if anchor is not None:
        idx = remaining.index(anchor) + 1
        new_cols = remaining[:idx] + present_block + remaining[idx:]
    else:
        new_cols = remaining + present_block

    if "input_id" in new_cols and "strand" in new_cols:
        new_cols.remove("input_id")
        strand_idx = new_cols.index("strand")
        new_cols.insert(strand_idx, "input_id")

    for drop_col in ["input_spacer", "normalized_spacer"]:
        if drop_col in new_cols:
            new_cols.remove(drop_col)

    if "genscript_seq" in new_cols and "idt_seq" in new_cols:
        new_cols.remove("genscript_seq")
        idt_idx = new_cols.index("idt_seq")
        new_cols.insert(idt_idx, "genscript_seq")

    return df[new_cols]



def seq_len(s: str) -> int:
    return len("".join((s or "").split()))



def normalize_spacer_for_matching(spacer_raw: str) -> Tuple[Optional[str], Optional[str]]:
    spacer = normalize_seq(spacer_raw)
    if not spacer:
        return None, "Empty spacer"
    bad = sorted({ch for ch in spacer if ch not in set("ATCGU")})
    if bad:
        return None, f"Invalid character(s): {', '.join(bad)}"
    return spacer.replace("U", "T"), None



def parse_pasted_spacers(text: str) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    for raw_line in (text or "").splitlines():
        line = raw_line.strip()
        if not line:
            continue

        if "\t" in line:
            parts = [p.strip() for p in line.split("\t") if p.strip()]
        elif "," in line:
            parts = [p.strip() for p in next(csv.reader([line])) if p.strip()]
        else:
            parts = [p.strip() for p in line.split() if p.strip()]

        if len(parts) < 2:
            continue

        if len(parts) >= 2 and parts[0].strip().lower() == "id" and parts[1].strip().lower() == "spacer":
            continue

        rows.append({"input_id": parts[0], "input_spacer": parts[1]})
    return rows



def pam_matches(seq_fragment: str, pam: str) -> bool:
    pattern = scanner.pam_to_regex(pam)
    return re.fullmatch(pattern, seq_fragment.upper()) is not None



def find_valid_spacer_sites(seq_plus: str, spacer_dna: str, spacer_len: int, pam: str) -> List[Dict[str, object]]:
    seq_plus = scanner.clean_dna(seq_plus)
    seq_minus = scanner.revcomp_dna(seq_plus)
    pam = pam.upper().strip()
    pam_len = len(pam)
    n = len(seq_plus)
    hits: List[Dict[str, object]] = []

    pattern = re.compile(rf"(?=({re.escape(spacer_dna)}))", flags=re.IGNORECASE)

    for m in pattern.finditer(seq_plus):
        spacer_start = m.start()
        pam_start_plus = spacer_start + spacer_len
        if pam_start_plus + pam_len > n:
            continue
        pam_seq = seq_plus[pam_start_plus:pam_start_plus + pam_len]
        if pam_matches(pam_seq, pam):
            hits.append(
                {
                    "strand": "+",
                    "pam_start_plus": pam_start_plus,
                    "pam_start_minus": None,
                    "spacer_start_plus": spacer_start,
                    "position_1based": spacer_start + 1,
                }
            )

    for m in pattern.finditer(seq_minus):
        spacer_start_minus = m.start()
        pam_start_minus = spacer_start_minus + spacer_len
        if pam_start_minus + pam_len > len(seq_minus):
            continue
        pam_seq = seq_minus[pam_start_minus:pam_start_minus + pam_len]
        if pam_matches(pam_seq, pam):
            pam_start_plus = n - (pam_start_minus + pam_len)
            hits.append(
                {
                    "strand": "-",
                    "pam_start_plus": pam_start_plus,
                    "pam_start_minus": pam_start_minus,
                    "spacer_start_plus": n - (spacer_start_minus + spacer_len),
                    "position_1based": pam_start_plus - spacer_len + 1,
                }
            )

    return hits



def run_scan_mode(
    seq: str,
    insertion: str,
    rtt_lengths: List[int],
    pbs_mode: str,
    fixed_pbs_len: Optional[int],
    pbs_expand: int,
    enforce_spcas9_rtt_no_5prime_c: bool,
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
    seq_plus = scanner.clean_dna(seq)
    insertion = scanner.clean_dna(insertion)
    bench_pam = bench_pam.upper().strip()
    novel_pam = novel_pam.upper().strip()
    bench_scaffold = scanner.clean_dna(bench_scaffold)
    novel_scaffold = scanner.clean_dna(novel_scaffold)
    seq_minus = scanner.revcomp_dna(seq_plus)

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

    bench_len = len(bench_pam)
    for pam_start_plus, _ in scanner.scan_pams_overlapping(seq_plus, bench_pam):
        key = ("+", pam_start_plus)
        hits.extend(
            scanner.make_hit_plus(
                seq_plus_dna=seq_plus,
                pam_start_plus=pam_start_plus,
                pam_len=bench_len,
                insertion_dna=insertion,
                spacer_len=bench_spacer,
                nick_from_pam=nick_from_pam,
                rtt_lengths=rtt_lengths,
                pbs_mode=pbs_mode,
                fixed_pbs_len=fixed_pbs_len,
                pbs_expand=pbs_expand,
                scaffold_dna=bench_scaffold,
                pam_name=bench_pam,
                cas_label="BENCH",
                category=cat_for(key),
                overlap_name=ov_name_for(key),
                pe7=pe7,
                protect_n=protect_n,
                enforce_spcas9_rtt_no_5prime_c=enforce_spcas9_rtt_no_5prime_c,
            )
        )

    for pam_start_minus, _ in scanner.scan_pams_overlapping(seq_minus, bench_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + bench_len)
        key = ("-", pam_start_plus)
        hits.extend(
            scanner.make_hit_minus(
                seq_plus_dna=seq_plus,
                seq_minus_dna=seq_minus,
                pam_start_minus=pam_start_minus,
                pam_len=bench_len,
                insertion_dna=insertion,
                spacer_len=bench_spacer,
                nick_from_pam=nick_from_pam,
                rtt_lengths=rtt_lengths,
                pbs_mode=pbs_mode,
                fixed_pbs_len=fixed_pbs_len,
                pbs_expand=pbs_expand,
                scaffold_dna=bench_scaffold,
                pam_name=bench_pam,
                cas_label="BENCH",
                category=cat_for(key),
                overlap_name=ov_name_for(key),
                pe7=pe7,
                protect_n=protect_n,
                enforce_spcas9_rtt_no_5prime_c=enforce_spcas9_rtt_no_5prime_c,
            )
        )

    novel_len = len(novel_pam)
    for pam_start_plus, _ in scanner.scan_pams_overlapping(seq_plus, novel_pam):
        key = ("+", pam_start_plus)
        hits.extend(
            scanner.make_hit_plus(
                seq_plus_dna=seq_plus,
                pam_start_plus=pam_start_plus,
                pam_len=novel_len,
                insertion_dna=insertion,
                spacer_len=novel_spacer,
                nick_from_pam=nick_from_pam,
                rtt_lengths=rtt_lengths,
                pbs_mode=pbs_mode,
                fixed_pbs_len=fixed_pbs_len,
                pbs_expand=pbs_expand,
                scaffold_dna=novel_scaffold,
                pam_name=novel_pam,
                cas_label="NOVEL",
                category=cat_for(key),
                overlap_name=ov_name_for(key),
                pe7=pe7,
                protect_n=protect_n,
            )
        )

    for pam_start_minus, _ in scanner.scan_pams_overlapping(seq_minus, novel_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + novel_len)
        key = ("-", pam_start_plus)
        hits.extend(
            scanner.make_hit_minus(
                seq_plus_dna=seq_plus,
                seq_minus_dna=seq_minus,
                pam_start_minus=pam_start_minus,
                pam_len=novel_len,
                insertion_dna=insertion,
                spacer_len=novel_spacer,
                nick_from_pam=nick_from_pam,
                rtt_lengths=rtt_lengths,
                pbs_mode=pbs_mode,
                fixed_pbs_len=fixed_pbs_len,
                pbs_expand=pbs_expand,
                scaffold_dna=novel_scaffold,
                pam_name=novel_pam,
                cas_label="NOVEL",
                category=cat_for(key),
                overlap_name=ov_name_for(key),
                pe7=pe7,
                protect_n=protect_n,
            )
        )

    hits.sort(key=lambda x: (x.cas_label, x.pam_start_plus, x.strand, x.spacer, x.rtt_len, x.pbs_len))
    summary = {
        "n_rows": len(hits),
        "bench_sites": len(bench_keys),
        "novel_sites": len(novel_keys),
        "overlap_sites": len(overlap_keys),
        "mode": "scan",
    }
    return [h.__dict__ for h in hits], summary, None



def run_pasted_spacer_mode(
    seq: str,
    pasted_spacers_text: str,
    insertion: str,
    rtt_lengths: List[int],
    pbs_mode: str,
    fixed_pbs_len: Optional[int],
    pbs_expand: int,
    nick_from_pam: int,
    pam: str,
    scaffold: str,
    protect_n: int,
    pe7: bool,
    enforce_spcas9_rtt_no_5prime_c: bool,
):
    seq_plus = scanner.clean_dna(seq)
    insertion = scanner.clean_dna(insertion)
    pam = pam.upper().strip()
    scaffold = scanner.clean_dna(scaffold)
    seq_minus = scanner.revcomp_dna(seq_plus)

    parsed_rows = parse_pasted_spacers(pasted_spacers_text)
    status_rows: List[Dict[str, object]] = []
    result_rows: List[Dict[str, object]] = []

    for entry in parsed_rows:
        input_id = str(entry["input_id"]).strip()
        input_spacer = str(entry["input_spacer"]).strip()
        spacer_dna, err = normalize_spacer_for_matching(input_spacer)

        if err:
            status_rows.append(
                {
                    "input_id": input_id,
                    "input_spacer": input_spacer,
                    "normalized_spacer": None,
                    "status": "invalid_characters",
                    "detail": err,
                }
            )
            continue

        spacer_len = len(spacer_dna)

        valid_sites = find_valid_spacer_sites(seq_plus, spacer_dna, spacer_len, pam)
        if len(valid_sites) == 0:
            status_rows.append(
                {
                    "input_id": input_id,
                    "input_spacer": input_spacer,
                    "normalized_spacer": spacer_dna,
                    "status": "not_found_or_pam_mismatch",
                    "detail": "No unique perfect spacer+PAM match found on the amplicon",
                }
            )
            continue

        if len(valid_sites) > 1:
            status_rows.append(
                {
                    "input_id": input_id,
                    "input_spacer": input_spacer,
                    "normalized_spacer": spacer_dna,
                    "status": "multiple_matches",
                    "detail": f"Matched {len(valid_sites)} valid spacer+PAM sites on the amplicon",
                }
            )
            continue

        site = valid_sites[0]
        status_rows.append(
            {
                "input_id": input_id,
                "input_spacer": input_spacer,
                "normalized_spacer": spacer_dna,
                "status": "valid",
                "detail": f"{site['strand']} strand, spacer start {site['position_1based']} (1-based)",
            }
        )

        if site["strand"] == "+":
            site_hits = scanner.make_hit_plus(
                seq_plus_dna=seq_plus,
                pam_start_plus=int(site["pam_start_plus"]),
                pam_len=len(pam),
                insertion_dna=insertion,
                spacer_len=spacer_len,
                nick_from_pam=int(nick_from_pam),
                rtt_lengths=rtt_lengths,
                pbs_mode=pbs_mode,
                fixed_pbs_len=fixed_pbs_len,
                pbs_expand=int(pbs_expand),
                scaffold_dna=scaffold,
                pam_name=pam,
                cas_label="USER",
                category="user_spacer",
                overlap_name="",
                pe7=pe7,
                protect_n=int(protect_n),
                enforce_spcas9_rtt_no_5prime_c=bool(enforce_spcas9_rtt_no_5prime_c),
            )
        else:
            site_hits = scanner.make_hit_minus(
                seq_plus_dna=seq_plus,
                seq_minus_dna=seq_minus,
                pam_start_minus=int(site["pam_start_minus"]),
                pam_len=len(pam),
                insertion_dna=insertion,
                spacer_len=spacer_len,
                nick_from_pam=int(nick_from_pam),
                rtt_lengths=rtt_lengths,
                pbs_mode=pbs_mode,
                fixed_pbs_len=fixed_pbs_len,
                pbs_expand=int(pbs_expand),
                scaffold_dna=scaffold,
                pam_name=pam,
                cas_label="USER",
                category="user_spacer",
                overlap_name="",
                pe7=pe7,
                protect_n=int(protect_n),
                enforce_spcas9_rtt_no_5prime_c=bool(enforce_spcas9_rtt_no_5prime_c),
            )

        for hit in site_hits:
            row = dict(hit.__dict__)
            row["input_id"] = input_id
            row["input_spacer"] = input_spacer
            row["normalized_spacer"] = spacer_dna
            result_rows.append(row)

    status_df = pd.DataFrame(status_rows)
    result_df = pd.DataFrame(result_rows)
    if not result_df.empty:
        for col in ["category", "overlap_name", "cas_label"]:
            if col in result_df.columns:
                result_df = result_df.drop(columns=col)

    summary = {
        "n_rows": len(result_rows),
        "n_input_spacers": len(parsed_rows),
        "n_valid_spacers": int((status_df["status"] == "valid").sum()) if not status_df.empty else 0,
        "n_failed_spacers": int((status_df["status"] != "valid").sum()) if not status_df.empty else 0,
        "mode": "pasted",
    }
    return result_df.to_dict("records"), summary, status_df



def build_plot_df(df: pd.DataFrame, design_mode: str) -> pd.DataFrame:
    if df.empty:
        return df

    if design_mode == "scan":
        plot_df = df.copy()
        plot_df["pos_1based"] = plot_df["pam_start_plus"] + 1
        group_cols = [
            "category",
            "cas_label",
            "strand",
            "pam_name",
            "pam_seq_plus",
            "spacer",
            "pam_start_plus",
            "pos_1based",
            "overlap_name",
        ]
        grouped = (
            plot_df.groupby(group_cols, dropna=False)
            .size()
            .reset_index(name="n_designs")
        )
        grouped["spacer_ids"] = ""
        grouped["y"] = grouped.apply(
            lambda row: 1.0 if row["cas_label"] == "BENCH" and row["strand"] == "+"
            else 0.5 if row["cas_label"] == "NOVEL" and row["strand"] == "+"
            else -1.0 if row["cas_label"] == "BENCH" and row["strand"] == "-"
            else -0.5,
            axis=1,
        )
        return grouped

    plot_df = df.copy()
    plot_df["pos_1based"] = plot_df["pam_start_plus"] + 1
    group_cols = [
        "strand",
        "pam_name",
        "pam_seq_plus",
        "spacer",
        "pam_start_plus",
        "pos_1based",
    ]
    grouped = (
        plot_df.groupby(group_cols, dropna=False)
        .agg(
            n_designs=("spacer", "size"),
            spacer_ids=("input_id", lambda x: ", ".join(sorted({str(v) for v in x if pd.notna(v)}))),
        )
        .reset_index()
    )
    grouped["y"] = grouped["strand"].map({"+": 1.0, "-": -1.0}).fillna(0.0)
    return grouped



def render_plot(df: pd.DataFrame, design_mode: str, target_len: int):
    st.subheader("Spacer-position view")
    plot_df = build_plot_df(df, design_mode)

    if plot_df.empty:
        st.info("No rows to plot.")
        return

    if design_mode == "scan":
        color_map = {
            "benchmark_only": "#1f77b4",
            "novel_only": "#ff7f0e",
            "overlap": "#2ca02c",
        }
        all_cats = list(color_map.keys())
        if "cat_filter" not in st.session_state:
            st.session_state["cat_filter"] = all_cats
        cats = st.multiselect("Show categories (clearing shows all)", options=all_cats, key="cat_filter")
        cats_effective = cats if cats else all_cats
        plot_df = plot_df[plot_df["category"].isin(cats_effective)].copy()
        if plot_df.empty:
            st.info("No rows to plot for the currently selected categories.")
            return
        fig = px.scatter(
            plot_df,
            x="pos_1based",
            y="y",
            color="category",
            color_discrete_map=color_map,
            hover_data={
                "cas_label": True,
                "strand": True,
                "pam_name": True,
                "pam_seq_plus": True,
                "pos_1based": True,
                "spacer": True,
                "overlap_name": True,
                "n_designs": True,
                "spacer_ids": False,
                "y": False,
            },
            labels={"pos_1based": "PAM start (+ strand, 1-based)", "y": "strand / system"},
            height=420,
        )
        for _, row in plot_df.iterrows():
            fig.add_shape(
                type="line",
                x0=row["pos_1based"],
                x1=row["pos_1based"],
                y0=0,
                y1=row["y"],
                line=dict(color=color_map.get(row["category"], "black"), width=1),
            )
        fig.update_yaxes(
            tickmode="array",
            tickvals=[-1.0, -0.5, 0.5, 1.0],
            ticktext=["BENCH (-)", "NOVEL (-)", "NOVEL (+)", "BENCH (+)"],
            range=[-1.25, 1.25],
            zeroline=True,
            zerolinewidth=1,
            zerolinecolor="black",
            color="black",
            linecolor="black",
            tickfont=dict(color="black"),
            title_font=dict(color="black"),
        )
    else:
        fig = px.scatter(
            plot_df,
            x="pos_1based",
            y="y",
            color="strand",
            color_discrete_map={"+": "#1f77b4", "-": "#d62728"},
            hover_data={
                "spacer_ids": True,
                "strand": True,
                "pam_name": True,
                "pam_seq_plus": True,
                "pos_1based": True,
                "spacer": True,
                "n_designs": True,
                "y": False,
            },
            labels={"pos_1based": "PAM start (+ strand, 1-based)", "y": "strand"},
            height=420,
        )
        for _, row in plot_df.iterrows():
            fig.add_shape(
                type="line",
                x0=row["pos_1based"],
                x1=row["pos_1based"],
                y0=0,
                y1=row["y"],
                line=dict(color="#1f77b4" if row["strand"] == "+" else "#d62728", width=1),
            )
        fig.update_yaxes(
            tickmode="array",
            tickvals=[-1.0, 1.0],
            ticktext=["- strand", "+ strand"],
            range=[-1.25, 1.25],
            zeroline=True,
            zerolinewidth=1,
            zerolinecolor="black",
            color="black",
            linecolor="black",
            tickfont=dict(color="black"),
            title_font=dict(color="black"),
        )

    fig.update_traces(marker=dict(size=9, line=dict(color="black", width=0.6)))
    fig.update_xaxes(showgrid=False, color="black", linecolor="black", tickfont=dict(color="black"), title_font=dict(color="black"), range=[0.5, max(float(target_len) + 0.5, 1.5)])
    fig.update_layout(
        plot_bgcolor="white",
        paper_bgcolor="white",
        font=dict(color="black"),
        hoverlabel=dict(bgcolor="white", font=dict(color="black")),
        legend_title_text="Category" if design_mode == "scan" else "Strand",
        legend=dict(font=dict(color="black"), title=dict(font=dict(color="black"))),
        margin=dict(l=10, r=10, t=10, b=10),
    )
    st.plotly_chart(fig, use_container_width=True)


st.set_page_config(page_title="pegRNA Designer", layout="wide")
st.title("pegRNA Designer")

st.subheader("Target DNA sequence")
seq = st.text_area(
    "",
    height=120,
    placeholder="Paste target DNA sequence here (A/C/G/T).",
    label_visibility="collapsed",
)
_ = warn_if_invalid(seq, allowed=set("ATCG"), label="Expects A/T/C/G only")

design_mode_label = st.radio(
    "Input mode",
    options=["Scan spacers from amplicon", "Use pasted spacer list"],
    horizontal=True,
)
design_mode = "scan" if design_mode_label == "Scan spacers from amplicon" else "pasted"

if design_mode == "pasted":
    pasted_spacers_text = st.text_area(
        "Paste spacer table (2 columns: id spacer)",
        height=150,
        placeholder="id\tspacer\na1\tGGGCCCUUU\na2\tGGAACCTTT",
        help="Supports tab-separated paste from Excel, comma-separated rows, or whitespace-separated fallback.",
    )
else:
    pasted_spacers_text = ""

c1, c2, c3 = st.columns(3)
with c1:
    insertion = st.text_input("Insert sequence", value="", placeholder="e.g., ATG...")
    nick_from_pam = st.number_input("Nick from PAM", min_value=0, max_value=50, value=3)
with c2:
    rtt_lengths_text = st.text_input(
        "RTT lengths",
        value="10,15,24",
        help="Comma-separated RTT lengths, e.g. 10,15,24",
    )
with c3:
    pbs_mode_label = st.radio(
        "PBS selection mode",
        options=["Fixed PBS length", "PBS by Tm"],
        horizontal=False,
    )
    pbs_mode = "fixed" if pbs_mode_label == "Fixed PBS length" else "tm"

_ = warn_if_invalid(insertion, allowed=set("ATCG"), label="Expects A/T/C/G only")

c1, c2, c3 = st.columns(3)
with c1:
    fixed_pbs_len = st.number_input(
        "Fixed PBS length",
        min_value=1,
        max_value=200,
        value=13,
        disabled=(pbs_mode != "fixed"),
    )
with c2:
    pbs_expand = st.number_input(
        "PBS expansion",
        min_value=0,
        max_value=10,
        value=0,
        help="Used only in PBS-by-Tm mode. 0=optimal only, 1=optimal±1, 2=optimal±2, etc.",
        disabled=(pbs_mode != "tm"),
    )
with c3:
    st.caption("Tm mode uses PBS lengths 6–20 nt and selects the PBS closest to 37 °C.")

c1, c2, c3 = st.columns(3)
with c1:
    protect_n = st.number_input(
        "ChemMod",
        min_value=0,
        max_value=20,
        value=3,
        help="Number of bases to chemically protect at the oligo ends in the IDT-style format.",
    )
with c2:
    pe7 = st.toggle(
        "PE7 option",
        value=True,
        help="If enabled, appends the PE7 tail and shifts 3' modifications according to the script's PE7 behavior.",
    )
with c3:
    spcas9_no_5c = st.toggle(
        "SpCas9 RTT no 5' C",
        value=True,
        help="If enabled, each selected SpCas9 RTT is auto-extended until RTT_5to3 does not start with C, if possible.",
    )

if design_mode == "scan":
    c1, c2 = st.columns(2)
    with c1:
        st.markdown("### Benchmark")
        st.caption("The benchmark SpCas9 with its PAM and standard scaffold.")
    with c2:
        st.markdown("### Novel")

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

    c1, c2 = st.columns(2)
    with c1:
        bench_pam = st.text_input("Benchmark PAM", value="NGG")
        _ = warn_if_invalid(bench_pam, allowed=set(IUPAC.keys()), label="Expects IUPAC codes only")
    with c2:
        novel_pam = st.text_input(
            "Novel PAM",
            value="",
            placeholder="Paste novel PAM DNA sequence here (e.g., NNNRRT)",
        )
        _ = warn_if_invalid(novel_pam, allowed=set(IUPAC.keys()), label="Expects IUPAC codes only")

    c1, c2 = st.columns(2)
    with c1:
        bench_spacer = st.number_input("Benchmark spacer length", min_value=1, max_value=60, value=20)
    with c2:
        novel_spacer = st.number_input("Novel spacer length", min_value=1, max_value=60, value=20)
else:
    st.markdown("### User-defined spacers")
    st.caption("Paste spacers directly and use one editable Cas/scaffold/PAM configuration.")
    c1, c2 = st.columns(2)
    with c1:
        user_scaffold = st.text_area(
            "Scaffold",
            value=SPCAS9_SCAFFOLD,
            height=120,
            help="Default is the benchmark SpCas9 scaffold. You may overwrite it.",
        )
        _ = warn_if_invalid(user_scaffold, allowed=set("AUCGT"), label="Expects A/U/C/G/T only")
    with c2:
        user_pam = st.text_input("PAM", value="NGG")
        _ = warn_if_invalid(user_pam, allowed=set(IUPAC.keys()), label="Expects IUPAC codes only")

    parsed_preview_rows = parse_pasted_spacers(pasted_spacers_text)
    inferred_lengths = []
    for _row in parsed_preview_rows:
        _norm, _err = normalize_spacer_for_matching(str(_row.get("input_spacer", "")))
        if _norm and not _err:
            inferred_lengths.append(len(_norm))
    inferred_unique_lengths = sorted(set(inferred_lengths))
    inferred_display_len = inferred_unique_lengths[0] if len(inferred_unique_lengths) == 1 else 0
    st.number_input(
        "Spacer length (inferred)",
        min_value=0,
        max_value=60,
        value=int(inferred_display_len),
        disabled=True,
        help="Automatically inferred from pasted spacer sequences.",
    )
    if len(inferred_unique_lengths) > 1:
        st.caption(f"Detected mixed pasted spacer lengths: {', '.join(str(x) for x in inferred_unique_lengths)}")

try:
    _preview_rtt_lengths = parse_rtt_lengths(rtt_lengths_text)
except Exception:
    _preview_rtt_lengths = [10, 15, 24]

if pbs_mode == "fixed":
    preview_pbs_lengths = [int(fixed_pbs_len)]
else:
    center = 12
    preview_pbs_lengths = list(range(max(6, center - int(pbs_expand)), min(20, center + int(pbs_expand)) + 1))

if design_mode == "scan":
    c1, c2 = st.columns(2)
    with c1:
        bench_full_len_min = int(bench_spacer) + seq_len(bench_scaffold) + seq_len(insertion) + min(_preview_rtt_lengths) + min(preview_pbs_lengths) + (PE7_TAIL_LEN if pe7 else 0)
        bench_full_len_max = int(bench_spacer) + seq_len(bench_scaffold) + seq_len(insertion) + max(_preview_rtt_lengths) + max(preview_pbs_lengths) + (PE7_TAIL_LEN if pe7 else 0)
        st.caption(f"Full pegRNA length (nt): **{bench_full_len_min}–{bench_full_len_max}**")
    with c2:
        novel_full_len_min = int(novel_spacer) + seq_len(novel_scaffold) + seq_len(insertion) + min(_preview_rtt_lengths) + min(preview_pbs_lengths) + (PE7_TAIL_LEN if pe7 else 0)
        novel_full_len_max = int(novel_spacer) + seq_len(novel_scaffold) + seq_len(insertion) + max(_preview_rtt_lengths) + max(preview_pbs_lengths) + (PE7_TAIL_LEN if pe7 else 0)
        st.caption(f"Full pegRNA length (nt): **{novel_full_len_min}–{novel_full_len_max}**")
else:
    _len_min = min(inferred_unique_lengths) if inferred_unique_lengths else 20
    _len_max = max(inferred_unique_lengths) if inferred_unique_lengths else 20
    user_full_len_min = _len_min + seq_len(user_scaffold) + seq_len(insertion) + min(_preview_rtt_lengths) + min(preview_pbs_lengths) + (PE7_TAIL_LEN if pe7 else 0)
    user_full_len_max = _len_max + seq_len(user_scaffold) + seq_len(insertion) + max(_preview_rtt_lengths) + max(preview_pbs_lengths) + (PE7_TAIL_LEN if pe7 else 0)
    st.caption(f"Full pegRNA length (nt): **{user_full_len_min}–{user_full_len_max}**")

st.divider()
run = st.button("Run design", type="primary")

if run:
    errors = []
    if not seq.strip():
        errors.append("Target DNA sequence is required.")
    if not insertion.strip():
        errors.append("Insert sequence is required.")

    try:
        rtt_lengths = parse_rtt_lengths(rtt_lengths_text)
    except Exception as e:
        errors.append(str(e))
        rtt_lengths = []

    if design_mode == "scan":
        if not bench_scaffold.strip():
            errors.append("Benchmark scaffold is required.")
        if not novel_pam.strip():
            errors.append("Novel PAM is required.")
        if not novel_scaffold.strip():
            errors.append("Novel scaffold is required.")
    else:
        if not pasted_spacers_text.strip():
            errors.append("Pasted spacer table is required.")
        if not user_scaffold.strip():
            errors.append("Scaffold is required.")
        if not user_pam.strip():
            errors.append("PAM is required.")
        if len(parse_pasted_spacers(pasted_spacers_text)) == 0:
            errors.append("No valid spacer rows were parsed from the pasted table.")

    if errors:
        st.error("Please fix the following:\n- " + "\n- ".join(errors))
    else:
        with st.spinner("Designing pegRNAs..."):
            if design_mode == "scan":
                rows, summary, status_df = run_scan_mode(
                    seq=seq,
                    insertion=insertion,
                    rtt_lengths=rtt_lengths,
                    pbs_mode=pbs_mode,
                    fixed_pbs_len=(int(fixed_pbs_len) if pbs_mode == "fixed" else None),
                    pbs_expand=int(pbs_expand),
                    enforce_spcas9_rtt_no_5prime_c=bool(spcas9_no_5c),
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
            else:
                rows, summary, status_df = run_pasted_spacer_mode(
                    seq=seq,
                    pasted_spacers_text=pasted_spacers_text,
                    insertion=insertion,
                    rtt_lengths=rtt_lengths,
                    pbs_mode=pbs_mode,
                    fixed_pbs_len=(int(fixed_pbs_len) if pbs_mode == "fixed" else None),
                    pbs_expand=int(pbs_expand),
                    nick_from_pam=int(nick_from_pam),
                    pam=user_pam,
                    scaffold=user_scaffold,
                    protect_n=int(protect_n),
                    pe7=bool(pe7),
                    enforce_spcas9_rtt_no_5prime_c=bool(spcas9_no_5c),
                )

        df = pd.DataFrame(rows)
        if not df.empty:
            df = reorder_output_columns(df)

        xlsx_buf = io.BytesIO()
        with pd.ExcelWriter(xlsx_buf, engine="openpyxl") as writer:
            df.to_excel(writer, index=False, sheet_name="peg_candidates")
            if status_df is not None and not status_df.empty:
                status_df.to_excel(writer, index=False, sheet_name="spacer_status")

        st.session_state["df_results"] = df
        st.session_state["summary"] = summary
        st.session_state["xlsx_bytes"] = xlsx_buf.getvalue()
        st.session_state["status_df"] = status_df
        st.session_state["design_mode"] = design_mode
        if design_mode == "scan":
            st.session_state["cat_filter"] = ["benchmark_only", "novel_only", "overlap"]

if "df_results" in st.session_state:
    df = st.session_state["df_results"]
    summary = st.session_state.get("summary", {})
    status_df = st.session_state.get("status_df")
    design_mode = st.session_state.get("design_mode", "scan")

    if design_mode == "scan":
        bench_rows = int((df["cas_label"] == "BENCH").sum()) if "cas_label" in df.columns else 0
        novel_rows = int((df["cas_label"] == "NOVEL").sum()) if "cas_label" in df.columns else 0
        overlap_sites = int(df.loc[df["overlap_name"].astype(str).str.len() > 0, "overlap_name"].nunique()) if "overlap_name" in df.columns else 0
        st.success(
            f"{len(df)} rows | Benchmark rows: {bench_rows} | Novel rows: {novel_rows} | Overlap sites: {overlap_sites}"
        )
    else:
        n_input = summary.get("n_input_spacers", 0)
        n_valid = summary.get("n_valid_spacers", 0)
        n_failed = summary.get("n_failed_spacers", 0)
        st.success(f"{len(df)} rows | Input spacers: {n_input} | Valid spacers: {n_valid} | Failed spacers: {n_failed}")
        if isinstance(status_df, pd.DataFrame) and not status_df.empty:
            st.subheader("Spacer status")
            st.dataframe(status_df, use_container_width=True)
            failed_df = status_df[status_df["status"] != "valid"].head(5)
            if not failed_df.empty:
                failed_examples = "; ".join(
                    f"{row.input_id}: {row.detail}" for row in failed_df.itertuples(index=False)
                )
                st.warning(f"Skipped spacers that were not unique perfect matches. Examples (max 5): {failed_examples}")

    if "xlsx_bytes" in st.session_state:
        st.download_button(
            label="Download Excel (.xlsx)",
            data=st.session_state["xlsx_bytes"],
            file_name="peg_candidates_multi.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )

    render_plot(df, design_mode, target_len=len(normalize_seq(seq)))

    st.subheader("Results preview")
    st.dataframe(df, use_container_width=True)
