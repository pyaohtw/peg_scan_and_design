#!/usr/bin/env python3
"""
peg_scan_multi_v4.py

Two-PAM pegRNA scanner with:
- benchmark PAM (default NGG)
- novel PAM (required, e.g. NVNRHYN)
- overlap classification (same strand + same pam_start_plus coordinate)
- overlap naming: overlap1, overlap2, ... shared by BENCH/NOVEL rows at same site

pegRNA construction (your convention):
Extension = RTT + revcomp(insertion) + PBS
where:
- Nick is -nick_from_pam from PAM start (default 3)
- PBS = revcomp(sequence upstream from nick, length PBS)
- RTT = revcomp(sequence downstream from nick, length RTT)

Output:
- All sequences as RNA (T->U), uppercase except inserted ins_rc is lowercase inside joined sequence outputs
- Optional PE7 tail: append UUUUUU to 3' end of full pegRNA (RNA)
- IDT format column:
  - 2'OMe at both ends (protect_n)
  - PS bond (*) only between adjacent modified bases
  - PE7 special rule: last base remains standard; 3' modifications shift upstream by 1

Sorting:
- sorted by cas_label then pam_start_plus (ignores strand)
"""

from dataclasses import dataclass
from typing import List, Optional, Tuple, Set, Dict
from pathlib import Path
import importlib.util
import re
import csv


IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]",
    "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]",
    "N": "[ACGT]",
}


# -----------------------------
# pbs_tm loader
# -----------------------------
PBS_TM_PATH = Path(__file__).parent / "pbs_tm.py"
_spec = importlib.util.spec_from_file_location("pbs_tm", str(PBS_TM_PATH))
pbs_tm = importlib.util.module_from_spec(_spec)
assert _spec and _spec.loader
_spec.loader.exec_module(pbs_tm)

TARGET_PBS_TM = 37.0
PBS_TM_MIN_LEN = 6
PBS_TM_MAX_LEN = 20


# -----------------------------
# Sequence utilities
# -----------------------------
def clean_dna(seq: str) -> str:
    """Uppercase, remove whitespace. Keep as DNA (T allowed)."""
    return re.sub(r"\s+", "", seq).upper().replace("U", "T")


def dna_to_rna(seq_dna: str) -> str:
    return seq_dna.upper().replace("T", "U")


def revcomp_dna(seq: str) -> str:
    """Reverse complement in DNA alphabet (A/C/G/T)."""
    seq = clean_dna(seq)
    comp = str.maketrans("ACGT", "TGCA")
    return seq.translate(comp)[::-1]


def gc_fraction(seq: str) -> float:
    seq = seq.upper()
    if not seq:
        return 0.0
    gc = sum(1 for b in seq if b in ("G", "C"))
    return gc / len(seq)


def dna_to_rna_preserve_case(seq_dna: str) -> str:
    return seq_dna.translate(str.maketrans("Tt", "Uu"))


def score_rnadna_tm_from_pbs_dna(pbs_dna: str) -> float:
    """
    pbs_tm.py expects PBS as RNA.
    Here pbs_dna is the pegRNA PBS segment in DNA alphabet (5'->3').
    """
    pbs_rna = dna_to_rna(pbs_dna).upper()
    return float(pbs_tm.score_one_pbs(pbs_rna)["tm"])


def pick_tm_optimal_pbs_len(
    target_seq_dna: str,
    nick: int,
    pbs_min: int = PBS_TM_MIN_LEN,
    pbs_max: int = PBS_TM_MAX_LEN,
    target_tm: float = TARGET_PBS_TM,
) -> Tuple[Optional[int], Optional[float]]:
    """
    Generate PBS candidates from the nick site using lengths in [pbs_min, pbs_max].
    Choose the PBS whose RNA:DNA Tm is closest to target_tm.
    Returns (best_len, best_tm).
    """
    best_len = None
    best_tm = None
    best_score = None

    for length in range(int(pbs_min), int(pbs_max) + 1):
        if nick - length < 0:
            continue
        pbs_template = target_seq_dna[nick - length:nick]
        if len(pbs_template) != length:
            continue

        pbs_dna = revcomp_dna(pbs_template)
        tm = score_rnadna_tm_from_pbs_dna(pbs_dna)
        score = (abs(tm - target_tm), length)  # tie -> shorter PBS

        if best_score is None or score < best_score:
            best_score = score
            best_len = length
            best_tm = tm

    return best_len, best_tm


def expand_pbs_lengths(
    center_len: int,
    expand: int,
    pbs_min: int = PBS_TM_MIN_LEN,
    pbs_max: int = PBS_TM_MAX_LEN,
) -> List[int]:
    if center_len is None:
        return []
    out: List[int] = []
    for length in range(center_len - int(expand), center_len + int(expand) + 1):
        if int(pbs_min) <= length <= int(pbs_max):
            out.append(length)
    return sorted(set(out))


# -----------------------------
# PAM scanning (overlapping)
# -----------------------------
def pam_to_regex(pam: str) -> str:
    return "".join(IUPAC.get(b.upper(), re.escape(b.upper())) for b in pam)


def scan_pams_overlapping(seq: str, pam: str) -> List[Tuple[int, str]]:
    """
    Return list of (start_index, matched_seq) including overlaps.
    """
    core = pam_to_regex(pam)
    pattern = re.compile(rf"(?=({core}))", flags=re.IGNORECASE)
    hits: List[Tuple[int, str]] = []
    for m in pattern.finditer(seq):
        hits.append((m.start(), m.group(1).upper()))
    return hits


def index_hit_keys(seq_plus: str, pam: str) -> Set[Tuple[str, int]]:
    """
    Return set of keys (strand, pam_start_plus) for hits of 'pam' on both strands.
    Strand '+' means PAM on + strand. Strand '-' means PAM on revcomp strand,
    but pam_start_plus is mapped to + coordinates.
    """
    seq_plus = seq_plus.upper()
    seq_minus = revcomp_dna(seq_plus)
    pam_len = len(pam)
    n = len(seq_plus)

    keys: Set[Tuple[str, int]] = set()

    for s_plus, _ in scan_pams_overlapping(seq_plus, pam):
        keys.add(("+", s_plus))

    for s_minus, _ in scan_pams_overlapping(seq_minus, pam):
        pam_start_plus = n - (s_minus + pam_len)
        keys.add(("-", pam_start_plus))

    return keys


# -----------------------------
# IDT formatting
# -----------------------------
def idt_format(rna_seq: str, protect_n: int, pe7: bool) -> str:
    """
    IDT format rules (as requested):

    - 2'OMe at both ends: first protect_n bases and last protect_n bases
    - PE7: last base stays unmodified (rU) and 3' modifications shift upstream by 1
    - PS bond '*' placement:
        * 5' end: add '*' for bonds whose LEFT base is within the first protect_n bases
                 (i-1 < protect_n)
        * 3' end: add '*' for bonds whose RIGHT base is within the 3' modified window
                 (mod3_start <= i < mod3_end)
      This creates:
        - 5' stars among modified bases AND between last modified and next base
        - 3' stars between base before window -> first modified AND within the window
        - no star before the PE7 last unmodified base
    """
    rna_seq = rna_seq.upper()
    n = len(rna_seq)
    protect_n = max(0, int(protect_n))

    if n == 0:
        return ""

    # Determine 3' modified window [mod3_start, mod3_end)
    if protect_n == 0:
        mod3_start, mod3_end = n, n
    else:
        if pe7:
            mod3_start = max(0, n - protect_n - 1)
            mod3_end = max(0, n - 1)
        else:
            mod3_start = max(0, n - protect_n)
            mod3_end = n

    tokens = []
    for i, base in enumerate(rna_seq):
        if i < protect_n:
            tokens.append(("m", base))
        elif mod3_start <= i < mod3_end:
            tokens.append(("m", base))
        else:
            tokens.append(("r", base))

    out = tokens[0][0] + tokens[0][1]
    for i in range(1, n):
        bond_is_ps_5prime = (i - 1) < protect_n
        bond_is_ps_3prime = (mod3_start <= i < mod3_end)

        if bond_is_ps_5prime or bond_is_ps_3prime:
            out += "*"
        out += tokens[i][0] + tokens[i][1]

    return out


# -----------------------------
# Hit representation
# -----------------------------
@dataclass
class Hit:
    category: str
    overlap_name: str
    cas_label: str
    strand: str
    pam_name: str
    pam_start_plus: int
    pam_seq_plus: str
    spacer_len: int
    spacer: str
    nick_plus: int
    spcas9_rtt_no_c_rule_applied: bool
    spcas9_rtt_no_c_rule_satisfied: bool
    rtt_len: int
    ins_len: int
    pbs_len: int
    rnadna_tm: Optional[float]
    rtt: str
    ins_rc: str
    pbs: str
    scaffold: str
    extension: str
    edited_dna: str
    contains_GGGG: bool
    full_pegrna: str
    genscript_seq: str
    idt_seq: str


# -----------------------------
# pegRNA construction on target-oriented sequence
# -----------------------------
def build_on_target_strand(
    target_seq_dna: str,
    pam_start: int,
    pam_len: int,
    insertion_dna: str,
    spacer_len: int,
    nick_from_pam: int,
    rtt_len: int,
    pbs_len: int,
    rtt_max_extension: Optional[int] = None,
    enforce_spcas9_rtt_no_5prime_c: bool = False,
) -> Optional[Tuple[str, int, str, str, str, float, int, int, bool, bool]]:
    """
    Returns:
      (spacer, nick_index_on_target, rtt_dna, ins_rc_dna, pbs_dna, rnadna_tm,
       rtt_len_used, pbs_len_used, spcas9_rule_applied, spcas9_rule_satisfied)

    Notes:
      - RTT/PBS are returned in extension orientation (DNA), i.e. revcomp of the
        downstream/upstream templates on the target-oriented sequence.
      - Insertion is always represented in the extension as revcomp(insertion_dna),
        consistent with your existing convention.
      - RTT length starts from user-provided rtt_len and, if requested for SpCas9,
        auto-extends until RTT_5to3 does not start with C.
    """
    target_seq_dna = target_seq_dna.upper()
    insertion_dna = insertion_dna.upper()

    n = len(target_seq_dna)

    spacer_start = pam_start - spacer_len
    if spacer_start < 0:
        return None
    spacer = target_seq_dna[spacer_start:pam_start]

    nick = pam_start - nick_from_pam
    if nick < 0 or nick > n:
        return None

    rtt_len = int(rtt_len)
    pbs_len = int(pbs_len)
    rtt_max_extension = int(rtt_max_extension if rtt_max_extension is not None else n - nick)

    if nick - pbs_len < 0:
        return None
    if nick + rtt_len > n:
        return None

    sp_rule_applied = bool(enforce_spcas9_rtt_no_5prime_c)
    sp_rule_satisfied = True

    while True:
        if nick + rtt_len > n:
            return None

        pbs_template = target_seq_dna[nick - pbs_len:nick]
        rtt_template = target_seq_dna[nick:nick + rtt_len]

        if len(pbs_template) != pbs_len or len(rtt_template) != rtt_len:
            return None

        pbs_dna = revcomp_dna(pbs_template)
        rtt_dna = revcomp_dna(rtt_template)
        ins_rc_dna = revcomp_dna(insertion_dna)
        rnadna_tm = score_rnadna_tm_from_pbs_dna(pbs_dna)

        if not enforce_spcas9_rtt_no_5prime_c:
            break

        if rtt_dna and rtt_dna[0] != "C":
            break

        next_rtt_len = rtt_len + 1
        if next_rtt_len <= rtt_max_extension and nick + next_rtt_len <= n:
            rtt_len = next_rtt_len
            continue

        sp_rule_satisfied = False
        break

    return (
        spacer,
        nick,
        rtt_dna,
        ins_rc_dna,
        pbs_dna,
        rnadna_tm,
        rtt_len,
        pbs_len,
        sp_rule_applied,
        sp_rule_satisfied,
    )


def make_hit_plus(
    seq_plus_dna: str,
    pam_start_plus: int,
    pam_len: int,
    insertion_dna: str,
    spacer_len: int,
    nick_from_pam: int,
    rtt_lengths: List[int],
    pbs_mode: str,
    fixed_pbs_len: Optional[int],
    pbs_expand: int,
    scaffold_dna: str,
    pam_name: str,
    cas_label: str,
    category: str,
    overlap_name: str,
    pe7: bool,
    protect_n: int,
    enforce_spcas9_rtt_no_5prime_c: bool = False,
) -> List[Hit]:
    hits: List[Hit] = []
    nick = pam_start_plus - nick_from_pam
    if nick < 0 or nick > len(seq_plus_dna):
        return hits

    if pbs_mode == "fixed":
        if fixed_pbs_len is None:
            return hits
        pbs_lengths = [int(fixed_pbs_len)]
    else:
        optimal_pbs_len, _ = pick_tm_optimal_pbs_len(
            target_seq_dna=seq_plus_dna,
            nick=nick,
            pbs_min=PBS_TM_MIN_LEN,
            pbs_max=PBS_TM_MAX_LEN,
            target_tm=TARGET_PBS_TM,
        )
        pbs_lengths = expand_pbs_lengths(
            center_len=optimal_pbs_len,
            expand=int(pbs_expand),
            pbs_min=PBS_TM_MIN_LEN,
            pbs_max=PBS_TM_MAX_LEN,
        )

    pam_seq_plus_dna = seq_plus_dna[pam_start_plus:pam_start_plus + pam_len]

    for pbs_len in pbs_lengths:
        for rtt_len in rtt_lengths:
            built = build_on_target_strand(
                target_seq_dna=seq_plus_dna,
                pam_start=pam_start_plus,
                pam_len=pam_len,
                insertion_dna=insertion_dna,
                spacer_len=spacer_len,
                nick_from_pam=nick_from_pam,
                rtt_len=rtt_len,
                pbs_len=pbs_len,
                rtt_max_extension=len(seq_plus_dna) - nick,
                enforce_spcas9_rtt_no_5prime_c=enforce_spcas9_rtt_no_5prime_c,
            )
            if built is None:
                continue

            (
                spacer,
                nick_plus,
                rtt_dna,
                ins_rc_dna,
                pbs_dna,
                rnadna_tm,
                rtt_len_used,
                pbs_len_used,
                sp_applied,
                sp_satisfied,
            ) = built

            rtt_rna = dna_to_rna(rtt_dna)
            ins_rc_rna = dna_to_rna(ins_rc_dna)
            pbs_rna = dna_to_rna(pbs_dna)
            scaffold_rna = dna_to_rna(scaffold_dna)

            extension_rna = rtt_rna + ins_rc_rna.lower() + pbs_rna
            full_rna = dna_to_rna(spacer) + scaffold_rna + extension_rna
            if pe7:
                full_rna += "UUUUUU"

            idt = idt_format(full_rna.upper(), protect_n=protect_n, pe7=pe7)
            genscript_seq = idt.replace("r", "")

            oriented_insert = insertion_dna.upper()
            edited_dna = seq_plus_dna[:nick_plus] + oriented_insert + seq_plus_dna[nick_plus:]
            contains_gggg = "GGGG" in full_rna.upper()

            hits.append(
                Hit(
                    category=category,
                    overlap_name=overlap_name,
                    cas_label=cas_label,
                    strand="+",
                    pam_name=pam_name,
                    pam_start_plus=pam_start_plus,
                    pam_seq_plus=dna_to_rna(pam_seq_plus_dna),
                    spacer_len=spacer_len,
                    spacer=dna_to_rna(spacer),
                    nick_plus=nick_plus,
                    spcas9_rtt_no_c_rule_applied=sp_applied,
                    spcas9_rtt_no_c_rule_satisfied=sp_satisfied,
                    rtt_len=rtt_len_used,
                    ins_len=len(insertion_dna),
                    pbs_len=pbs_len_used,
                    rnadna_tm=rnadna_tm,
                    rtt=rtt_rna,
                    ins_rc=ins_rc_rna,
                    pbs=pbs_rna,
                    scaffold=scaffold_rna,
                    extension=extension_rna,
                    edited_dna=edited_dna,
                    contains_GGGG=contains_gggg,
                    full_pegrna=full_rna,
                    genscript_seq=genscript_seq,
                    idt_seq=idt,
                )
            )

    return hits


def make_hit_minus(
    seq_plus_dna: str,
    seq_minus_dna: str,
    pam_start_minus: int,
    pam_len: int,
    insertion_dna: str,
    spacer_len: int,
    nick_from_pam: int,
    rtt_lengths: List[int],
    pbs_mode: str,
    fixed_pbs_len: Optional[int],
    pbs_expand: int,
    scaffold_dna: str,
    pam_name: str,
    cas_label: str,
    category: str,
    overlap_name: str,
    pe7: bool,
    protect_n: int,
    enforce_spcas9_rtt_no_5prime_c: bool = False,
) -> List[Hit]:
    hits: List[Hit] = []
    nick_minus = pam_start_minus - nick_from_pam
    if nick_minus < 0 or nick_minus > len(seq_minus_dna):
        return hits

    if pbs_mode == "fixed":
        if fixed_pbs_len is None:
            return hits
        pbs_lengths = [int(fixed_pbs_len)]
    else:
        optimal_pbs_len, _ = pick_tm_optimal_pbs_len(
            target_seq_dna=seq_minus_dna,
            nick=nick_minus,
            pbs_min=PBS_TM_MIN_LEN,
            pbs_max=PBS_TM_MAX_LEN,
            target_tm=TARGET_PBS_TM,
        )
        pbs_lengths = expand_pbs_lengths(
            center_len=optimal_pbs_len,
            expand=int(pbs_expand),
            pbs_min=PBS_TM_MIN_LEN,
            pbs_max=PBS_TM_MAX_LEN,
        )

    n = len(seq_plus_dna)
    pam_start_plus = n - (pam_start_minus + pam_len)
    pam_seq_plus_dna = seq_plus_dna[pam_start_plus:pam_start_plus + pam_len]

    for pbs_len in pbs_lengths:
        for rtt_len in rtt_lengths:
            built = build_on_target_strand(
                target_seq_dna=seq_minus_dna,
                pam_start=pam_start_minus,
                pam_len=pam_len,
                insertion_dna=insertion_dna,
                spacer_len=spacer_len,
                nick_from_pam=nick_from_pam,
                rtt_len=rtt_len,
                pbs_len=pbs_len,
                rtt_max_extension=len(seq_minus_dna) - nick_minus,
                enforce_spcas9_rtt_no_5prime_c=enforce_spcas9_rtt_no_5prime_c,
            )
            if built is None:
                continue

            (
                spacer,
                nick_minus_built,
                rtt_dna,
                ins_rc_dna,
                pbs_dna,
                rnadna_tm,
                rtt_len_used,
                pbs_len_used,
                sp_applied,
                sp_satisfied,
            ) = built

            nick_plus = n - nick_minus_built

            rtt_rna = dna_to_rna(rtt_dna)
            ins_rc_rna = dna_to_rna(ins_rc_dna)
            pbs_rna = dna_to_rna(pbs_dna)
            scaffold_rna = dna_to_rna(scaffold_dna)

            extension_rna = rtt_rna + ins_rc_rna.lower() + pbs_rna
            full_rna = dna_to_rna(spacer) + scaffold_rna + extension_rna
            if pe7:
                full_rna += "UUUUUU"

            idt = idt_format(full_rna.upper(), protect_n=protect_n, pe7=pe7)
            genscript_seq = idt.replace("r", "")

            oriented_insert = revcomp_dna(insertion_dna.upper())
            edited_dna = seq_plus_dna[:nick_plus] + oriented_insert + seq_plus_dna[nick_plus:]
            contains_gggg = "GGGG" in full_rna.upper()

            hits.append(
                Hit(
                    category=category,
                    overlap_name=overlap_name,
                    cas_label=cas_label,
                    strand="-",
                    pam_name=pam_name,
                    pam_start_plus=pam_start_plus,
                    pam_seq_plus=dna_to_rna(pam_seq_plus_dna),
                    spacer_len=spacer_len,
                    spacer=dna_to_rna(spacer),
                    nick_plus=nick_plus,
                    spcas9_rtt_no_c_rule_applied=sp_applied,
                    spcas9_rtt_no_c_rule_satisfied=sp_satisfied,
                    rtt_len=rtt_len_used,
                    ins_len=len(insertion_dna),
                    pbs_len=pbs_len_used,
                    rnadna_tm=rnadna_tm,
                    rtt=rtt_rna,
                    ins_rc=ins_rc_rna,
                    pbs=pbs_rna,
                    scaffold=scaffold_rna,
                    extension=extension_rna,
                    edited_dna=edited_dna,
                    contains_GGGG=contains_gggg,
                    full_pegrna=full_rna,
                    genscript_seq=genscript_seq,
                    idt_seq=idt,
                )
            )

    return hits


# -----------------------------
# Main
# -----------------------------
def parse_rtt_lengths(text: str) -> List[int]:
    vals: List[int] = []
    for part in str(text).split(","):
        part = part.strip()
        if not part:
            continue
        vals.append(int(part))
    vals = sorted(set(vals))
    if not vals:
        raise ValueError("Please provide at least one RTT length.")
    return vals


def main():
    import argparse

    ap = argparse.ArgumentParser(description="Two-PAM pegRNA scanner with overlap naming + PE7 + IDT format.")

    ap.add_argument("--seq", required=True, help="Input DNA sequence (case-insensitive).")
    ap.add_argument("--insertion", required=True, help="Fixed insertion DNA sequence (case-insensitive).")
    ap.add_argument("--rtt_lengths", default="10,15,24", help="Comma-separated RTT lengths, e.g. 10,15,24")
    ap.add_argument("--pbs_mode", choices=["fixed", "tm"], default="fixed")
    ap.add_argument("--fixed_pbs_len", type=int, default=13)
    ap.add_argument("--pbs_expand", type=int, default=0, help="Only used in tm mode; 0=optimal only, 1=optimal±1, etc.")
    ap.add_argument("--nick_from_pam", type=int, default=3)

    ap.add_argument("--bench_pam", default="NGG", help="Benchmark PAM (default NGG).")
    ap.add_argument("--novel_pam", required=True, help="Novel PAM (e.g., NVNRHYN).")

    ap.add_argument("--bench_spacer", type=int, default=20)
    ap.add_argument("--novel_spacer", type=int, default=20)

    ap.add_argument("--bench_scaffold", required=True, help="Benchmark scaffold DNA sequence.")
    ap.add_argument("--novel_scaffold", required=True, help="Novel scaffold DNA sequence.")

    ap.add_argument("--protect_n", type=int, default=3, help="How many nt to 2'OMe+PS protect at each end.")
    ap.add_argument("--pe7", action="store_true", help="If set, append UUUUUU to 3' end and shift 3' modifications by 1.")
    ap.add_argument("--spcas9_rtt_no_5prime_c", action="store_true", default=False, help="If set, for BENCH rows auto-extend each RTT until RTT_5to3 no longer starts with C, if possible.")
    ap.add_argument("--out_csv", default="peg_candidates_multi.csv")

    args = ap.parse_args()

    seq_plus = clean_dna(args.seq)
    insertion = clean_dna(args.insertion)
    bench_pam = args.bench_pam.upper()
    novel_pam = args.novel_pam.upper()
    bench_scaffold = clean_dna(args.bench_scaffold)
    novel_scaffold = clean_dna(args.novel_scaffold)
    seq_minus = revcomp_dna(seq_plus)
    rtt_lengths = parse_rtt_lengths(args.rtt_lengths)

    bench_keys = index_hit_keys(seq_plus, bench_pam)
    novel_keys = index_hit_keys(seq_plus, novel_pam)
    overlap_keys = bench_keys.intersection(novel_keys)

    bench_only = bench_keys - overlap_keys
    novel_only = novel_keys - overlap_keys

    overlap_key_list = sorted(list(overlap_keys), key=lambda k: (k[0], k[1]))
    overlap_name_map: Dict[Tuple[str, int], str] = {
        k: f"overlap{i+1}" for i, k in enumerate(overlap_key_list)
    }

    def cat_for(key: Tuple[str, int]) -> str:
        if key in overlap_keys:
            return "overlap"
        if key in bench_only:
            return "benchmark_only"
        if key in novel_only:
            return "novel_only"
        return "unknown"

    def ov_name_for(key: Tuple[str, int]) -> str:
        return overlap_name_map.get(key, "")

    hits: List[Hit] = []

    bench_len = len(bench_pam)
    for pam_start_plus, _ in scan_pams_overlapping(seq_plus, bench_pam):
        key = ("+", pam_start_plus)
        hits.extend(make_hit_plus(
            seq_plus_dna=seq_plus,
            pam_start_plus=pam_start_plus,
            pam_len=bench_len,
            insertion_dna=insertion,
            spacer_len=args.bench_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_lengths=rtt_lengths,
            pbs_mode=args.pbs_mode,
            fixed_pbs_len=args.fixed_pbs_len,
            pbs_expand=args.pbs_expand,
            scaffold_dna=bench_scaffold,
            pam_name=bench_pam,
            cas_label="BENCH",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
            enforce_spcas9_rtt_no_5prime_c=args.spcas9_rtt_no_5prime_c,
        ))

    for pam_start_minus, _ in scan_pams_overlapping(seq_minus, bench_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + bench_len)
        key = ("-", pam_start_plus)
        hits.extend(make_hit_minus(
            seq_plus_dna=seq_plus,
            seq_minus_dna=seq_minus,
            pam_start_minus=pam_start_minus,
            pam_len=bench_len,
            insertion_dna=insertion,
            spacer_len=args.bench_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_lengths=rtt_lengths,
            pbs_mode=args.pbs_mode,
            fixed_pbs_len=args.fixed_pbs_len,
            pbs_expand=args.pbs_expand,
            scaffold_dna=bench_scaffold,
            pam_name=bench_pam,
            cas_label="BENCH",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
            enforce_spcas9_rtt_no_5prime_c=args.spcas9_rtt_no_5prime_c,
        ))

    novel_len = len(novel_pam)
    for pam_start_plus, _ in scan_pams_overlapping(seq_plus, novel_pam):
        key = ("+", pam_start_plus)
        hits.extend(make_hit_plus(
            seq_plus_dna=seq_plus,
            pam_start_plus=pam_start_plus,
            pam_len=novel_len,
            insertion_dna=insertion,
            spacer_len=args.novel_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_lengths=rtt_lengths,
            pbs_mode=args.pbs_mode,
            fixed_pbs_len=args.fixed_pbs_len,
            pbs_expand=args.pbs_expand,
            scaffold_dna=novel_scaffold,
            pam_name=novel_pam,
            cas_label="NOVEL",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
        ))

    for pam_start_minus, _ in scan_pams_overlapping(seq_minus, novel_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + novel_len)
        key = ("-", pam_start_plus)
        hits.extend(make_hit_minus(
            seq_plus_dna=seq_plus,
            seq_minus_dna=seq_minus,
            pam_start_minus=pam_start_minus,
            pam_len=novel_len,
            insertion_dna=insertion,
            spacer_len=args.novel_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_lengths=rtt_lengths,
            pbs_mode=args.pbs_mode,
            fixed_pbs_len=args.fixed_pbs_len,
            pbs_expand=args.pbs_expand,
            scaffold_dna=novel_scaffold,
            pam_name=novel_pam,
            cas_label="NOVEL",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
        ))

    hits.sort(key=lambda x: (x.cas_label, x.pam_start_plus))

    with open(args.out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "category",
            "overlap_name",
            "cas_label",
            "strand",
            "pam_name",
            "pam_start_plus_0based",
            "pam_seq_plus",
            "spacer_len",
            "spacer_5to3",
            "nick_plus_0based",
            "spcas9_rtt_no_c_rule_applied",
            "spcas9_rtt_no_c_rule_satisfied",
            "RTT_len",
            "ins_len",
            "PBS_len",
            "rnadna_tm",
            "RTT_5to3",
            "insertion_revcomp_5to3",
            "PBS_5to3",
            "scaffold",
            "extension_RTT_ins_PBS",
            "edited_dna",
            "contains_GGGG",
            "full_pegRNA",
            "genscript_seq",
            "idt_format",
        ])

        for h in hits:
            w.writerow([
                h.category,
                h.overlap_name,
                h.cas_label,
                h.strand,
                h.pam_name,
                h.pam_start_plus,
                h.pam_seq_plus,
                h.spacer_len,
                h.spacer,
                h.nick_plus,
                h.spcas9_rtt_no_c_rule_applied,
                h.spcas9_rtt_no_c_rule_satisfied,
                h.rtt_len,
                h.ins_len,
                h.pbs_len,
                h.rnadna_tm,
                h.rtt,
                h.ins_rc,
                h.pbs,
                h.scaffold,
                h.extension,
                h.edited_dna,
                h.contains_GGGG,
                h.full_pegrna,
                h.genscript_seq,
                h.idt_seq,
            ])

    print(f"Wrote {len(hits)} rows -> {args.out_csv}")
    print(f"Benchmark sites: {len(bench_keys)} | Novel sites: {len(novel_keys)} | Overlap: {len(overlap_keys)}")


if __name__ == "__main__":
    main()
