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
- All sequences as RNA (T->U), uppercase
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
# Sequence utilities
# -----------------------------
def clean_dna(seq: str) -> str:
    """Uppercase, remove whitespace. Keep as DNA (T allowed)."""
    return re.sub(r"\s+", "", seq).upper()


def dna_to_rna(seq_dna: str) -> str:
    return seq_dna.upper().replace("T", "U")


def revcomp_dna(seq: str) -> str:
    """Reverse complement in DNA alphabet (A/C/G/T)."""
    seq = seq.upper()
    comp = str.maketrans("ACGT", "TGCA")
    return seq.translate(comp)[::-1]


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

    # Determine 3' modified window [mod3_start, mod3_end)
    if protect_n == 0:
        mod3_start, mod3_end = n, n
    else:
        if pe7:
            # last base (index n-1) unmodified; protect_n bases are n-protect_n-1 .. n-2
            mod3_start = max(0, n - protect_n - 1)
            mod3_end = max(0, n - 1)
        else:
            mod3_start = max(0, n - protect_n)
            mod3_end = n

    # Tokenize bases as (prefix, base)
    tokens = []
    for i, base in enumerate(rna_seq):
        if i < protect_n:
            tokens.append(("m", base))
        elif mod3_start <= i < mod3_end:
            tokens.append(("m", base))
        else:
            tokens.append(("r", base))

    # Assemble with PS bonds per the end-specific rules above
    out = tokens[0][0] + tokens[0][1]
    for i in range(1, n):
        bond_is_ps_5prime = (i - 1) < protect_n               # left base in 5' protected block
        bond_is_ps_3prime = (mod3_start <= i < mod3_end)      # right base in 3' protected block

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
    rtt: str
    ins_rc: str
    pbs: str
    scaffold: str
    extension: str
    full_pegrna: str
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
) -> Optional[Tuple[str, int, str, str, str]]:
    """
    Returns (spacer, nick_index_on_target, rtt_dna, ins_rc_dna, pbs_dna)
    where rtt_dna/pbs_dna/ins_rc_dna are DNA strings in extension orientation.
    """
    n = len(target_seq_dna)

    spacer_start = pam_start - spacer_len
    if spacer_start < 0:
        return None
    spacer = target_seq_dna[spacer_start:pam_start]

    nick = pam_start - nick_from_pam
    if nick - pbs_len < 0:
        return None
    if nick + rtt_len > n:
        return None

    pbs_template = target_seq_dna[nick - pbs_len:nick]
    rtt_template = target_seq_dna[nick:nick + rtt_len]
    
    if len(pbs_template) != pbs_len or len(rtt_template) != rtt_len:
        return None

    pbs_dna = revcomp_dna(pbs_template)
    rtt_dna = revcomp_dna(rtt_template)
    ins_rc_dna = revcomp_dna(insertion_dna)

    return spacer, nick, rtt_dna, ins_rc_dna, pbs_dna


def make_hit_plus(
    seq_plus_dna: str,
    pam_start_plus: int,
    pam_len: int,
    insertion_dna: str,
    spacer_len: int,
    nick_from_pam: int,
    rtt_len: int,
    pbs_len: int,
    scaffold_dna: str,
    pam_name: str,
    cas_label: str,
    category: str,
    overlap_name: str,
    pe7: bool,
    protect_n: int,
) -> Optional[Hit]:
    built = build_on_target_strand(
        target_seq_dna=seq_plus_dna,
        pam_start=pam_start_plus,
        pam_len=pam_len,
        insertion_dna=insertion_dna,
        spacer_len=spacer_len,
        nick_from_pam=nick_from_pam,
        rtt_len=rtt_len,
        pbs_len=pbs_len,
    )
    if built is None:
        return None
    spacer, nick_plus, rtt_dna, ins_rc_dna, pbs_dna = built

    pam_seq_plus_dna = seq_plus_dna[pam_start_plus:pam_start_plus + pam_len]

    extension_dna = rtt_dna + ins_rc_dna + pbs_dna
    full_dna = spacer + scaffold_dna + extension_dna

    # Convert to RNA (uppercase)
    rtt_rna = dna_to_rna(rtt_dna)
    ins_rc_rna = dna_to_rna(ins_rc_dna)
    pbs_rna = dna_to_rna(pbs_dna)
    scaffold_rna = dna_to_rna(scaffold_dna)
    extension_rna = dna_to_rna(extension_dna)
    full_rna = dna_to_rna(full_dna)

    if pe7:
        full_rna = full_rna + "UUUUUU"

    idt = idt_format(full_rna, protect_n=protect_n, pe7=pe7)

    return Hit(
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
        rtt=rtt_rna,
        ins_rc=ins_rc_rna,
        pbs=pbs_rna,
        scaffold=scaffold_rna,
        extension=extension_rna,
        full_pegrna=full_rna,
        idt_seq=idt
    )


def make_hit_minus(
    seq_plus_dna: str,
    seq_minus_dna: str,
    pam_start_minus: int,
    pam_len: int,
    insertion_dna: str,
    spacer_len: int,
    nick_from_pam: int,
    rtt_len: int,
    pbs_len: int,
    scaffold_dna: str,
    pam_name: str,
    cas_label: str,
    category: str,
    overlap_name: str,
    pe7: bool,
    protect_n: int,
) -> Optional[Hit]:
    built = build_on_target_strand(
        target_seq_dna=seq_minus_dna,
        pam_start=pam_start_minus,
        pam_len=pam_len,
        insertion_dna=insertion_dna,
        spacer_len=spacer_len,
        nick_from_pam=nick_from_pam,
        rtt_len=rtt_len,
        pbs_len=pbs_len,
    )
    if built is None:
        return None
    spacer, nick_minus, rtt_dna, ins_rc_dna, pbs_dna = built

    n = len(seq_plus_dna)
    pam_start_plus = n - (pam_start_minus + pam_len)
    pam_seq_plus_dna = seq_plus_dna[pam_start_plus:pam_start_plus + pam_len]

    nick_plus = (n - 1) - nick_minus

    extension_dna = rtt_dna + ins_rc_dna + pbs_dna
    full_dna = spacer + scaffold_dna + extension_dna

    rtt_rna = dna_to_rna(rtt_dna)
    ins_rc_rna = dna_to_rna(ins_rc_dna)
    pbs_rna = dna_to_rna(pbs_dna)
    scaffold_rna = dna_to_rna(scaffold_dna)
    extension_rna = dna_to_rna(extension_dna)
    full_rna = dna_to_rna(full_dna)

    if pe7:
        full_rna = full_rna + "UUUUUU"

    idt = idt_format(full_rna, protect_n=protect_n, pe7=pe7)

    return Hit(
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
        rtt=rtt_rna,
        ins_rc=ins_rc_rna,
        pbs=pbs_rna,
        scaffold=scaffold_rna,
        extension=extension_rna,
        full_pegrna=full_rna,
        idt_seq=idt
    )


# -----------------------------
# Main
# -----------------------------
def main():
    import argparse

    ap = argparse.ArgumentParser(description="Two-PAM pegRNA scanner with overlap naming + PE7 + IDT format.")

    ap.add_argument("--seq", required=True, help="Input DNA sequence (case-insensitive).")
    ap.add_argument("--insertion", required=True, help="Fixed insertion DNA sequence (case-insensitive).")

    ap.add_argument("--rtt", type=int, default=15)
    ap.add_argument("--pbs", type=int, default=15)
    ap.add_argument("--nick_from_pam", type=int, default=3)

    ap.add_argument("--bench_pam", default="NGG", help="Benchmark PAM (default NGG).")
    ap.add_argument("--novel_pam", required=True, help="Novel PAM (e.g., NVNRHYN).")

    ap.add_argument("--bench_spacer", type=int, default=20)
    ap.add_argument("--novel_spacer", type=int, default=20)

    ap.add_argument("--bench_scaffold", required=True, help="Benchmark scaffold DNA sequence.")
    ap.add_argument("--novel_scaffold", required=True, help="Novel scaffold DNA sequence.")

    ap.add_argument("--protect_n", type=int, default=3, help="How many nt to 2'OMe+PS protect at each end.")
    ap.add_argument("--pe7", action="store_true", help="If set, append UUUUUU to 3' end and shift 3' modifications by 1.")

    ap.add_argument("--out_csv", default="peg_candidates_multi.csv")

    args = ap.parse_args()

    seq_plus = clean_dna(args.seq)
    insertion = clean_dna(args.insertion)

    bench_pam = args.bench_pam.upper()
    novel_pam = args.novel_pam.upper()

    bench_scaffold = clean_dna(args.bench_scaffold)
    novel_scaffold = clean_dna(args.novel_scaffold)

    seq_minus = revcomp_dna(seq_plus)

    # Determine overlap keys based on (strand, pam_start_plus)
    bench_keys = index_hit_keys(seq_plus, bench_pam)
    novel_keys = index_hit_keys(seq_plus, novel_pam)
    overlap_keys = bench_keys.intersection(novel_keys)

    bench_only = bench_keys - overlap_keys
    novel_only = novel_keys - overlap_keys

    # Assign deterministic overlap names: overlap1, overlap2, ...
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

    # ---------- BENCH ----------
    bench_len = len(bench_pam)

    for pam_start_plus, _ in scan_pams_overlapping(seq_plus, bench_pam):
        key = ("+", pam_start_plus)
        h = make_hit_plus(
            seq_plus_dna=seq_plus,
            pam_start_plus=pam_start_plus,
            pam_len=bench_len,
            insertion_dna=insertion,
            spacer_len=args.bench_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_len=args.rtt,
            pbs_len=args.pbs,
            scaffold_dna=bench_scaffold,
            pam_name=bench_pam,
            cas_label="BENCH",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
        )
        if h:
            hits.append(h)

    for pam_start_minus, _ in scan_pams_overlapping(seq_minus, bench_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + bench_len)
        key = ("-", pam_start_plus)
        h = make_hit_minus(
            seq_plus_dna=seq_plus,
            seq_minus_dna=seq_minus,
            pam_start_minus=pam_start_minus,
            pam_len=bench_len,
            insertion_dna=insertion,
            spacer_len=args.bench_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_len=args.rtt,
            pbs_len=args.pbs,
            scaffold_dna=bench_scaffold,
            pam_name=bench_pam,
            cas_label="BENCH",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
        )
        if h:
            hits.append(h)

    # ---------- NOVEL ----------
    novel_len = len(novel_pam)

    for pam_start_plus, _ in scan_pams_overlapping(seq_plus, novel_pam):
        key = ("+", pam_start_plus)
        h = make_hit_plus(
            seq_plus_dna=seq_plus,
            pam_start_plus=pam_start_plus,
            pam_len=novel_len,
            insertion_dna=insertion,
            spacer_len=args.novel_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_len=args.rtt,
            pbs_len=args.pbs,
            scaffold_dna=novel_scaffold,
            pam_name=novel_pam,
            cas_label="NOVEL",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
        )
        if h:
            hits.append(h)

    for pam_start_minus, _ in scan_pams_overlapping(seq_minus, novel_pam):
        pam_start_plus = len(seq_plus) - (pam_start_minus + novel_len)
        key = ("-", pam_start_plus)
        h = make_hit_minus(
            seq_plus_dna=seq_plus,
            seq_minus_dna=seq_minus,
            pam_start_minus=pam_start_minus,
            pam_len=novel_len,
            insertion_dna=insertion,
            spacer_len=args.novel_spacer,
            nick_from_pam=args.nick_from_pam,
            rtt_len=args.rtt,
            pbs_len=args.pbs,
            scaffold_dna=novel_scaffold,
            pam_name=novel_pam,
            cas_label="NOVEL",
            category=cat_for(key),
            overlap_name=ov_name_for(key),
            pe7=args.pe7,
            protect_n=args.protect_n,
        )
        if h:
            hits.append(h)

    # Sort: cas_label then pam_start_plus (ignore strand)
    hits.sort(key=lambda x: (x.cas_label, x.pam_start_plus))

    # Write CSV with all original fields + overlap_name + IDT column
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
            "RTT_5to3",
            "insertion_revcomp_5to3",
            "PBS_5to3",
            "scaffold",
            "extension_RTT_ins_PBS",
            "full_pegRNA",
            "idt_format"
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
                h.rtt,
                h.ins_rc,
                h.pbs,
                h.scaffold,
                h.extension,
                h.full_pegrna,
                h.idt_seq
            ])

    print(f"Wrote {len(hits)} rows -> {args.out_csv}")
    print(f"Benchmark sites: {len(bench_keys)} | Novel sites: {len(novel_keys)} | Overlap: {len(overlap_keys)}")


if __name__ == "__main__":
    main()