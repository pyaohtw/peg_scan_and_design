import math
import pandas as pd

# ============================================================
# ===================== USER CONFIG ===========================
# ============================================================

MODE = "file"   # options: "single" or "file"

# ---- Single PBS mode ----
PBS_SEQUENCE = "GUUGAGAAGAGGU"

# ---- File mode ----
INPUT_CSV  = r"/mnt/c/Users/phuang/Downloads/2026-03-18 PE3 pbs input.csv"
OUTPUT_CSV = r"/mnt/c/Users/phuang/Downloads/2026-03-18 PE3 pbs Tm py chatgpt2.csv"

# ---- Thermodynamic settings ----
NUCLEIC_ACID_CONC = 2e-6
NA_CONC = 0.15


# ============================================================
# NN PARAMETERS (Sugimoto 1995 DNA:RNA)
# ============================================================

NN_PARAMS = {
    "dAA/rUU": {"dH": -11500.0, "dS": -36.4},
    "dAC/rUG": {"dH": -7800.0, "dS": -21.6},
    "dAG/rUC": {"dH": -7000.0, "dS": -19.7},
    "dAT/rUA": {"dH": -8300.0, "dS": -23.9},

    "dCA/rGU": {"dH": -10400.0, "dS": -28.4},
    "dCC/rGG": {"dH": -12800.0, "dS": -31.9},
    "dCG/rGC": {"dH": -16300.0, "dS": -47.1},
    "dCT/rGA": {"dH": -9100.0, "dS": -23.5},

    "dGA/rCU": {"dH": -8600.0, "dS": -22.9},
    "dGC/rCG": {"dH": -8000.0, "dS": -17.1},
    "dGG/rCC": {"dH": -9300.0, "dS": -23.2},
    "dGT/rCA": {"dH": -5900.0, "dS": -12.3},

    "dTA/rAU": {"dH": -7800.0, "dS": -23.2},
    "dTC/rAG": {"dH": -5500.0, "dS": -13.5},
    "dTG/rAC": {"dH": -9000.0, "dS": -26.1},
    "dTT/rAA": {"dH": -7800.0, "dS": -21.9},
}

INIT = {"dH": 1900.0, "dS": -3.9}


# ============================================================
# CORE FUNCTIONS
# ============================================================

def validate_rna(seq):
    seq = str(seq).strip().upper()
    if not seq or any(b not in "AUCG" for b in seq):
        raise ValueError(f"Invalid RNA sequence: {seq}")
    return seq


def validate_dna(seq):
    seq = str(seq).strip().upper()
    if not seq or any(b not in "ATCG" for b in seq):
        raise ValueError(f"Invalid DNA sequence: {seq}")
    return seq


def rna_to_target_dna(pbs):
    comp = {"A": "T", "U": "A", "C": "G", "G": "C"}
    return "".join(comp[b] for b in validate_rna(pbs))


def reverse(seq):
    return seq[::-1]


def compute_dh_ds(pbs, target_dna):
    pbs = validate_rna(pbs)
    target_dna = validate_dna(target_dna)

    dna_5to3 = reverse(target_dna)
    rna_3to5 = reverse(pbs)

    dH = INIT["dH"]
    dS = INIT["dS"]

    for i in range(len(dna_5to3) - 1):
        key = f"d{dna_5to3[i:i+2]}/r{rna_3to5[i:i+2]}"
        p = NN_PARAMS[key]
        dH += p["dH"]
        dS += p["dS"]

    return dH, dS


def calc_tm(dH, dS, conc, na):
    # base NN equation
    tm = dH / (dS + 1.99 * math.log(conc / 4.0)) - 273.15

    # Wetmur 91 sodium correction
    tm += 16.6 * math.log10(na / (1 + 0.7 * na)) + 3.83

    return tm


def score_one_pbs(pbs):
    target = rna_to_target_dna(pbs)
    dH, dS = compute_dh_ds(pbs, target)
    tm = calc_tm(dH, dS, NUCLEIC_ACID_CONC, NA_CONC)

    return {
        "pbs": pbs,
        "target_dna": target,
        "tm": tm
    }


# ============================================================
# RUN MODES
# ============================================================

def run_single():
    print("=== SINGLE PBS MODE ===")
    result = score_one_pbs(PBS_SEQUENCE)

    print(f"PBS:        {result['pbs']}")
    print(f"Target DNA: {result['target_dna']}")
    print(f"Tm (°C):    {result['tm']:.2f}")


def run_file():
    print("=== FILE MODE ===")

    df = pd.read_csv(INPUT_CSV, dtype=str)

    if not {"ID", "pbs"}.issubset(df.columns):
        raise ValueError("CSV must contain ID and pbs columns")

    df["pbs"] = df["pbs"].str.strip().str.upper()

    results = []
    for _, row in df.iterrows():
        try:
            r = score_one_pbs(row["pbs"])
            results.append(r)
        except Exception as e:
            results.append({
                "pbs": row["pbs"],
                "target_dna": None,
                "tm": None
            })
            print(f"Error on {row['pbs']}: {e}")

    out = pd.DataFrame({
        "ID": df["ID"],
        "pbs": df["pbs"],
        "target_dna": [r["target_dna"] for r in results],
        "tm": [r["tm"] for r in results],
    })

    out.to_csv(OUTPUT_CSV, index=False)
    print(f"Saved → {OUTPUT_CSV}")


# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":
    if MODE == "single":
        run_single()
    elif MODE == "file":
        run_file()
    else:
        raise ValueError("MODE must be 'single' or 'file'")