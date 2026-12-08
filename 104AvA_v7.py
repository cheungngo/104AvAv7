#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
STUDY 104AvA (v7.0): Maca (Lepidium meyenii) Multi-Tier Human Genetic Causal
                     Validation — Cache-First 17-Trait GWAS, Double-Gzip-Safe
                     Bryois 2022 Allele-Harmonized SMR (F>=10 Primary Tier) +
                     Sign-Guarded Satterthwaite-HEIDI + Cis-IVW/Weighted-Median
                     MR + Full 5-Hypothesis Coloc, ACAT-Calibrated Adams 2024
                     Symptom TWAS, Within-Gene Symptom-Polarity Heterogeneity
                     Audit, Position-Strided M_eff + ACAT-V, 6 Vector Figures &
                     Synapse Ledger JSON Export
================================================================================
Author:  Ngo Cheung / Synapse Ledger (https://cgr-v2.grok.me/)
Version: 104AvA v7.0 (Standalone 100% Open-Access Single-Cell Google Colab Script)

Key Upgrades in v7.0 (over v6.0, reusing `cache_v4/` & cached Zenodo `snp_pos`):
  1. Multi-Layer Gzip Peeling (`smart_open_text`) + Fast Bryois `MAF` Parsing:
     - Peels arbitrary nested gzip wrappers (fixing Zenodo 7276971's double-
       gzipped `snp_pos.txt.gz`) to unlock ~100% `snp_pos_harmonized` Bryois
       sign verification (`b_SMR`, `p_HEIDI`, `b_cis_IVW`, `b_cis_WM`).
     - Extracts `effect_allele`, `other_allele`, and `MAF` from `snp_pos.txt.gz`
       for dual-source palindromic AF guarding (`af_g` / `maf_eqtl`).
  2. Verified SMR vs. ACAT-TWAS Directional Concordance & Multi-Omic Bridge:
     - Tracks directional sign agreement (`b_SMR` vs `TWAS_Z`) when both are
       available and verified, and reports verified `b_SMR` & `p_HEIDI` in the
       significance-filtered multi-omic bridge.
  3. Retains All v6.0 Statistical Calibrations & Schema Compatibility:
     - Two-tier instrument-strength SMR (`F_stat >= 10`, `p_eqtl < 1e-4`),
       full 5-hypothesis Coloc (`W_gwas=0.04`, `W_eqtl=0.0225`), Weighted Median
       cis-MR + Cochran's Q IV heterogeneity (`n_cis_iv >= 3`), ACAT-calibrated
       Adams 2024 TWAS, 12-symptom polarity Q-audit, position-strided `M_eff`
       (`max_snps=500`) + `ACAT-V`, chrX (`SYN1`) audit, 6 vector figures, and
       8 built-in unit tests (adding double-gzip + Bryois Zenodo schema test).
================================================================================
"""

import io
import os
import re
import gzip
import time
import json
import math
import shutil
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Iterable

import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ==============================================================================
# 0. GOOGLE DRIVE MOUNT & SHARED 104A / 082A / 106A PATHS
# ==============================================================================
if os.path.exists("/content") and not os.path.exists("/content/drive/MyDrive"):
    from google.colab import drive
    drive.mount("/content/drive")

DRIVE_STUDIES_ROOT = Path("/content/drive/MyDrive/Dr Uccello/00_Studies")
DRIVE_104_ROOT = DRIVE_STUDIES_ROOT / "104_Maca_Fatigue_Avolition"
BASE_DIR = DRIVE_104_ROOT if os.path.exists("/content/drive/MyDrive") else Path("./104_Maca_Fatigue_Avolition")

CONFIG = {
    "STUDY_ID": "104AvA",
    "VERSION": "v7.0",
    "BASE_DIR": str(BASE_DIR),
    "CACHE_DIR": str(BASE_DIR / "104AvA_data" / "cache_v4"),   # Reuses v4 cis-SNP, FAAH & Zenodo snp_pos caches!
    "OUT_DIR": str(BASE_DIR / "104AvA_data" / "output_v7"),
    "FIG_DIR": str(BASE_DIR / "104AvA_data" / "output_v7" / "figures"),
    "TMP_DIR": "/tmp/104AvA_v7_work",
    # Shared Z_GWAS & Z_proximity Roots
    "Z_GWAS_ROOT": str(DRIVE_STUDIES_ROOT / "Z_GWAS"),
    "ADAMS_GWAS_DIR": str(DRIVE_STUDIES_ROOT / "Z_GWAS" / "MDD_Adams2024"),
    "ADAMS_TWAS_DIR": str(DRIVE_STUDIES_ROOT / "Z_proximity" / "proximity" / "mdd_sx"),
    # Shared Offline 1000G EUR PLINK Panel & Raw Bryois 2022 eQTLs (from 082AvB)
    "PLINK_REF_PREFIX": str(DRIVE_STUDIES_ROOT / "082_Depression_symptoms" / "082AvB_data" / "ref_1000g_eur" / "g1000_eur"),
    "RAW_BRYOIS_DIR": str(DRIVE_STUDIES_ROOT / "082_Depression_symptoms" / "082AvB_data" / "raw_bryois"),
    "BRYOIS_SNP_POS_ZENODO_URL": "https://zenodo.org/records/7276971/files/snp_pos.txt.gz?download=1",
    # Cross-Study Multi-Omic Bridges (082A & 106A)
    "BRIDGE_082AVC": str(DRIVE_STUDIES_ROOT / "082_Depression_symptoms" / "082AvC_data" / "output_v4" / "082AvC_v4_GSE213982_pseudobulk_DE.csv"),
    "BRIDGE_082AVD": str(DRIVE_STUDIES_ROOT / "082_Depression_symptoms" / "082AvD_data" / "output_v5" / "082AvD_v5_donor_differential_coupling.csv"),
    "BRIDGE_082AVF": str(DRIVE_STUDIES_ROOT / "082_Depression_symptoms" / "082AvF_data" / "output_v5" / "082AvF_v5_5cohort_gene_meta_and_tissue_mod.csv"),
    "BRIDGE_106AVA": str(DRIVE_STUDIES_ROOT / "106_scz_epi" / "106AvA_v7_output" / "106AvA_v7_genomewide_gene_trajectories.csv"),
    "BRIDGE_106AVC": str(DRIVE_STUDIES_ROOT / "106_scz_epi" / "106AvC_v3_output" / "106AvC_v3_tri_study_bridge_genomewide.csv"),
    # Statistical & QC Parameters
    "CIS_CACHE_PAD_BP": 250_000,
    "GENE_TEST_PAD_BP": 50_000,
    "LD_MEFF_MAX_SNPS": 500,
    "ABF_PRIOR_W_GWAS": 0.04,
    "ABF_PRIOR_W_EQTL": 0.0225,   # 0.15^2 standard coloc quantitative eQTL prior
    "SMR_PRIMARY_P_EQTL": 1e-4,
    "SMR_PRIMARY_F_MIN": 10.0,
    "SMR_EXPLORATORY_P_EQTL": 1e-3,
    "HEIDI_MAX_SNPS": 20,
    "HEIDI_R2_LO": 0.05,
    "HEIDI_R2_HI": 0.90,
    "CIS_MR_P_THRESH": 1e-3,
    "CIS_MR_R2_CLUMP": 0.10,
    "CIS_MR_MAX_IVS": 10,
    "PALINDROME_AF_LO": 0.42,
    "PALINDROME_AF_HI": 0.58,
    "N_PERM": 10_000,
    "RNG_SEED": 1042026,
    "TIMEOUT_SEC": 180,
}

ADAMS2024_GWAS_FILES = {
    "MDD1_Depressed":        "mdd_symptoms_2023-Clin-MDD1_depressed.txt.gz",
    "MDD2_Anhedonia":        "mdd_symptoms_2023-Clin-MDD2_anhedonia.txt.gz",
    "MDD3a_WtLoss":          "mdd_symptoms_2023-Clin-MDD3a_weightLoss.txt.gz",
    "MDD3b_WtGain":          "mdd_symptoms_2023-Clin-MDD3b_weightGain.txt.gz",
    "MDD4a_SleepProb":       "mdd_symptoms_2023-Clin-MDD4a_sleepProb.txt.gz",
    "MDD4b_SleepMore":       "mdd_symptoms_2023-Clin-MDD4b_sleepMore.txt.gz",
    "MDD5a_PsychomotorFast": "mdd_symptoms_2023-Clin-MDD5a_psychomotorFast.txt.gz",
    "MDD5b_PsychomotorSlow": "mdd_symptoms_2023-Clin-MDD5b_psychomotorSlow.txt.gz",
    "MDD6_Fatigue":          "mdd_symptoms_2023-Clin-MDD6_fatigue.txt.gz",
    "MDD7_Worthless":        "mdd_symptoms_2023-Clin-MDD7_worthless.txt.gz",
    "MDD8_Concentration":    "mdd_symptoms_2023-Clin-MDD8_concentration.txt.gz",
    "MDD9_Death":            "mdd_symptoms_2023-Clin-MDD9_death.txt.gz",
}

LOCAL_EXTRA_GWAS = {
    "Anxiety_Strom2026": ("Anxiety_2026_Strom/ANX_2026_daner_fullANX_v12_woUTAH_11022026.gz", "GRCh37", 418_500),
    "eoMDD_Nordic2025":  ("MDD_shorter2025/Nordic_eoMDD_formatted.txt.gz",                    "GRCh37", 180_000),
    "SCZ_PGC3":          ("pgc_tran/PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv.gz",    "GRCh37", 130_644),
}

EBI_EXTRA_GWAS = {
    "OCD_PGC":     ["GCST90018886", "GCST005115"],
    "Anxiety_MVP": ["GCST90018815", "GCST009493"],
}

TRAIT_N_EFF = {
    **{k: 50_000 for k in ADAMS2024_GWAS_FILES},
    "Anxiety_Strom2026": 418_500,
    "eoMDD_Nordic2025":  180_000,
    "SCZ_PGC3":          130_644,
    "OCD_PGC":           50_000,
    "Anxiety_MVP":       175_000,
}

ALL_TRAIT_ORDER = (
    list(ADAMS2024_GWAS_FILES.keys())
    + ["OCD_PGC", "Anxiety_MVP", "Anxiety_Strom2026", "eoMDD_Nordic2025", "SCZ_PGC3"]
)

SYMPTOM_DOMAINS = {
    "Atypical_Fatigue_Anabolic": ["MDD6_Fatigue", "MDD4b_SleepMore", "MDD3b_WtGain"],
    "Melancholic_Catabolic":     ["MDD3a_WtLoss", "MDD4a_SleepProb", "MDD9_Death"],
    "Cognitive_Affective":       ["MDD1_Depressed", "MDD2_Anhedonia", "MDD7_Worthless", "MDD8_Concentration"],
    "Psychomotor":               ["MDD5a_PsychomotorFast", "MDD5b_PsychomotorSlow"],
    "OCD_Anxiety_All":           ["OCD_PGC", "Anxiety_MVP", "Anxiety_Strom2026"],
    "Transdiagnostic_Psych":     ["eoMDD_Nordic2025", "SCZ_PGC3"],
}

TWAS_DOMAIN_KEYWORDS = {
    "Atypical_Fatigue_Anabolic": ("mdd6", "fatigue", "mdd4b", "sleepmore", "mdd3b", "weightgain", "wtgain"),
    "Melancholic_Catabolic":     ("mdd3a", "weightloss", "wtloss", "mdd4a", "sleepprob", "mdd9", "death"),
    "Cognitive_Affective":       ("mdd1", "depressed", "mdd2", "anhedonia", "mdd7", "worthless", "mdd8", "concentration"),
    "Psychomotor":               ("mdd5a", "psychomotorfast", "mdd5b", "psychomotorslow"),
}

# Dual-Build Coordinates: (chr, start_37, end_37, start_38, end_38, tier, is_core23)
MACA_TARGET_LOCI = {
    "FAAH":     ("1",  46860027,  46879586,  46394355,  46413914,  "Tier1_eCB_PPAR",          True),
    "CNR1":     ("6",  88849584,  88875767,  88139865,  88166048,  "Tier1_eCB_PPAR",          True),
    "PPARG":    ("3",  12328867,  12475855,  12287368,  12434356,  "Tier1_eCB_PPAR",          True),
    "PPARA":    ("22", 46546424,  46639653,  46150547,  46243756,  "Tier1_eCB_PPAR",          True),
    "NAPEPLD":  ("7",  102741664, 102788318, 103101217, 103147871, "Tier1_eCB_PPAR",          False),
    "MGLL":     ("3",  127407913, 127542068, 127689070, 127823225, "Tier1_eCB_PPAR",          False),
    "CNR2":     ("1",  24200797,  24239851,  23874307,  23913361,  "Tier1_eCB_PPAR",          False),
    "NR3C1":    ("5",  142657496, 142815077, 143277931, 143435512, "Tier2_HPA_Synaptic",      True),
    "FKBP5":    ("6",  35541362,  35696360,  35573585,  35728583,  "Tier2_HPA_Synaptic",      True),
    "AKT1":     ("14", 105235686, 105262080, 104769349, 104795743, "Tier2_HPA_Synaptic",      True),
    "CREB1":    ("2",  208394615, 208470284, 207529892, 207605561, "Tier2_HPA_Synaptic",      True),
    "DLG4":     ("17", 7093209,   7123346,   7189892,   7220029,   "Tier2_HPA_Synaptic",      True),
    "SYN1":     ("X",  47431299,  47479256,  47571900,  47619857,  "Tier2_HPA_Synaptic",      True),
    "BDNF":     ("11", 27676440,  27743605,  27654893,  27722058,  "Tier2_HPA_Synaptic",      True),
    "NTRK2":    ("9",  87283365,  87638505,  84668378,  85023518,  "Tier2_HPA_Synaptic",      False),
    "SYN2":     ("3",  12045880,  12233706,  12004381,  12192207,  "Tier2_HPA_Synaptic",      False),
    "RELA":     ("11", 65421067,  65430443,  65653596,  65662972,  "Tier2_HPA_Synaptic",      False),
    "BCL2":     ("18", 60790579,  60987361,  63123346,  63320128,  "Tier2_HPA_Synaptic",      False),
    "SIRT1":    ("10", 69644427,  69678147,  67884669,  67918390,  "Tier3_Mito_Biogenesis",   True),
    "PPARGC1A": ("4",  23793644,  23891704,  23792021,  23890081,  "Tier3_Mito_Biogenesis",   True),
    "NRF1":     ("7",  129251573, 129396922, 129611719, 129757068, "Tier3_Mito_Biogenesis",   True),
    "NFE2L2":   ("2",  178095031, 178129859, 177230303, 177265131, "Tier3_Mito_Biogenesis",   True),
    "TFAM":     ("10", 60145079,  60155780,  58385322,  58396023,  "Tier3_Mito_Biogenesis",   True),
    "GPX1":     ("3",  49394609,  49395793,  49357176,  49358360,  "Tier3_Mito_Biogenesis",   True),
    "SOD2":     ("6",  160099968, 160114173, 159669069, 159683274, "Tier3_Mito_Biogenesis",   True),
    "MAPK14":   ("6",  35995454,  36079013,  36027677,  36111236,  "Tier3_Mito_Biogenesis",   False),
    "CASP3":    ("4",  185548850, 185570663, 184627696, 184649509, "Tier3_Mito_Biogenesis",   False),
    "ACHE":     ("7",  100487615, 100494594, 100889994, 100896973, "Tier4_Cholinergic_Gut5HT", True),
    "BCHE":     ("3",  165490692, 165555260, 165772905, 165837473, "Tier4_Cholinergic_Gut5HT", True),
    "CHAT":     ("10", 50817141,  50901925,  49609184,  49693968,  "Tier4_Cholinergic_Gut5HT", False),
    "HTR1A":    ("5",  63255875,  63258129,  63957877,  63960131,  "Tier4_Cholinergic_Gut5HT", False),
    "TPH1":     ("11", 18042073,  18062364,  18020526,  18040817,  "Tier4_Cholinergic_Gut5HT", False),
    "SLC6A3":   ("5",  1392905,   1445543,   1392794,   1445430,   "Benchmark_Bupropion_DAT", True),
    "SLC6A2":   ("16", 55689542,  55740104,  55655630,  55706192,  "Benchmark_Bupropion_NET", True),
    "SLC6A4":   ("17", 28521337,  28563020,  30194319,  30235968,  "Benchmark_SSRI_SERT",     True),
}

MACA_TIERS = [
    "Tier1_eCB_PPAR",
    "Tier2_HPA_Synaptic",
    "Tier3_Mito_Biogenesis",
    "Tier4_Cholinergic_Gut5HT",
]

TIER_ORDER = MACA_TIERS + [
    "Benchmark_Bupropion_DAT",
    "Benchmark_Bupropion_NET",
    "Benchmark_SSRI_SERT",
]

FAAH_C385A_RSID = "rs324420"
FAAH_C385A_POS37 = 46_870_761
FAAH_C385A_POS38 = 46_405_089


# ==============================================================================
# 1. HTTP SESSION, MULTI-GZIP OPENER & STATISTICAL UTILITIES
# ==============================================================================
def make_session() -> requests.Session:
    s = requests.Session()
    retry = Retry(total=4, backoff_factor=1.5, status_forcelist=[429, 500, 502, 503, 504])
    s.mount("https://", HTTPAdapter(max_retries=retry))
    s.mount("http://", HTTPAdapter(max_retries=retry))
    s.headers.update({"User-Agent": "SynapseLedger-104AvA/7.0"})
    return s


SESSION = make_session()


def ensure_dirs():
    for k in ("CACHE_DIR", "OUT_DIR", "FIG_DIR", "TMP_DIR"):
        Path(CONFIG[k]).mkdir(parents=True, exist_ok=True)


@contextmanager
def smart_open_text(path: Path):
    """Opens plain, single-gzipped, or multi-gzipped (e.g. Zenodo Bryois) text files cleanly."""
    stack = []
    try:
        stream = open(path, "rb")
        stack.append(stream)
        while stream.peek(2)[:2] == b"\x1f\x8b":
            gz = gzip.GzipFile(fileobj=stream, mode="rb")
            stack.append(gz)
            stream = io.BufferedReader(gz)
            stack.append(stream)
        txt = io.TextIOWrapper(stream, encoding="utf-8", errors="ignore")
        stack.append(txt)
        yield txt
    finally:
        for h in reversed(stack):
            try:
                h.close()
            except Exception:
                pass


def normalize_chrom(raw: str) -> str:
    ch = raw.strip().upper().replace("CHR", "")
    if ch == "23":
        return "X"
    if ch == "24":
        return "Y"
    return ch


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(p, np.nan)
    v = np.isfinite(p)
    pv = p[v]
    if len(pv) == 0:
        return out
    order = np.argsort(pv)
    q = np.minimum.accumulate((pv[order] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
    res = np.empty(len(pv))
    res[order] = np.clip(q, 0.0, 1.0)
    out[v] = res
    return out


def cauchy_acat_p(pvals: np.ndarray, weights: Optional[np.ndarray] = None) -> float:
    """
    Cauchy Combination Test (ACAT; Liu & Xie 2020) — calibrated under arbitrary
    positive correlation across SNPs or tissues. Uses asymptotic `1 / (pi * p)`
    for extreme tiny p-values to avoid tan() overflow.
    """
    p = np.asarray(pvals, dtype=np.float64)
    valid = np.isfinite(p) & (p > 0.0) & (p <= 1.0)
    p = p[valid]
    if len(p) == 0:
        return np.nan
    if len(p) == 1:
        return float(p[0])
    if weights is None:
        w = np.full(len(p), 1.0 / len(p), dtype=np.float64)
    else:
        w = np.asarray(weights, dtype=np.float64)[valid]
        w = w / max(1e-18, float(np.sum(w)))

    p_clip = np.clip(p, 1e-300, 1.0 - 1e-15)
    is_tiny = p_clip < 1e-15
    t_terms = np.empty_like(p_clip)
    t_terms[is_tiny] = 1.0 / (math.pi * p_clip[is_tiny])
    t_terms[~is_tiny] = np.tan((0.5 - p_clip[~is_tiny]) * math.pi)
    T = float(np.sum(w * t_terms))
    if T > 1e15:
        p_out = 1.0 / (math.pi * T)
    else:
        p_out = 0.5 - math.atan(T) / math.pi
    return float(min(1.0, max(1e-300, p_out)))


def complement_allele(a: str) -> str:
    return {"A": "T", "T": "A", "C": "G", "G": "C"}.get(a.upper(), "")


def is_palindromic(a1: str, a2: str) -> bool:
    return {a1.upper(), a2.upper()} in ({"A", "T"}, {"C", "G"})


def detect_build_from_faah(rsid: str, chrom: str, pos: int) -> Tuple[bool, Optional[str]]:
    rs_clean = rsid.strip().lower()
    if chrom == "1" and pos == FAAH_C385A_POS37:
        return True, "GRCh37"
    if chrom == "1" and pos == FAAH_C385A_POS38:
        return True, "GRCh38"
    if rs_clean == FAAH_C385A_RSID:
        if 46_800_000 <= pos <= 46_950_000:
            return True, "GRCh37"
        if 46_350_000 <= pos <= 46_460_000:
            return True, "GRCh38"
        return True, None
    return False, None


def orient_faah_c385a_z(z_raw: float, a1: str, a2: str) -> Tuple[float, str]:
    a1u, a2u = a1.strip().upper(), a2.strip().upper()
    if a1u == "A":
        return z_raw, "A(direct)"
    if a2u == "A":
        return -z_raw, "A(flipped_from_A2)"
    if a1u == "T" and a2u == "G":
        return z_raw, "A(strand_T)"
    if a2u == "T" and a1u == "G":
        return -z_raw, "A(strand_T_flipped)"
    return np.nan, f"unoriented({a1u}/{a2u})"


def harmonize_gwas_eqtl_pair(
    gwas_df: pd.DataFrame, eqtl_df: pd.DataFrame
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """
    Harmonize Bryois eQTL effect alleles (`a1_eqtl`, `a2_eqtl`, optional `maf_eqtl`)
    against GWAS effect alleles (`a1`, `a2`, `af`). Flips `b_eqtl` when reversed;
    drops ambiguous palindromic SNPs when AF/MAF is in [0.42, 0.58] or unavailable.
    """
    m = pd.merge(gwas_df, eqtl_df, on="rsid", how="inner").dropna(subset=["beta", "se", "b_eqtl", "se_eqtl"])
    m = m[(m["se"] > 0) & (m["se_eqtl"] > 0)].reset_index(drop=True)
    stats_ct: Dict[str, object] = {
        "aligned": 0, "flipped": 0, "dropped": 0, "rsid_only": 0,
        "allele_mode": "rsid_only_unverified", "sign_verified": False,
    }
    if m.empty:
        return m, stats_ct

    has_eq_al = ("a1_eqtl" in m.columns) and (m["a1_eqtl"].fillna("").astype(str).str.strip() != "").any()
    has_gw_al = ("a1" in m.columns) and (m["a1"].fillna("").astype(str).str.strip() != "").any()
    if not (has_eq_al and has_gw_al):
        stats_ct["rsid_only"] = len(m)
        return m, stats_ct

    keep = np.ones(len(m), dtype=bool)
    flip = np.ones(len(m), dtype=np.float64)

    a1_g = m["a1"].fillna("").astype(str).str.upper().str.strip().values
    a2_g = m["a2"].fillna("").astype(str).str.upper().str.strip().values
    a1_e = m["a1_eqtl"].fillna("").astype(str).str.upper().str.strip().values
    a2_e = m["a2_eqtl"].fillna("").astype(str).str.upper().str.strip().values if "a2_eqtl" in m.columns else np.full(len(m), "")
    af_g = m["af"].values if "af" in m.columns else np.full(len(m), np.nan)
    maf_e = m["maf_eqtl"].values if "maf_eqtl" in m.columns else np.full(len(m), np.nan)
    lo, hi = CONFIG["PALINDROME_AF_LO"], CONFIG["PALINDROME_AF_HI"]

    for i in range(len(m)):
        xg1, xg2, xe1, xe2 = a1_g[i], a2_g[i], a1_e[i], a2_e[i]
        if not (xg1 and xe1):
            keep[i] = False
            stats_ct["rsid_only"] += 1
            continue
        if xg2 and is_palindromic(xg1, xg2):
            af_use = af_g[i] if math.isfinite(af_g[i]) else maf_e[i]
            if (not math.isfinite(af_use)) or (lo <= af_use <= hi):
                keep[i] = False
                stats_ct["dropped"] += 1
                continue
        if xg1 == xe1 and (not xg2 or not xe2 or xg2 == xe2):
            stats_ct["aligned"] += 1
        elif (xg2 and xg2 == xe1) and (not xe2 or xg1 == xe2):
            flip[i] = -1.0
            stats_ct["flipped"] += 1
        elif not (xg2 and is_palindromic(xg1, xg2)):
            cg1, cg2 = complement_allele(xg1), complement_allele(xg2)
            if cg1 == xe1 and (not cg2 or not xe2 or cg2 == xe2):
                stats_ct["aligned"] += 1
            elif (cg2 and cg2 == xe1) and (not xe2 or cg1 == xe2):
                flip[i] = -1.0
                stats_ct["flipped"] += 1
            else:
                keep[i] = False
                stats_ct["dropped"] += 1
        else:
            keep[i] = False
            stats_ct["dropped"] += 1

    m = m.loc[keep].copy().reset_index(drop=True)
    m["b_eqtl"] = m["b_eqtl"].values * flip[keep]
    n_ok = int(stats_ct["aligned"]) + int(stats_ct["flipped"])
    if n_ok > 0:
        stats_ct["allele_mode"] = "snp_pos_harmonized"
        stats_ct["sign_verified"] = True
    return m, stats_ct


# ==============================================================================
# 2. MULTI-SCHEMA GWAS PARSER & CACHE-FIRST CIS-SNP LOADER
# ==============================================================================
def _build_windows(build: str, pad: int) -> Dict[str, List[Tuple[str, int, int]]]:
    wins: Dict[str, List[Tuple[str, int, int]]] = {}
    for g, (ch, s37, e37, s38, e38, _, _) in MACA_TARGET_LOCI.items():
        s, e = (s38, e38) if build == "GRCh38" else (s37, e37)
        wins.setdefault(ch, []).append((g, max(1, s - pad), e + pad))
    return wins


def parse_gwas_header_v4(header_line: str) -> Optional[Dict[str, object]]:
    clean = header_line.strip()
    if not clean:
        return None
    if "\t" in clean:
        raw_cols, sep = clean.split("\t"), "\t"
    elif "," in clean and " " not in clean:
        raw_cols, sep = clean.split(","), ","
    else:
        raw_cols, sep = clean.split(), None
    hdr = [h.lstrip("#").lower().strip() for h in raw_cols]

    ic = next((hdr.index(c) for c in ("chromosome", "hm_chrom", "chrom", "chr") if c in hdr), -1)
    ip = next((hdr.index(c) for c in ("base_pair_location", "hm_pos", "pos_b38", "pos_b37", "pos", "bp", "position") if c in hdr), -1)
    ir = next((hdr.index(c) for c in ("rsid", "hm_rsid", "id", "snp", "snpname", "markername", "variant_id") if c in hdr), -1)
    ia1 = next((hdr.index(c) for c in ("effect_allele", "hm_effect_allele", "tested_allele", "a1", "ea", "alt", "allele1") if c in hdr), -1)
    ia2 = next((hdr.index(c) for c in ("other_allele", "hm_other_allele", "a2", "nea", "ref", "allele2") if c in hdr), -1)
    ib = next((hdr.index(c) for c in ("beta", "hm_beta", "effect_size", "b", "effect", "log_odds", "logor") if c in hdr), -1)
    ior = next((hdr.index(c) for c in ("odds_ratio", "or") if c in hdr), -1)
    is_ = next((hdr.index(c) for c in ("standard_error", "se", "stderr", "se_gc") if c in hdr), -1)
    iz = next((hdr.index(c) for c in ("z", "zscore", "z_score") if c in hdr), -1)
    ipv = next((hdr.index(c) for c in ("p_value", "pvalue_gc", "pval", "p", "p-value", "pvalue") if c in hdr), -1)
    iaf = next((hdr.index(c) for c in ("effect_allele_frequency", "hm_effect_allele_frequency", "eaf", "af", "frq_a", "freq", "pooled_alt_af") if c in hdr), -1)

    is_or = False
    if ib < 0 and ior >= 0:
        ib, is_or = ior, True
    if min(ic, ip, ipv) < 0 or (iz < 0 and min(ib, is_) < 0):
        return None
    return {
        "sep": sep, "c": ic, "p": ip, "r": ir, "a1": ia1, "a2": ia2,
        "b": ib, "s": is_, "z": iz, "pv": ipv, "af": iaf, "is_or": is_or,
    }


def extract_cis_snps_from_lines(
    line_iter: Iterable[str], trait: str, source_acc: str, default_build: str = "GRCh37"
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    header_line = ""
    for line in line_iter:
        s = line.strip()
        if not s or s.startswith("##"):
            continue
        header_line = s
        break

    faah_hit: Dict[str, object] = {
        "trait": trait, "source_acc": source_acc, "rsid": FAAH_C385A_RSID,
        "found": False, "build": default_build, "chr": "1", "pos": np.nan,
        "a1": "", "a2": "", "orientation": "not_found",
        "beta_FAAH_LoF": np.nan, "se_FAAH_LoF": np.nan,
        "Z_FAAH_LoF": np.nan, "p_FAAH_LoF": np.nan,
    }
    idx = parse_gwas_header_v4(header_line)
    if not idx:
        return pd.DataFrame(), faah_hit

    sep = idx["sep"]
    ic, ip, ir, ia1, ia2 = idx["c"], idx["p"], idx["r"], idx["a1"], idx["a2"]
    ib, is_, iz, ipv, iaf, is_or = idx["b"], idx["s"], idx["z"], idx["pv"], idx["af"], idx["is_or"]
    req_max = max(v for v in (ic, ip, ipv, ib, is_, iz) if v >= 0)

    pad = CONFIG["CIS_CACHE_PAD_BP"]
    wins37, wins38 = _build_windows("GRCh37", pad), _build_windows("GRCh38", pad)
    target_chroms = set(wins37.keys()) | {"1"}
    rows37, rows38 = [], []
    detected_build: Optional[str] = None

    for line in line_iter:
        stripped = line.strip()
        if not stripped:
            continue
        parts = stripped.split(sep) if sep else stripped.split()
        if len(parts) <= req_max:
            continue
        ch = normalize_chrom(parts[ic])
        rs = parts[ir].strip() if (ir >= 0 and len(parts) > ir) else ""
        if ch not in target_chroms and rs.lower() != FAAH_C385A_RSID:
            continue
        try:
            pos = int(float(parts[ip]))
            pv = float(parts[ipv])
            b_val, se_val = np.nan, np.nan
            if ib >= 0 and is_ >= 0:
                b_raw = float(parts[ib])
                se_val = float(parts[is_])
                if is_or:
                    if b_raw <= 0:
                        continue
                    b_val = math.log(b_raw)
                else:
                    b_val = b_raw
                if se_val <= 0:
                    continue
                z_raw = b_val / se_val if iz < 0 else float(parts[iz])
            else:
                z_raw = float(parts[iz])
            af_val = float(parts[iaf]) if (iaf >= 0 and len(parts) > iaf and parts[iaf] not in ("", "NA", "nan", ".")) else np.nan
        except ValueError:
            continue
        if not (math.isfinite(z_raw) and math.isfinite(pv)):
            continue

        a1 = parts[ia1].strip().upper() if (ia1 >= 0 and len(parts) > ia1) else ""
        a2 = parts[ia2].strip().upper() if (ia2 >= 0 and len(parts) > ia2) else ""
        rs_out = rs if rs else f"{ch}:{pos}"

        is_faah, b_det = detect_build_from_faah(rs, ch, pos)
        if b_det:
            detected_build = b_det
        if is_faah:
            z_lof, orient_lbl = orient_faah_c385a_z(z_raw, a1, a2)
            sign_flip = 1.0 if (math.isfinite(z_lof) and z_raw != 0 and math.copysign(1.0, z_lof) == math.copysign(1.0, z_raw)) else -1.0
            b_lof = (b_val * sign_flip) if (math.isfinite(b_val) and math.isfinite(z_lof)) else np.nan
            faah_hit = {
                "trait": trait, "source_acc": source_acc, "rsid": rs_out,
                "found": True, "build": detected_build or default_build, "chr": ch, "pos": pos,
                "a1": a1, "a2": a2, "orientation": orient_lbl,
                "beta_FAAH_LoF": round(b_lof, 5) if math.isfinite(b_lof) else np.nan,
                "se_FAAH_LoF": round(se_val, 5) if math.isfinite(se_val) else np.nan,
                "Z_FAAH_LoF": round(z_lof, 3) if math.isfinite(z_lof) else np.nan,
                "p_FAAH_LoF": float(pv),
            }

        if ch in wins37:
            for g, s, e in wins37[ch]:
                if s <= pos <= e:
                    rows37.append((g, ch, pos, rs_out, a1, a2, b_val, se_val, z_raw, pv, af_val))
            for g, s, e in wins38[ch]:
                if s <= pos <= e:
                    rows38.append((g, ch, pos, rs_out, a1, a2, b_val, se_val, z_raw, pv, af_val))

    if detected_build is None:
        g37, g38 = len({r[0] for r in rows37}), len({r[0] for r in rows38})
        detected_build = "GRCh38" if g38 > g37 else ("GRCh37" if g37 > g38 else default_build)
    faah_hit["build"] = detected_build

    chosen = rows38 if detected_build == "GRCh38" else rows37
    cols = ["gene", "chr", "pos", "rsid", "a1", "a2", "beta", "se", "z", "p", "af"]
    df = pd.DataFrame(chosen, columns=cols)
    if not df.empty:
        df["trait"], df["source_acc"], df["build"] = trait, source_acc, detected_build
        df = df.drop_duplicates(subset=["gene", "chr", "pos", "a1", "a2"], keep="first").reset_index(drop=True)
    return df, faah_hit


def scan_local_gwas_cached(
    path: Path, trait: str, source_acc: str, default_build: str = "GRCh37"
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    c_parq = Path(CONFIG["CACHE_DIR"]) / f"cis_snps_{trait}_v4.parquet"
    c_faah = Path(CONFIG["CACHE_DIR"]) / f"faah_c385a_{trait}_v4.json"
    if c_parq.exists() and c_faah.exists():
        df = pd.read_parquet(c_parq)
        fhit = json.loads(c_faah.read_text())
        if not df.empty:
            print(f"  [Cache Hit] {trait:22s} | build={fhit.get('build')} | loci={df['gene'].nunique():2d}/35 | SNPs={len(df):6d} | FAAH={fhit.get('found')} (Z={fhit.get('Z_FAAH_LoF')})")
            return df, fhit

    tmp_f = Path(CONFIG["TMP_DIR"]) / path.name
    print(f"  [Local Scan] {trait:22s} ({path.name}) ...")
    try:
        shutil.copy2(path, tmp_f)
        with smart_open_text(tmp_f) as fh:
            df, fhit = extract_cis_snps_from_lines(fh, trait, source_acc=source_acc, default_build=default_build)
    finally:
        tmp_f.unlink(missing_ok=True)
    if not df.empty:
        df.to_parquet(c_parq, index=False)
        c_faah.write_text(json.dumps(fhit, indent=1, default=str))
    return df, fhit


def resolve_ebi_url(gcst: str) -> Optional[str]:
    m = re.match(r"GCST(\d+)", gcst)
    if not m:
        return None
    num = int(m.group(1))
    lo = ((num - 1) // 1000) * 1000 + 1
    bucket = f"GCST{lo:0{len(m.group(1))}d}-GCST{lo + 999:0{len(m.group(1))}d}"
    for proto in ("https", "http"):
        base = f"{proto}://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{bucket}/{gcst}/harmonised/"
        try:
            r = SESSION.get(base, timeout=30)
            if r.status_code == 200:
                fs = re.findall(r'href="([^"]+\.h\.tsv\.gz)"', r.text)
                if fs:
                    return base + fs[0]
        except Exception:
            continue
    return None


def scan_ebi_gwas_cached(trait: str, gcsts: List[str]) -> Tuple[pd.DataFrame, Dict[str, object]]:
    c_parq = Path(CONFIG["CACHE_DIR"]) / f"cis_snps_{trait}_v4.parquet"
    c_faah = Path(CONFIG["CACHE_DIR"]) / f"faah_c385a_{trait}_v4.json"
    if c_parq.exists() and c_faah.exists():
        df = pd.read_parquet(c_parq)
        fhit = json.loads(c_faah.read_text())
        if not df.empty:
            print(f"  [Cache Hit] {trait:22s} | acc={fhit.get('source_acc')} | build={fhit.get('build')} | loci={df['gene'].nunique():2d}/35 | SNPs={len(df):6d} | FAAH={fhit.get('found')} (Z={fhit.get('Z_FAAH_LoF')})")
            return df, fhit

    for gcst in gcsts:
        u = resolve_ebi_url(gcst)
        if not u:
            continue
        print(f"  [EBI Stream] {trait:22s} ({gcst}) ...")
        try:
            with SESSION.get(u, stream=True, timeout=CONFIG["TIMEOUT_SEC"]) as resp:
                resp.raise_for_status()
                with gzip.GzipFile(fileobj=resp.raw) as gz:
                    df, fhit = extract_cis_snps_from_lines(
                        (b.decode("utf-8", errors="ignore") for b in gz),
                        trait, source_acc=gcst, default_build="GRCh38",
                    )
            if not df.empty:
                df.to_parquet(c_parq, index=False)
                c_faah.write_text(json.dumps(fhit, indent=1, default=str))
                return df, fhit
        except Exception as exc:
            print(f"    [WARN] {gcst} failed: {exc}")
    return pd.DataFrame(), {"trait": trait, "source_acc": "FAILED", "rsid": FAAH_C385A_RSID, "found": False}


# ==============================================================================
# 3. OFFLINE 1000G EUR PLINK 2-BIT BED DECODER & LD ENGINE
# ==============================================================================
class PlinkLDPanel:
    LUT = np.array([2.0, np.nan, 1.0, 0.0], dtype=np.float32)

    def __init__(self, prefix: Path):
        self.prefix = prefix
        self.bed_path = Path(str(prefix) + ".bed")
        self.bim_path = Path(str(prefix) + ".bim")
        self.fam_path = Path(str(prefix) + ".fam")
        self.available = self.bed_path.exists() and self.bim_path.exists() and self.fam_path.exists()
        self.n_samples = 0
        self.bytes_per_snp = 0
        self.rsid_map: Dict[str, Tuple[int, str, str, str, int]] = {}
        self.pos37_map: Dict[Tuple[str, int], Tuple[int, str, str, str]] = {}

        if self.available:
            with open(self.fam_path, "r") as f:
                self.n_samples = sum(1 for line in f if line.strip())
            self.bytes_per_snp = (self.n_samples + 3) // 4
            with open(self.bed_path, "rb") as fb:
                if fb.read(3) != b"\x6c\x1b\x01":
                    self.available = False

    def index_target_windows(self, pad: int = 250_000):
        if not self.available or self.rsid_map:
            return
        wins37 = _build_windows("GRCh37", pad)
        t0 = time.time()
        with open(self.bim_path, "r") as f:
            for idx, line in enumerate(f):
                parts = line.split()
                if len(parts) < 6:
                    continue
                ch = normalize_chrom(parts[0])
                if ch not in wins37:
                    continue
                pos = int(parts[3])
                if any(s <= pos <= e for _, s, e in wins37[ch]):
                    rs, a1, a2 = parts[1], parts[4].upper(), parts[5].upper()
                    self.rsid_map[rs] = (idx, ch, a1, a2, pos)
                    self.pos37_map[(ch, pos)] = (idx, rs, a1, a2)
        print(f"  [1000G EUR LD] Indexed {len(self.rsid_map):,} variants across 35 cis-windows in {time.time()-t0:.1f}s (n={self.n_samples})")

    def decode_dosages(self, snp_indices: List[int]) -> np.ndarray:
        mat = np.empty((len(snp_indices), self.n_samples), dtype=np.float32)
        with open(self.bed_path, "rb") as fb:
            for i, sidx in enumerate(snp_indices):
                fb.seek(3 + sidx * self.bytes_per_snp)
                raw = np.frombuffer(fb.read(self.bytes_per_snp), dtype=np.uint8)
                codes = np.empty(raw.size * 4, dtype=np.uint8)
                codes[0::4] = raw & 0x03
                codes[1::4] = (raw >> 2) & 0x03
                codes[2::4] = (raw >> 4) & 0x03
                codes[3::4] = (raw >> 6) & 0x03
                mat[i] = self.LUT[codes[: self.n_samples]]
        return mat

    def compute_ld_matrix(self, snp_df: pd.DataFrame, max_snps: int = 500) -> Tuple[np.ndarray, pd.DataFrame]:
        if not self.available or snp_df.empty:
            return np.empty((0, 0)), pd.DataFrame()
        sub = snp_df.head(max_snps).copy()
        matched_rows, bim_idxs, signs = [], [], []
        for _, row in sub.iterrows():
            rs, ch, pos = str(row["rsid"]), str(row["chr"]), int(row["pos"])
            rec = self.rsid_map.get(rs)
            if rec is not None:
                bidx, _, ref_a1, ref_a2, _ = rec
            elif row.get("build", "GRCh37") == "GRCh37" and (ch, pos) in self.pos37_map:
                bidx, _, ref_a1, ref_a2 = self.pos37_map[(ch, pos)]
            else:
                continue
            a1, a2 = str(row["a1"]).upper(), str(row["a2"]).upper()
            sign = 1.0
            if a1 and a2:
                if a1 == ref_a1 and a2 == ref_a2:
                    sign = 1.0
                elif a1 == ref_a2 and a2 == ref_a1:
                    sign = -1.0
                elif not is_palindromic(a1, a2):
                    ca1, ca2 = complement_allele(a1), complement_allele(a2)
                    if ca1 == ref_a1 and ca2 == ref_a2:
                        sign = 1.0
                    elif ca1 == ref_a2 and ca2 == ref_a1:
                        sign = -1.0
                    else:
                        continue
            matched_rows.append(row)
            bim_idxs.append(bidx)
            signs.append(sign)

        if len(bim_idxs) < 2:
            return np.empty((0, 0)), pd.DataFrame(matched_rows)

        dos = self.decode_dosages(bim_idxs)
        keep_mask = np.ones(len(bim_idxs), dtype=bool)
        for i, row in enumerate(matched_rows):
            d = dos[i]
            valid = np.isfinite(d)
            if valid.sum() < 20:
                keep_mask[i] = False
                continue
            mu = float(np.mean(d[valid]))
            af_a1 = mu / 2.0
            if is_palindromic(str(row["a1"]), str(row["a2"])):
                if CONFIG["PALINDROME_AF_LO"] <= af_a1 <= CONFIG["PALINDROME_AF_HI"]:
                    keep_mask[i] = False
                    continue
            d[~valid] = mu
            if float(np.std(d)) < 1e-6:
                keep_mask[i] = False

        if keep_mask.sum() < 2:
            return np.empty((0, 0)), pd.DataFrame()
        dos = dos[keep_mask]
        signs_arr = np.array(signs, dtype=np.float64)[keep_mask]
        matched_df = pd.DataFrame([r for r, k in zip(matched_rows, keep_mask) if k]).reset_index(drop=True)
        matched_df["ld_sign"] = signs_arr

        dos_c = dos - dos.mean(axis=1, keepdims=True)
        sd = np.sqrt(np.sum(dos_c ** 2, axis=1, keepdims=True))
        dos_n = dos_c / np.where(sd > 0, sd, 1.0)
        R = (dos_n @ dos_n.T).astype(np.float64) * np.outer(signs_arr, signs_arr)
        np.fill_diagonal(R, 1.0)
        return np.clip(R, -1.0, 1.0), matched_df


# ==============================================================================
# 4. POSITION-STRIDED M_eff, ACAT-V, WAKEFIELD ABF & LOCUS COVERAGE AUDIT
# ==============================================================================
def li_ji_meff(R: np.ndarray) -> float:
    if R.size == 0 or R.shape[0] < 2:
        return 1.0
    eigvals = np.maximum(0.0, np.linalg.eigvalsh(R))
    meff = sum((1.0 + (lam - math.floor(lam))) if lam >= 1.0 else (lam - math.floor(lam)) for lam in eigvals)
    return max(1.0, min(float(R.shape[0]), float(meff)))


def wakefield_abf_finemap(sub_df: pd.DataFrame, W: float = 0.04) -> Dict[str, object]:
    valid = sub_df.dropna(subset=["z"]).copy()
    if valid.empty:
        return {"cs95_size": np.nan, "top_pip_rsid": "", "top_pip": np.nan, "max_log_abf": np.nan}
    z = valid["z"].values.astype(np.float64)
    V = (valid["se"].values.astype(np.float64)) ** 2 if ("se" in valid.columns and valid["se"].notna().all() and (valid["se"] > 0).all()) else np.full(len(z), 0.002)
    r = W / (V + W)
    log_abf = 0.5 * (np.log(1.0 - r) + r * (z ** 2))
    m = float(np.max(log_abf))
    w = np.exp(log_abf - m)
    pip = w / float(np.sum(w))
    order = np.argsort(-pip)
    cs_idx = int(np.searchsorted(np.cumsum(pip[order]), 0.95)) + 1
    top_i = int(order[0])
    return {
        "cs95_size": min(len(pip), cs_idx),
        "top_pip_rsid": str(valid["rsid"].iloc[top_i]),
        "top_pip": round(float(pip[top_i]), 4),
        "max_log_abf": round(m, 3),
    }


def score_genes_with_ld_acat_and_abf(
    cis_df: pd.DataFrame, ld_panel: PlinkLDPanel
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    if cis_df.empty:
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    pad = CONFIG["GENE_TEST_PAD_BP"]
    ld_cap = CONFIG["LD_MEFF_MAX_SNPS"]
    gene_rows, cs_rows = [], []

    for (trait, gene), grp in cis_df.groupby(["trait", "gene"]):
        if gene not in MACA_TARGET_LOCI:
            continue
        ch, s37, e37, s38, e38, tier, is_core23 = MACA_TARGET_LOCI[gene]
        build = str(grp["build"].iloc[0])
        s, e = (s38, e38) if build == "GRCh38" else (s37, e37)
        sub = grp[(grp["pos"] >= s - pad) & (grp["pos"] <= e + pad)].sort_values("p")
        if sub.empty:
            continue

        pvals = sub["p"].values.astype(np.float64)
        m = len(pvals)
        simes_p = min(1.0, max(1e-300, float(np.min(pvals * m / np.arange(1, m + 1)))))
        acat_p = cauchy_acat_p(pvals)
        lead = sub.iloc[0]

        # Position-strided subset avoids top-p LD clustering bias when m > ld_cap
        meff_val = float(m)
        if ld_panel.available and (float(lead["p"]) < 0.05 or acat_p < 0.05) and m >= 2:
            if m > ld_cap:
                sub_pos = sub.sort_values("pos").reset_index(drop=True)
                stride_idx = np.unique(np.linspace(0, m - 1, ld_cap, dtype=int))
                sub_ld = sub_pos.iloc[stride_idx]
            else:
                sub_ld = sub
            R, _ = ld_panel.compute_ld_matrix(sub_ld, max_snps=ld_cap)
            if R.shape[0] >= 2:
                meff_val = li_ji_meff(R) * (m / float(R.shape[0]))
        meff_p = min(1.0, max(1e-300, float(lead["p"]) * meff_val))

        abf = {"cs95_size": np.nan, "top_pip_rsid": "", "top_pip": np.nan, "max_log_abf": np.nan}
        if simes_p < 0.05 or meff_p < 0.05 or acat_p < 0.05:
            abf = wakefield_abf_finemap(sub, W=CONFIG["ABF_PRIOR_W_GWAS"])
            cs_rows.append({
                "trait": trait, "gene": gene, "tier": tier, "is_core23": is_core23,
                "build": build, "n_snps": m, "M_eff": round(meff_val, 1),
                "lead_rsid": str(lead["rsid"]), "lead_p": float(lead["p"]),
                "simes_p": simes_p, "meff_p": meff_p, "acat_p": acat_p, **abf,
            })

        gene_rows.append({
            "trait": trait, "source_acc": str(lead["source_acc"]), "build": build,
            "gene": gene, "tier": tier, "is_core23": is_core23, "n_snps": m,
            "M_eff": round(meff_val, 1),
            "lead_rsid": str(lead["rsid"]), "lead_a1": str(lead["a1"]), "lead_a2": str(lead["a2"]),
            "lead_Z_raw": round(float(lead["z"]), 3), "lead_p": float(lead["p"]),
            "simes_p": simes_p, "simes_Z_abs": round(float(stats.norm.isf(simes_p / 2.0)), 3),
            "meff_p": meff_p, "meff_Z_abs": round(float(stats.norm.isf(meff_p / 2.0)), 3),
            "acat_p": acat_p, "acat_Z_abs": round(float(stats.norm.isf(acat_p / 2.0)), 3),
            "top_pip": abf["top_pip"], "cs95_size": abf["cs95_size"],
        })

    gdf = pd.DataFrame(gene_rows)
    if not gdf.empty:
        gdf["FDR_simes"] = gdf.groupby("trait")["simes_p"].transform(lambda s: bh_fdr(s.values))
        gdf["FDR_meff"] = gdf.groupby("trait")["meff_p"].transform(lambda s: bh_fdr(s.values))
        gdf["FDR_acat"] = gdf.groupby("trait")["acat_p"].transform(lambda s: bh_fdr(s.values))

    n_traits_tot = int(gdf["trait"].nunique()) if not gdf.empty else 0
    cov_rows = []
    for g, (ch, _, _, _, _, tier, is_core23) in MACA_TARGET_LOCI.items():
        sub_g = gdf[gdf["gene"] == g] if not gdf.empty else pd.DataFrame()
        n_cov = int(sub_g["trait"].nunique()) if not sub_g.empty else 0
        mean_snps = round(float(sub_g["n_snps"].mean()), 1) if not sub_g.empty else 0.0
        note = "chrX_autosomal_GWAS_absent" if (ch == "X" and n_cov == 0) else ("full_coverage" if n_cov == n_traits_tot else f"partial_{n_cov}of{n_traits_tot}")
        cov_rows.append({
            "gene": g, "chr": ch, "tier": tier, "is_core23": is_core23,
            "n_traits_covered": n_cov, "n_traits_total": n_traits_tot,
            "mean_snps_in_50kb": mean_snps, "coverage_status": note,
        })
    cov_df = pd.DataFrame(cov_rows)
    cs_df = pd.DataFrame(cs_rows).sort_values("meff_p") if cs_rows else pd.DataFrame()
    return gdf, cs_df, cov_df


# ==============================================================================
# 5. DOUBLE-GZIP-SAFE BRYOIS 2022 ALLELES, SIGN-GUARDED SMR/HEIDI/CIS-MR & COLOC
# ==============================================================================
def _download_bryois_snp_pos(dest: Path) -> Optional[Path]:
    if dest.exists() and dest.stat().st_size > 1_000_000:
        return dest
    url = CONFIG["BRYOIS_SNP_POS_ZENODO_URL"]
    print("  [Bryois Alleles] Auto-fetching official Bryois 2022 snp_pos.txt.gz from Zenodo (7276971) ...")
    tmp = dest.with_suffix(".part")
    try:
        with SESSION.get(url, stream=True, timeout=CONFIG["TIMEOUT_SEC"]) as r:
            r.raise_for_status()
            with open(tmp, "wb") as fh:
                shutil.copyfileobj(r.raw, fh, length=1024 * 1024)
        tmp.replace(dest)
        print(f"  [Bryois Alleles] Downloaded {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
        return dest
    except Exception as exc:
        tmp.unlink(missing_ok=True)
        print(f"  [WARN] Could not auto-fetch Bryois snp_pos.txt.gz: {exc}")
        return None


def _parse_bryois_allele_file(cp: Path, needed_rsids: set) -> Dict[str, Tuple[str, str, float]]:
    """
    Fast parser for Bryois 2022 `snp_pos.txt.gz` (plain, 1x gzip, or 2x gzip):
      Header: SNP | SNP_id_hg38 | SNP_id_hg19 | effect_allele | other_allele | MAF
    Returns {rsid: (effect_allele, other_allele, maf)}.
    """
    al_map: Dict[str, Tuple[str, str, float]] = {}
    valid_nt = {"A", "C", "G", "T"}
    with smart_open_text(cp) as fh:
        hdr_line = fh.readline().strip()
        if not hdr_line:
            return al_map
        sep = "\t" if "\t" in hdr_line else None
        hdr = [c.lower().strip() for c in (hdr_line.split("\t") if sep else hdr_line.split())]
        ir = next((i for i, c in enumerate(hdr) if c in ("snp", "rsid", "snp_id", "id", "variant_id")), 0)
        iea = next((i for i, c in enumerate(hdr) if c in ("effect_allele", "tested_allele", "alt", "a1", "ea", "allele2")), -1)
        ioa = next((i for i, c in enumerate(hdr) if c in ("other_allele", "ref", "a2", "oa", "nea", "allele1")), -1)
        imaf = next((i for i, c in enumerate(hdr) if c in ("maf", "af", "eaf", "freq")), -1)
        ivid = next((i for i, c in enumerate(hdr) if "hg38" in c or "hg19" in c or "snp_id" in c), -1)

        n_need = len(needed_rsids)
        for line in fh:
            p = line.rstrip("\r\n").split("\t") if sep else line.split()
            if len(p) <= ir:
                continue
            rs = p[ir]
            if rs not in needed_rsids:
                continue
            maf_v = np.nan
            if imaf >= 0 and len(p) > imaf:
                try:
                    maf_v = float(p[imaf])
                except ValueError:
                    maf_v = np.nan
            if iea >= 0 and len(p) > iea:
                ea = p[iea].upper()
                oa = p[ioa].upper() if (ioa >= 0 and len(p) > ioa) else ""
                if ea in valid_nt:
                    al_map[rs] = (ea, oa, maf_v)
            elif ivid >= 0 and len(p) > ivid:
                toks = re.split(r"[:_]", p[ivid])
                if len(toks) >= 4:
                    ref, alt = toks[-2].upper(), toks[-1].upper()
                    if ref in valid_nt and alt in valid_nt:
                        al_map[rs] = (alt, ref, maf_v)
            if len(al_map) >= n_need:
                break
    return al_map


def _load_bryois_snp_pos_alleles_v7(raw_dir: Path, cache_dir: Path, needed_rsids: set) -> Dict[str, Tuple[str, str, float]]:
    if not needed_rsids:
        return {}
    cands = []
    if raw_dir.exists():
        cands.extend(sorted(list(raw_dir.rglob("*snp_pos*")) + list(raw_dir.rglob("*allele*"))))
    cached_pos = cache_dir / "bryois2022_snp_pos.txt.gz"
    if cached_pos.exists():
        cands.append(cached_pos)
    if not cands:
        dl = _download_bryois_snp_pos(cached_pos)
        if dl is not None:
            cands.append(dl)

    for cp in cands:
        if not cp.is_file():
            continue
        try:
            t_p = time.time()
            al_map = _parse_bryois_allele_file(cp, needed_rsids)
            if al_map:
                print(f"  [Bryois Alleles] Mapped {len(al_map):,}/{len(needed_rsids):,} eQTL SNPs ({100.0*len(al_map)/len(needed_rsids):.1f}%) from {cp.name} in {time.time()-t_p:.1f}s")
                return al_map
        except Exception as exc:
            print(f"  [WARN] Could not parse {cp.name}: {exc}")
    print("  [WARN] Bryois allele map unavailable — sign-safety guardrail will mask directional SMR/HEIDI/IVW!")
    return {}


def extract_bryois_maca_eqtls_v7() -> pd.DataFrame:
    c_v7 = Path(CONFIG["CACHE_DIR"]) / "bryois2022_104A_cis_eqtls_v7_alleles.csv.gz"
    if c_v7.exists():
        df = pd.read_csv(c_v7)
        pct = (df["a1_eqtl"].fillna("") != "").mean() * 100.0 if "a1_eqtl" in df.columns else 0.0
        if pct > 50.0:
            print(f"  [Cache Hit] Bryois 2022 Maca cis-eQTLs (v7): {len(df):,} rows ({df['gene'].nunique()} genes, {pct:.1f}% A1/A2/MAF verified)")
            return df

    c_v4 = Path(CONFIG["CACHE_DIR"]) / "bryois2022_104A_cis_eqtls_v4.csv.gz"
    raw_dir = Path(CONFIG["RAW_BRYOIS_DIR"])
    if c_v4.exists():
        df = pd.read_csv(c_v4)
        print(f"  [Cache Reuse] Loaded v4 Bryois Maca eQTLs: {len(df):,} rows ({df['gene'].nunique()} genes)")
    else:
        if not raw_dir.exists():
            return pd.DataFrame()
        target_set = set(MACA_TARGET_LOCI.keys())
        cell_files = sorted(list(raw_dir.glob("*.gz")) + list(raw_dir.glob("*.txt")) + list(raw_dir.glob("*.tsv")))
        rows = []
        for cf in cell_files:
            cname = cf.name.split(".")[0]
            if any(k in cname.lower() for k in ("readme", "meta", "manifest", "snp_pos")):
                continue
            try:
                with smart_open_text(cf) as fh:
                    cols = [c.lower().strip() for c in fh.readline().strip().split()]
                    ig = next((i for i, c in enumerate(cols) if c in ("gene", "gene_symbol", "gene_id", "hgnc_symbol")), 0)
                    isnp = next((i for i, c in enumerate(cols) if c in ("snp", "rsid", "snp_id", "variant_id")), 1)
                    ip = next((i for i, c in enumerate(cols) if c in ("p", "pval", "p_value", "nominal_pval")), 3)
                    ib = next((i for i, c in enumerate(cols) if c in ("beta", "slope", "effect")), 4)
                    ise = next((i for i, c in enumerate(cols) if c in ("se", "slope_se", "stderr")), -1)
                    for line in fh:
                        p = line.split()
                        if len(p) <= max(ig, isnp, ip, ib):
                            continue
                        g_raw = p[ig].split("_")[0].upper()
                        if g_raw not in target_set:
                            continue
                        try:
                            pv, bv = float(p[ip]), float(p[ib])
                            if pv <= 0 or not math.isfinite(bv):
                                continue
                            sev = float(p[ise]) if (ise >= 0 and len(p) > ise) else abs(bv) / max(1e-6, float(stats.norm.isf(pv / 2.0)))
                            if math.isfinite(sev) and sev > 0:
                                rows.append((cname, g_raw, p[isnp], bv, sev, pv))
                        except ValueError:
                            continue
            except Exception:
                continue
        df = pd.DataFrame(rows, columns=["celltype", "gene", "rsid", "b_eqtl", "se_eqtl", "p_eqtl"])

    if df.empty:
        return df

    al_map = _load_bryois_snp_pos_alleles_v7(raw_dir, Path(CONFIG["CACHE_DIR"]), set(df["rsid"].astype(str).unique()))
    rs_s = df["rsid"].astype(str)
    df["a1_eqtl"] = rs_s.map(lambda r: al_map.get(r, ("", "", np.nan))[0])
    df["a2_eqtl"] = rs_s.map(lambda r: al_map.get(r, ("", "", np.nan))[1])
    df["maf_eqtl"] = rs_s.map(lambda r: al_map.get(r, ("", "", np.nan))[2])
    if (df["a1_eqtl"] != "").any():
        df.to_csv(c_v7, index=False, compression="gzip")
    return df


def satterthwaite_heidi_p(d_vec: np.ndarray, V_mat: np.ndarray) -> float:
    if len(d_vec) < 3 or V_mat.shape[0] != len(d_vec):
        return np.nan
    diag_v = np.diag(V_mat)
    if np.any(diag_v <= 0):
        return np.nan
    T_obs = float(np.sum((d_vec ** 2) / diag_v))
    inv_sd = 1.0 / np.sqrt(diag_v)
    C = np.clip(V_mat * np.outer(inv_sd, inv_sd), -1.0, 1.0)
    tr_C, tr_C2 = float(np.trace(C)), float(np.sum(C * C))
    if tr_C2 <= 0:
        return np.nan
    return float(stats.chi2.sf(T_obs / (tr_C2 / tr_C), df=(tr_C ** 2) / tr_C2))


def wakefield_coloc_full(
    z_gwas: np.ndarray, v_gwas: np.ndarray, z_eqtl: np.ndarray, v_eqtl: np.ndarray,
    p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5,
    W_gwas: float = 0.04, W_eqtl: float = 0.0225,
) -> Dict[str, float]:
    """Full 5-hypothesis Wakefield Coloc (H0..H4) with trait-matched prior variances."""
    nan_res = {"PP_H0": np.nan, "PP_H1": np.nan, "PP_H2": np.nan, "PP_H3": np.nan, "PP_H4": np.nan, "PP_H4_cond": np.nan}
    if len(z_gwas) < 5:
        return nan_res
    r1, r2 = W_gwas / (v_gwas + W_gwas), W_eqtl / (v_eqtl + W_eqtl)
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (z_gwas ** 2))
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (z_eqtl ** 2))
    lsum = l1 + l2

    def _lse(a: np.ndarray) -> float:
        mx = float(np.max(a))
        return mx + math.log(float(np.sum(np.exp(a - mx))))

    l1_s, l2_s, l_d = _lse(l1), _lse(l2), _lse(lsum)
    l_prod = l1_s + l2_s
    diff = max(1e-300, 1.0 - math.exp(min(0.0, l_d - l_prod))) if l_prod >= l_d else 1e-300
    all_h = np.array([
        0.0,
        math.log(p1) + l1_s,
        math.log(p2) + l2_s,
        math.log(p1) + math.log(p2) + l_prod + math.log(diff),
        math.log(p12) + l_d,
    ], dtype=np.float64)
    probs = np.exp(all_h - float(np.max(all_h)))
    probs = probs / float(np.sum(probs))
    h34 = probs[3] + probs[4]
    return {
        "PP_H0": round(float(probs[0]), 4),
        "PP_H1": round(float(probs[1]), 4),
        "PP_H2": round(float(probs[2]), 4),
        "PP_H3": round(float(probs[3]), 4),
        "PP_H4": round(float(probs[4]), 4),
        "PP_H4_cond": round(float(probs[4] / h34), 4) if h34 > 1e-12 else np.nan,
    }


def weighted_median_mr(
    bx: np.ndarray, by: np.ndarray, sy: np.ndarray, rng: np.random.Generator, n_boot: int = 300
) -> Tuple[float, float]:
    """Bowden et al. (2016) Weighted Median MR for >= 3 clumped cis-IVs."""
    if len(bx) < 3:
        return np.nan, np.nan
    ratios = by / bx
    w = (bx ** 2) / np.maximum(sy ** 2, 1e-18)
    w = w / np.sum(w)

    def _wmed(vals: np.ndarray, wts: np.ndarray) -> float:
        order = np.argsort(vals)
        v_s, w_s = vals[order], wts[order]
        cum = np.cumsum(w_s) - 0.5 * w_s
        return float(np.interp(0.5, cum, v_s))

    b_wm = _wmed(ratios, w)
    boot = np.empty(n_boot, dtype=np.float64)
    for bi in range(n_boot):
        by_b = rng.normal(by, sy)
        boot[bi] = _wmed(by_b / bx, w)
    se_wm = max(float(np.std(boot, ddof=1)), 1e-12)
    p_wm = float(2.0 * stats.norm.sf(abs(b_wm / se_wm)))
    return round(b_wm, 4), p_wm


def run_bryois_smr_heidi_cismr_v7(
    cis_df: pd.DataFrame, eqtl_df: pd.DataFrame, ld_panel: PlinkLDPanel
) -> pd.DataFrame:
    """Sign-Guarded Bryois SMR (F>=10 Primary Tier) + HEIDI + Cis-IVW/WM MR + Full Coloc."""
    if cis_df.empty or eqtl_df.empty:
        return pd.DataFrame()
    rng = np.random.default_rng(CONFIG["RNG_SEED"])
    rows = []

    for (celltype, gene), eq in eqtl_df.groupby(["celltype", "gene"]):
        eq_top = eq.sort_values("p_eqtl")
        if float(eq_top["p_eqtl"].iloc[0]) > CONFIG["SMR_EXPLORATORY_P_EQTL"]:
            continue
        g_cis = cis_df[cis_df["gene"] == gene]
        if g_cis.empty:
            continue
        for trait, tr_df in g_cis.groupby("trait"):
            m, hstats = harmonize_gwas_eqtl_pair(tr_df, eq)
            if len(m) < 5:
                continue
            m = m.sort_values("p_eqtl").reset_index(drop=True)
            top = m.iloc[0]
            sign_ok = bool(hstats["sign_verified"])
            z_e = float(top["b_eqtl"] / top["se_eqtl"])
            z_g = float(top["beta"] / top["se"])
            f_stat = float(z_e ** 2)
            p_eq_top = float(top["p_eqtl"])
            iv_tier = (
                "Primary_StrongIV"
                if (f_stat >= CONFIG["SMR_PRIMARY_F_MIN"] and p_eq_top < CONFIG["SMR_PRIMARY_P_EQTL"])
                else "Exploratory_WeakIV"
            )

            t_smr = (z_g ** 2 * z_e ** 2) / max(1e-12, z_g ** 2 + z_e ** 2)
            p_smr = float(stats.chi2.sf(t_smr, df=1))
            b_smr = float(top["beta"] / top["b_eqtl"]) if sign_ok else np.nan
            se_smr = (abs(b_smr) / math.sqrt(max(1e-12, t_smr))) if sign_ok else np.nan

            # Sign-invariant Steiger directionality (Bryois N~196 vs GWAS N_eff)
            r2_e = (z_e ** 2) / (z_e ** 2 + 196.0)
            r2_g = (z_g ** 2) / (z_g ** 2 + float(TRAIT_N_EFF.get(trait, 50_000)))
            steiger_ok = bool(r2_e > r2_g)

            # Sign-invariant full 5-hypothesis Wakefield Coloc
            coloc = wakefield_coloc_full(
                (m["beta"] / m["se"]).values, (m["se"] ** 2).values,
                (m["b_eqtl"] / m["se_eqtl"]).values, (m["se_eqtl"] ** 2).values,
                W_gwas=CONFIG["ABF_PRIOR_W_GWAS"], W_eqtl=CONFIG["ABF_PRIOR_W_EQTL"],
            )

            p_heidi, n_heidi = np.nan, 0
            n_iv, b_ivw, p_ivw = 0, np.nan, np.nan
            b_wm, p_wm, p_q_ivw = np.nan, np.nan, np.nan

            # Strict sign-safety guardrail: only run LD-dependent HEIDI / multi-IV MR if alleles verified
            if sign_ok and (p_smr < 0.05 or (math.isfinite(coloc["PP_H4"]) and coloc["PP_H4"] >= 0.20)) and ld_panel.available:
                R, mdf = ld_panel.compute_ld_matrix(m.head(80), max_snps=80)
                if R.shape[0] >= 4 and str(top["rsid"]) in set(mdf["rsid"]):
                    top_i = int(mdf.index[mdf["rsid"] == str(top["rsid"])][0])
                    r2 = R[top_i] ** 2
                    sel = [i for i in range(len(mdf)) if i != top_i and CONFIG["HEIDI_R2_LO"] <= r2[i] <= CONFIG["HEIDI_R2_HI"]][: CONFIG["HEIDI_MAX_SNPS"]]
                    if len(sel) >= 3:
                        b_xy = mdf["beta"].values / mdf["b_eqtl"].values
                        d_vec = b_xy[sel] - b_xy[top_i]
                        se_g, se_e, be = mdf["se"].values, mdf["se_eqtl"].values, mdf["b_eqtl"].values
                        idx_all = [top_i] + sel
                        R_sub = R[np.ix_(idx_all, idx_all)]
                        k = len(sel)
                        V = np.zeros((k, k), dtype=np.float64)
                        for a in range(k):
                            ia = idx_all[a + 1]
                            for b in range(k):
                                ib = idx_all[b + 1]
                                V[a, b] = (
                                    R_sub[a + 1, b + 1] * (se_g[ia] * se_g[ib] / (be[ia] * be[ib]) + b_xy[ia] * b_xy[ib] * se_e[ia] * se_e[ib] / (be[ia] * be[ib]))
                                    - R_sub[a + 1, 0] * (se_g[ia] * se_g[top_i] / (be[ia] * be[top_i]) + b_xy[ia] * b_xy[top_i] * se_e[ia] * se_e[top_i] / (be[ia] * be[top_i]))
                                    - R_sub[0, b + 1] * (se_g[top_i] * se_g[ib] / (be[top_i] * be[ib]) + b_xy[top_i] * b_xy[ib] * se_e[top_i] * se_e[ib] / (be[top_i] * be[ib]))
                                    + (se_g[top_i] ** 2 + (b_xy[top_i] * se_e[top_i]) ** 2) / (be[top_i] ** 2)
                                )
                        p_heidi, n_heidi = satterthwaite_heidi_p(d_vec, V), len(sel)

                    # LD-Aware Generalized Cis-IVW MR + Cochran's Q + Weighted Median (if >=3 IVs)
                    cands = np.where(mdf["p_eqtl"].values < CONFIG["CIS_MR_P_THRESH"])[0]
                    cands = cands[np.argsort(mdf["p_eqtl"].values[cands])]
                    iv_idx = []
                    for ci in cands:
                        if all((R[ci, j] ** 2) < CONFIG["CIS_MR_R2_CLUMP"] for j in iv_idx):
                            iv_idx.append(int(ci))
                        if len(iv_idx) >= CONFIG["CIS_MR_MAX_IVS"]:
                            break
                    n_iv = len(iv_idx)
                    if n_iv >= 2:
                        bx_i, by_i, sy_i = mdf["b_eqtl"].values[iv_idx], mdf["beta"].values[iv_idx], np.maximum(mdf["se"].values[iv_idx], 1e-18)
                        Omega = np.outer(sy_i, sy_i) * R[np.ix_(iv_idx, iv_idx)] + 1e-12 * np.eye(n_iv)
                        try:
                            Om_inv = np.linalg.inv(Omega)
                            den = max(1e-18, float(bx_i @ Om_inv @ bx_i))
                            b_ivw = float((bx_i @ Om_inv @ by_i) / den)
                            se_ivw = math.sqrt(1.0 / den)
                            p_ivw = float(2.0 * stats.norm.sf(abs(b_ivw / max(se_ivw, 1e-18))))
                            resid_mr = by_i - b_ivw * bx_i
                            q_mr = float(resid_mr @ Om_inv @ resid_mr)
                            p_q_ivw = float(stats.chi2.sf(q_mr, df=n_iv - 1))
                            if n_iv >= 3:
                                b_wm, p_wm = weighted_median_mr(bx_i, by_i, sy_i, rng)
                        except np.linalg.LinAlgError:
                            pass
                    elif n_iv == 1:
                        b_ivw, p_ivw = b_smr, p_smr

            rows.append({
                "trait": trait, "gene": gene, "tier": MACA_TARGET_LOCI[gene][5],
                "celltype": celltype, "top_rsid": str(top["rsid"]),
                "iv_tier": iv_tier, "F_stat": round(f_stat, 2),
                "allele_mode": hstats["allele_mode"], "sign_verified": sign_ok,
                "al_aligned": hstats["aligned"], "al_flipped": hstats["flipped"],
                "p_eqtl": p_eq_top,
                "b_SMR": round(b_smr, 4) if math.isfinite(b_smr) else np.nan,
                "se_SMR": round(se_smr, 4) if math.isfinite(se_smr) else np.nan,
                "p_SMR": p_smr, "p_HEIDI": p_heidi, "n_heidi_snps": n_heidi,
                "n_cis_iv": n_iv,
                "b_cis_IVW": round(b_ivw, 4) if math.isfinite(b_ivw) else np.nan,
                "p_cis_IVW": p_ivw, "p_Q_cis_IVW": p_q_ivw,
                "b_cis_WM": b_wm, "p_cis_WM": p_wm,
                "steiger_ok": steiger_ok, **coloc, "n_overlap_snps": len(m),
            })

    out = pd.DataFrame(rows)
    if not out.empty:
        out["FDR_SMR_all"] = bh_fdr(out["p_SMR"].values)
        out["FDR_SMR_primary"] = np.nan
        pmask = out["iv_tier"] == "Primary_StrongIV"
        if pmask.any():
            out.loc[pmask, "FDR_SMR_primary"] = bh_fdr(out.loc[pmask, "p_SMR"].values)
        out["FDR_SMR"] = out["FDR_SMR_primary"].fillna(out["FDR_SMR_all"])
        out["_ord"] = (out["iv_tier"] != "Primary_StrongIV").astype(int)
        out = out.sort_values(["_ord", "p_SMR"]).drop(columns=["_ord"]).reset_index(drop=True)
    return out


# ==============================================================================
# 6. ACAT-CALIBRATED ADAMS 2024 TWAS & WITHIN-GENE SYMPTOM-POLARITY AUDIT
# ==============================================================================
def scan_local_adams_twas_v7() -> pd.DataFrame:
    twas_root = Path(CONFIG["ADAMS_TWAS_DIR"])
    if not twas_root.exists():
        return pd.DataFrame()
    target_set = set(MACA_TARGET_LOCI.keys())
    subdirs = [p for p in sorted(twas_root.iterdir()) if p.is_dir()]
    buckets = [(d.name, [f for f in d.rglob("*") if f.is_file()]) for d in subdirs] if subdirs else [
        (f.stem, [f]) for f in sorted(twas_root.iterdir()) if f.is_file()
    ]
    rows = []
    for bname, files in buckets:
        tmap: Dict[str, List[Tuple[str, float]]] = {}
        for f in files:
            if f.suffix.lower() not in {".csv", ".tsv", ".txt", ".gz", ".dat", ""}:
                continue
            if any(k in f.name.lower() for k in ("readme", "manifest")):
                continue
            try:
                tdf = pd.read_csv(f, sep=None, engine="python")
            except Exception:
                continue
            cols = {c.lower().strip(): c for c in tdf.columns}
            gc = next((cols[k] for k in ("gene_name", "symbol", "gene", "gene_symbol", "id") if k in cols), None)
            zc = next((cols[k] for k in ("zscore", "z_score", "twas.z", "twas_z", "z") if k in cols), None)
            tc = next((cols[k] for k in ("tissue", "panel", "model", "brain_region") if k in cols), None)
            if not (gc and zc):
                continue
            tdf["_g"] = tdf[gc].astype(str).str.upper().str.strip()
            for _, r in tdf[tdf["_g"].isin(target_set)].iterrows():
                try:
                    zv = float(r[zc])
                    if math.isfinite(zv):
                        t_lbl = str(r[tc]) if tc else f.stem
                        tmap.setdefault(r["_g"], []).append((t_lbl, zv))
                except (ValueError, TypeError):
                    continue

        for g, pairs in tmap.items():
            zs = np.array([z for _, z in pairs], dtype=np.float64)
            ps = 2.0 * stats.norm.sf(np.abs(zs))
            p_acat = cauchy_acat_p(ps)
            med_z = float(np.median(zs))
            mn_z = float(np.mean(zs))
            stouf_z = float(np.sum(zs) / math.sqrt(len(zs)))
            top_idx = int(np.argmax(np.abs(zs)))
            top_t, top_z = pairs[top_idx]
            sgn = 1.0 if (med_z > 0 or (med_z == 0 and top_z >= 0)) else -1.0
            z_acat_signed = sgn * float(stats.norm.isf(np.clip(p_acat / 2.0, 1e-300, 0.5)))
            n_pos = int(np.sum(zs > 0))
            n_neg = int(np.sum(zs < 0))
            conc = f"{n_pos}/{len(zs)} +" if n_pos >= n_neg else f"{n_neg}/{len(zs)} -"

            rows.append({
                "symptom_twas": bname, "gene": g, "tier": MACA_TARGET_LOCI[g][5],
                "n_tissues": len(zs),
                "TWAS_Z": round(z_acat_signed, 3),     # Calibrated signed ACAT-equivalent Z (104AvB-E compatible)
                "TWAS_p": p_acat,                      # Primary ACAT p-value (104AvB-E compatible)
                "median_Z": round(med_z, 3), "mean_Z": round(mn_z, 3),
                "stouffer_Z_legacy": round(stouf_z, 3),
                "top_tissue": top_t[:28], "top_tissue_Z": round(top_z, 3),
                "sign_concordance": conc,
            })

    out = pd.DataFrame(rows)
    if not out.empty:
        out["FDR_TWAS_ACAT"] = bh_fdr(out["TWAS_p"].values)
        out["FDR_TWAS"] = out["FDR_TWAS_ACAT"]
        out = out.sort_values("TWAS_p").reset_index(drop=True)
    return out


def _classify_twas_domain(sym_name: str) -> str:
    s = sym_name.lower()
    for dom, kws in TWAS_DOMAIN_KEYWORDS.items():
        if any(k in s for k in kws):
            return dom
    return "Other"


def run_symptom_polarity_audit(twas_df: pd.DataFrame) -> pd.DataFrame:
    """
    Formal within-gene symptom-polarity & heterogeneity audit across the 12 Adams
    MDD symptoms: computes Cochran's Q, I^2, p_het, and domain polarity contrasts
    (Atypical/Anabolic vs Melancholic/Catabolic vs Cognitive-Affective).
    """
    if twas_df.empty:
        return pd.DataFrame()
    df = twas_df.copy()
    df["domain"] = df["symptom_twas"].map(_classify_twas_domain)
    rows = []

    for g, grp in df.groupby("gene"):
        zs = grp["TWAS_Z"].dropna().values.astype(np.float64)
        k = len(zs)
        if k < 4:
            continue
        mu = float(np.mean(zs))
        q_stat = float(np.sum((zs - mu) ** 2))
        df_q = k - 1
        p_het = float(stats.chi2.sf(q_stat, df=df_q))
        i2 = max(0.0, (q_stat - df_q) / max(q_stat, 1e-12)) * 100.0

        def _dom_stouffer(dname: str) -> float:
            sub = grp[grp["domain"] == dname]["TWAS_Z"].dropna().values
            return float(np.sum(sub) / math.sqrt(len(sub))) if len(sub) > 0 else np.nan

        z_atyp = _dom_stouffer("Atypical_Fatigue_Anabolic")
        z_mel = _dom_stouffer("Melancholic_Catabolic")
        z_cog = _dom_stouffer("Cognitive_Affective")

        z_atyp_vs_mel = (z_atyp - z_mel) / math.sqrt(2.0) if (math.isfinite(z_atyp) and math.isfinite(z_mel)) else np.nan
        p_atyp_vs_mel = float(2.0 * stats.norm.sf(abs(z_atyp_vs_mel))) if math.isfinite(z_atyp_vs_mel) else np.nan
        z_atyp_vs_cog = (z_atyp - z_cog) / math.sqrt(2.0) if (math.isfinite(z_atyp) and math.isfinite(z_cog)) else np.nan
        p_atyp_vs_cog = float(2.0 * stats.norm.sf(abs(z_atyp_vs_cog))) if math.isfinite(z_atyp_vs_cog) else np.nan

        r_pos = grp.loc[grp["TWAS_Z"].idxmax()]
        r_neg = grp.loc[grp["TWAS_Z"].idxmin()]
        rows.append({
            "gene": g, "tier": MACA_TARGET_LOCI[g][5] if g in MACA_TARGET_LOCI else "",
            "k_symptoms": k,
            "Cochran_Q": round(q_stat, 2), "I2_pct": round(i2, 1), "p_het": p_het,
            "Z_Atypical": round(z_atyp, 2) if math.isfinite(z_atyp) else np.nan,
            "Z_Melancholic": round(z_mel, 2) if math.isfinite(z_mel) else np.nan,
            "Z_Cognitive": round(z_cog, 2) if math.isfinite(z_cog) else np.nan,
            "Z_Atyp_minus_Mel": round(z_atyp_vs_mel, 2) if math.isfinite(z_atyp_vs_mel) else np.nan,
            "p_Atyp_vs_Mel": p_atyp_vs_mel,
            "Z_Atyp_minus_Cog": round(z_atyp_vs_cog, 2) if math.isfinite(z_atyp_vs_cog) else np.nan,
            "p_Atyp_vs_Cog": p_atyp_vs_cog,
            "max_pos_symptom": f"{r_pos['symptom_twas']}({r_pos['TWAS_Z']:+.2f})",
            "max_neg_symptom": f"{r_neg['symptom_twas']}({r_neg['TWAS_Z']:+.2f})",
        })

    out = pd.DataFrame(rows)
    if not out.empty:
        out["FDR_het"] = bh_fdr(out["p_het"].values)
        out = out.sort_values("p_het").reset_index(drop=True)
    return out


# ==============================================================================
# 7. FAAH DOMAIN META, 10,000x PERM OLS & SIGNIFICANCE-FILTERED 082A/106A BRIDGE
# ==============================================================================
def faah_domain_meta_and_contrast(faah_df: pd.DataFrame) -> Tuple[pd.DataFrame, Dict[str, object]]:
    if faah_df.empty or "Z_FAAH_LoF" not in faah_df.columns:
        return pd.DataFrame(), {}
    valid = faah_df[(faah_df["found"] == True) & faah_df["Z_FAAH_LoF"].notna()].copy()
    if valid.empty:
        return pd.DataFrame(), {}
    rows, dom_z_map = [], {}
    domains = {**SYMPTOM_DOMAINS, "All_12_MDD_Symptoms": list(ADAMS2024_GWAS_FILES.keys()), "All_17_Traits": ALL_TRAIT_ORDER}
    for dname, tlist in domains.items():
        sub = valid[valid["trait"].isin(tlist)]
        if sub.empty:
            continue
        zs = sub["Z_FAAH_LoF"].values.astype(np.float64)
        k = len(zs)
        z_stouf = float(np.sum(zs) / math.sqrt(k))
        q_stat = float(np.sum((zs - np.mean(zs)) ** 2))
        i2 = max(0.0, (q_stat - max(1, k - 1)) / q_stat * 100.0) if (k > 1 and q_stat > 0) else 0.0
        dom_z_map[dname] = z_stouf
        rows.append({
            "domain": dname, "k_traits": k, "mean_Z_FAAH_LoF": round(float(np.mean(zs)), 3),
            "Stouffer_Z_FAAH_LoF": round(z_stouf, 3), "p_two_sided": float(2.0 * stats.norm.sf(abs(z_stouf))),
            "n_protective_neg": int(np.sum(zs < 0)), "Cochran_Q": round(q_stat, 2), "I2_pct": round(i2, 1),
        })
    out = pd.DataFrame(rows)
    if not out.empty:
        out["FDR_domain"] = bh_fdr(out["p_two_sided"].values)
    contrast = {}
    if "Cognitive_Affective" in dom_z_map and "Atypical_Fatigue_Anabolic" in dom_z_map:
        z_diff = (dom_z_map["Cognitive_Affective"] - dom_z_map["Atypical_Fatigue_Anabolic"]) / math.sqrt(2.0)
        contrast = {
            "contrast": "Cognitive_Affective_minus_Atypical_Fatigue",
            "Z_cog": round(dom_z_map["Cognitive_Affective"], 3),
            "Z_atyp": round(dom_z_map["Atypical_Fatigue_Anabolic"], 3),
            "Z_diff": round(z_diff, 3), "p_diff_two_sided": float(2.0 * stats.norm.sf(abs(z_diff))),
        }
    return out, contrast


def _fit_tier_ols_and_perm(
    y: np.ndarray, ind: np.ndarray, log_n: np.ndarray, n_perm: int, rng: np.random.Generator
) -> Tuple[float, float, float, float, float]:
    X = np.column_stack([np.ones(len(y)), ind, log_n])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    dof = max(1, len(y) - X.shape[1])
    se = math.sqrt(max(1e-12, float((np.sum((y - X @ beta) ** 2) / dof) * np.linalg.pinv(X.T @ X)[1, 1])))
    t_obs = float(beta[1] / se)
    p_ols = float(stats.t.sf(t_obs, df=dof))

    X0 = np.column_stack([np.ones(len(y)), log_n])
    b0, _, _, _ = np.linalg.lstsq(X0, y, rcond=None)
    y_adj = y - X0 @ b0
    n, n1 = len(y_adj), int(ind.sum())
    obs_diff = float(np.mean(y_adj[ind == 1]) - np.mean(y_adj[ind == 0]))
    if n_perm > 0 and 1 <= n1 < n:
        idx_mat = np.argpartition(rng.random((n_perm, n)), n1 - 1, axis=1)
        p_perm = float((1 + np.sum((y_adj[idx_mat[:, :n1]].mean(axis=1) - y_adj[idx_mat[:, n1:]].mean(axis=1)) >= obs_diff)) / (n_perm + 1))
    else:
        p_perm = np.nan
    u_stat, _ = stats.mannwhitneyu(y[ind == 1], y[ind == 0], alternative="greater")
    return float(beta[1]), t_obs, p_ols, p_perm, float(2.0 * u_stat / (n1 * (n - n1)) - 1.0)


def competitive_tier_enrichment_v7(gdf: pd.DataFrame, score_col: str = "meff_Z_abs") -> Tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(CONFIG["RNG_SEED"])
    rows = []
    for panel_name, sub_panel in [("Core23", gdf[gdf["is_core23"] == True]), ("Expanded35", gdf)]:
        for trait, grp in sub_panel.groupby("trait"):
            if len(grp) < 10:
                continue
            y = grp[score_col].values.astype(np.float64)
            c1 = np.log1p(grp["n_snps"].values.astype(np.float64))
            is_bench = grp["tier"].str.startswith("Benchmark_").values
            for tier in MACA_TIERS:
                ind = (grp["tier"].values == tier).astype(np.float64)
                if ind.sum() < 2 or ind.sum() == len(ind):
                    continue
                b, t_v, p_v, p_perm, r_rb = _fit_tier_ols_and_perm(y, ind, c1, CONFIG["N_PERM"], rng)
                rows.append({
                    "panel": panel_name, "contrast_mode": "Tier_vs_Rest", "trait": trait, "tier": tier,
                    "n_tier": int(ind.sum()), "n_ref": int(len(ind) - ind.sum()),
                    "mean_Z_tier": round(float(np.mean(y[ind == 1])), 3), "mean_Z_ref": round(float(np.mean(y[ind == 0])), 3),
                    "beta_cond": round(b, 3), "t_cond": round(t_v, 3), "p_ols": p_v, "p_perm": p_perm, "rank_biserial": round(r_rb, 3),
                })
            if is_bench.sum() >= 2:
                for tier in MACA_TIERS + ["All_Maca_4Tiers"]:
                    is_t = (~is_bench) if tier == "All_Maca_4Tiers" else (grp["tier"].values == tier)
                    mask = is_t | is_bench
                    if is_t.sum() < 2:
                        continue
                    ym, cm, indm = y[mask], c1[mask], is_t[mask].astype(np.float64)
                    b, t_v, p_v, p_perm, r_rb = _fit_tier_ols_and_perm(ym, indm, cm, CONFIG["N_PERM"], rng)
                    rows.append({
                        "panel": panel_name, "contrast_mode": "Tier_vs_Benchmarks", "trait": trait, "tier": tier,
                        "n_tier": int(is_t.sum()), "n_ref": int(is_bench.sum()),
                        "mean_Z_tier": round(float(np.mean(ym[indm == 1])), 3), "mean_Z_ref": round(float(np.mean(ym[indm == 0])), 3),
                        "beta_cond": round(b, 3), "t_cond": round(t_v, 3), "p_ols": p_v, "p_perm": p_perm, "rank_biserial": round(r_rb, 3),
                    })
    out = pd.DataFrame(rows)
    if not out.empty:
        out["FDR_perm"] = out.groupby(["panel", "contrast_mode"])["p_perm"].transform(lambda s: bh_fdr(s.values))

    meta_rows = []
    if not out.empty:
        sub_exp = out[(out["panel"] == "Expanded35") & (out["contrast_mode"] == "Tier_vs_Rest")]
        for dname, tlist in SYMPTOM_DOMAINS.items():
            for tier in MACA_TIERS:
                s = sub_exp[(sub_exp["trait"].isin(tlist)) & (sub_exp["tier"] == tier)]
                if s.empty:
                    continue
                zs = stats.norm.isf(np.clip(s["p_perm"].values, 1e-6, 1.0 - 1e-6))
                z_st = float(np.sum(zs) / math.sqrt(len(zs)))
                meta_rows.append({
                    "domain": dname, "tier": tier, "k_traits": len(zs),
                    "mean_rank_biserial": round(float(s["rank_biserial"].mean()), 3),
                    "Stouffer_Z_perm": round(z_st, 3), "p_one_sided": float(stats.norm.sf(z_st)),
                })
    meta_df = pd.DataFrame(meta_rows)
    if not meta_df.empty:
        meta_df["FDR_meta"] = bh_fdr(meta_df["p_one_sided"].values)
        meta_df = meta_df.sort_values("p_one_sided").reset_index(drop=True)
    return out, meta_df


def build_full_082a_106a_bridge_v7(
    gdf: pd.DataFrame, smr_df: pd.DataFrame, twas_df: pd.DataFrame
) -> pd.DataFrame:
    if gdf.empty:
        return pd.DataFrame()

    def _safe_csv(key: str) -> pd.DataFrame:
        p = Path(CONFIG[key])
        return pd.read_csv(p) if p.exists() else pd.DataFrame()

    avc, avf = _safe_csv("BRIDGE_082AVC"), _safe_csv("BRIDGE_082AVF")
    a106a, a106c = _safe_csv("BRIDGE_106AVA"), _safe_csv("BRIDGE_106AVC")

    rows = []
    for g, (_, _, _, _, _, tier, is_core23) in MACA_TARGET_LOCI.items():
        if tier.startswith("Benchmark_"):
            continue
        sub_g = gdf[gdf["gene"] == g].sort_values("meff_p")
        top_g = f"{sub_g['trait'].iloc[0]} (p={sub_g['meff_p'].iloc[0]:.3g})" if not sub_g.empty else "None"
        n_nom = int((sub_g["meff_p"] < 0.05).sum()) if not sub_g.empty else 0

        smr_s, smr_sign = "—", 0.0
        if not smr_df.empty:
            ss = smr_df[(smr_df["gene"] == g) & (smr_df["p_SMR"] < 0.05)].sort_values("p_SMR")
            if not ss.empty:
                r0 = ss.iloc[0]
                b_txt = f"b={r0['b_SMR']:+.2f}, " if pd.notna(r0["b_SMR"]) else ""
                hd_txt = f", pH={r0['p_HEIDI']:.2f}" if pd.notna(r0["p_HEIDI"]) else ""
                smr_s = f"{r0['celltype']}->{r0['trait']} ({b_txt}p={r0['p_SMR']:.2e}, H4={r0['PP_H4']:.2f}{hd_txt})"
                if pd.notna(r0["b_SMR"]) and r0["b_SMR"] != 0:
                    smr_sign = 1.0 if r0["b_SMR"] > 0 else -1.0

        twas_s, twas_sign = "—", 0.0
        if not twas_df.empty:
            st = twas_df[(twas_df["gene"] == g) & (twas_df["TWAS_p"] < 0.05)].sort_values("TWAS_p")
            if not st.empty:
                r0 = st.iloc[0]
                twas_s = f"{r0['symptom_twas']} (Z={r0['TWAS_Z']:+.2f}, p_ACAT={r0['TWAS_p']:.2e})"
                if pd.notna(r0["TWAS_Z"]) and r0["TWAS_Z"] != 0:
                    twas_sign = 1.0 if r0["TWAS_Z"] > 0 else -1.0

        dir_match = "—"
        if smr_sign != 0 and twas_sign != 0:
            dir_match = "Concordant" if smr_sign == twas_sign else "Opposing"

        c_s = "—"
        if not avc.empty and "gene" in avc.columns:
            sc = avc[(avc["gene"].astype(str).str.upper() == g) & (avc["p_MDD"] < 0.05)].sort_values("p_MDD")
            if not sc.empty:
                r0 = sc.iloc[0]
                c_s = f"{r0['celltype']} (FC={r0['log2FC_MDD']:+.2f}, p={r0['p_MDD']:.2e})"

        f_s = "—"
        if not avf.empty:
            gc_f = next((c for c in ("gene", "Gene", "symbol") if c in avf.columns), None)
            pc_f = next((c for c in ("p_DL", "p_meta", "p_random", "pval") if c in avf.columns), None)
            zc_f = next((c for c in ("Z_DL", "b_DL", "z_meta", "beta_meta") if c in avf.columns), None)
            if gc_f and pc_f:
                sf = avf[(avf[gc_f].astype(str).str.upper() == g) & (pd.to_numeric(avf[pc_f], errors="coerce") < 0.05)].sort_values(pc_f)
                if not sf.empty:
                    r0 = sf.iloc[0]
                    f_s = f"{zc_f}={float(r0[zc_f]):+.2f}, p={float(r0[pc_f]):.2e}" if zc_f else f"p={float(r0[pc_f]):.2e}"

        e_s = "—"
        for df_e, tag in ((a106c, "106AvC"), (a106a, "106AvA")):
            if not df_e.empty:
                gc_e = next((c for c in ("gene", "Gene", "symbol", "gene_symbol") if c in df_e.columns), None)
                pc_e = next((c for c in df_e.columns if any(k in c.lower() for k in ("fdr", "p_val", "pval", "p_meta", "p_traj", "p_dnam")) or c.lower() == "p"), None)
                if gc_e and pc_e:
                    se = df_e[df_e[gc_e].astype(str).str.upper() == g].copy()
                    se["_p"] = pd.to_numeric(se[pc_e], errors="coerce")
                    se = se[se["_p"] < 0.05].sort_values("_p")
                    if not se.empty:
                        e_s = f"{tag} ({pc_e}={se['_p'].iloc[0]:.2e})"
                        break

        n_layers = int(n_nom > 0) + sum(1 for x in (smr_s, twas_s, c_s, f_s, e_s) if x != "—")
        if n_layers > 0:
            rows.append({
                "gene": g, "tier": tier, "core23": is_core23,
                "n_layers_p05": n_layers, "n_traits_p05": n_nom,
                "SMR_vs_TWAS_dir": dir_match,
                "top_104AvA_meff": top_g, "Bryois_SMR_p05": smr_s,
                "Adams_TWAS_ACAT_p05": twas_s, "082AvC_snRNA_p05": c_s,
                "082AvF_Blood_p05": f_s, "106A_DNAm_p05": e_s,
            })
    return pd.DataFrame(rows).sort_values(["n_layers_p05", "n_traits_p05", "tier"], ascending=[False, False, True]) if rows else pd.DataFrame()


# ==============================================================================
# 8. ALL SIX PUBLICATION VECTOR FIGURES (300 DPI PNG + PDF) & JSON EXPORT
# ==============================================================================
def _save_fig(fig: plt.Figure, stem: Path):
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def generate_v7_figures(
    fig_dir: Path, gdf: pd.DataFrame, faah_df: pd.DataFrame,
    tier_meta: pd.DataFrame, cs_df: pd.DataFrame, smr_df: pd.DataFrame,
    twas_df: pd.DataFrame, bridge_df: pd.DataFrame
):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # Fig 1: 35-Gene x 17-Trait M_eff Heatmap
    if not gdf.empty:
        gene_ord = [g for t in TIER_ORDER for g, v in MACA_TARGET_LOCI.items() if v[5] == t and g in set(gdf["gene"])]
        trait_ord = [t for t in ALL_TRAIT_ORDER if t in set(gdf["trait"])]
        piv_z = gdf.pivot_table(index="gene", columns="trait", values="meff_Z_abs").reindex(index=gene_ord, columns=trait_ord).fillna(0.0)
        piv_p = gdf.pivot_table(index="gene", columns="trait", values="meff_p").reindex(index=gene_ord, columns=trait_ord)
        piv_q = gdf.pivot_table(index="gene", columns="trait", values="FDR_meff").reindex(index=gene_ord, columns=trait_ord)
        fig, ax = plt.subplots(figsize=(max(11.5, 0.68 * len(trait_ord)), max(8.2, 0.28 * len(gene_ord))))
        vmax = max(3.5, float(np.nanpercentile(piv_z.values, 98)))
        im = ax.imshow(piv_z.values, cmap="YlOrRd", vmin=0, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(trait_ord)))
        ax.set_xticklabels([t.replace("_", "\n") for t in trait_ord], rotation=35, ha="right", fontsize=7.5)
        ax.set_yticks(range(len(gene_ord)))
        ax.set_yticklabels([f"{g}  [{MACA_TARGET_LOCI[g][5].split('_')[0]}]" for g in gene_ord], fontsize=7.6, fontweight="bold")
        for i in range(len(gene_ord)):
            for j in range(len(trait_ord)):
                pv, qv = piv_p.iloc[i, j], piv_q.iloc[i, j]
                if pd.notna(qv) and qv < 0.10:
                    ax.text(j, i, "**", ha="center", va="center", fontsize=8.5, fontweight="bold", color="white" if piv_z.iloc[i, j] > 0.6 * vmax else "black")
                elif pd.notna(pv) and pv < 0.05:
                    ax.text(j, i, "*", ha="center", va="center", fontsize=8.5, fontweight="bold", color="white" if piv_z.iloc[i, j] > 0.6 * vmax else "black")
        fig.colorbar(im, ax=ax, shrink=0.72, label="Position-Strided M_eff |Z| (* p<0.05, ** FDR<0.10)")
        ax.set_title("Study 104AvA v7.0: Maca 4-Tier Expanded-35 Genetic Target Validation (17 Traits)", fontweight="bold", pad=10)
        _save_fig(fig, fig_dir / "fig1_maca_35gene_17trait_meff_heatmap")

    # Fig 2: FAAH C385A (rs324420) 17-Trait Forest
    if not faah_df.empty and "Z_FAAH_LoF" in faah_df.columns:
        sub = faah_df[faah_df["found"] == True].dropna(subset=["Z_FAAH_LoF"]).sort_values("Z_FAAH_LoF")
        if not sub.empty:
            fig, ax = plt.subplots(figsize=(9.0, max(5.0, 0.32 * len(sub))))
            y = np.arange(len(sub))
            ax.barh(y, sub["Z_FAAH_LoF"], color=["#0f766e" if z < 0 else "#b91c1c" for z in sub["Z_FAAH_LoF"]], alpha=0.88)
            ax.axvline(0, color="black", lw=0.9)
            ax.axvline(-1.96, color="#0f766e", ls=":", lw=1.0)
            ax.axvline(1.96, color="#b91c1c", ls=":", lw=1.0)
            ax.set_yticks(y)
            ax.set_yticklabels([f"{r['trait']} ({r['build']})" for _, r in sub.iterrows()], fontsize=8.0, fontweight="bold")
            ax.set_xlabel("FAAH C385A (rs324420-A LoF -> Higher AEA) Z-score (< 0 = Protective)")
            ax.set_title("Study 104AvA v7.0: 17-Trait Human Genetic Proxy of Macamide FAAH Inhibition", fontweight="bold")
            _save_fig(fig, fig_dir / "fig2_FAAH_rs324420_17trait_forest")

    # Fig 3: Allele-Harmonized Bryois Cell-Type SMR & Full Coloc
    if not smr_df.empty:
        sub_s = smr_df.head(40).copy()
        fig, ax = plt.subplots(figsize=(8.8, 5.2))
        neg_lp = -np.log10(np.clip(sub_s["p_SMR"].values, 1e-30, 1.0))
        x_val = sub_s["b_SMR"].fillna(0.0).values if sub_s["b_SMR"].notna().any() else sub_s["F_stat"].values
        x_lbl = "Allele-Harmonized Bryois Cell-Type SMR Effect (b_SMR)" if sub_s["b_SMR"].notna().any() else "eQTL Instrument Strength (F-statistic; alleles unverified)"
        sz = 35 + 240 * sub_s["PP_H4"].fillna(0.0).values
        sc = ax.scatter(x_val, neg_lp, s=sz, c=sub_s["PP_H4"].fillna(0.0), cmap="plasma", alpha=0.86, edgecolors="k", lw=0.45)
        ax.axhline(-math.log10(0.05), color="grey", ls=":", lw=0.9)
        if sub_s["b_SMR"].notna().any():
            ax.axvline(0, color="black", lw=0.8)
        for i, (_, r) in enumerate(sub_s.head(10).iterrows()):
            ax.annotate(f"{r['gene']}({r['celltype'][:4]})", (x_val[i], neg_lp[i]), fontsize=7.2, xytext=(4, 3), textcoords="offset points")
        fig.colorbar(sc, ax=ax, label="Wakefield Coloc PP.H4 (W_gwas=0.04, W_eqtl=0.0225)")
        ax.set_xlabel(x_lbl)
        ax.set_ylabel("-log10(p_SMR)")
        ax.set_title("Study 104AvA v7.0: Allele-Harmonized Bryois 2022 Cell-Type SMR & Coloc", fontweight="bold")
        _save_fig(fig, fig_dir / "fig3_bryois_maca_smr_coloc_v7")

    # Fig 4: Competitive Tier Meta-Enrichment Across 6 Symptom Domains
    if not tier_meta.empty:
        piv_tm = tier_meta.pivot_table(index="domain", columns="tier", values="Stouffer_Z_perm").reindex(columns=[t for t in MACA_TIERS if t in set(tier_meta["tier"])]).fillna(0.0)
        fig, ax = plt.subplots(figsize=(9.2, 4.8))
        vmax = max(2.5, float(np.nanpercentile(np.abs(piv_tm.values), 98)))
        im = ax.imshow(piv_tm.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(piv_tm.columns)))
        ax.set_xticklabels([c.replace("_", "\n") for c in piv_tm.columns], fontsize=8.0, fontweight="bold")
        ax.set_yticks(range(len(piv_tm.index)))
        ax.set_yticklabels(piv_tm.index, fontsize=8.2, fontweight="bold")
        for i in range(len(piv_tm.index)):
            for j in range(len(piv_tm.columns)):
                v = piv_tm.iloc[i, j]
                ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8.0, color="white" if abs(v) > 0.6 * vmax else "black")
        fig.colorbar(im, ax=ax, shrink=0.78, label="10,000x Perm OLS Domain Stouffer Z (>0 = Enriched)")
        ax.set_title("Study 104AvA v7.0: Competitive 4-Tier Genetic Enrichment by Psychiatric Domain", fontweight="bold")
        _save_fig(fig, fig_dir / "fig4_competitive_tier_enrichment_v7")

    # Fig 5: Signed Adams 2024 Symptom TWAS Polarity Heatmap (ACAT-Calibrated)
    if not twas_df.empty:
        piv_tw = twas_df.pivot_table(index="gene", columns="symptom_twas", values="TWAS_Z")
        piv_tp = twas_df.pivot_table(index="gene", columns="symptom_twas", values="TWAS_p").reindex_like(piv_tw)
        keep_g = [g for g in piv_tw.index if (piv_tp.loc[g] < 0.05).any()]
        if keep_g:
            piv_tw, piv_tp = piv_tw.loc[keep_g].fillna(0.0), piv_tp.loc[keep_g]
            fig, ax = plt.subplots(figsize=(max(10.5, 0.78 * len(piv_tw.columns)), max(6.0, 0.30 * len(piv_tw))))
            vmax = max(3.5, float(np.nanpercentile(np.abs(piv_tw.values), 98)))
            im = ax.imshow(piv_tw.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
            ax.set_xticks(range(len(piv_tw.columns)))
            ax.set_xticklabels([c.replace("twas_", "").replace("_", "\n") for c in piv_tw.columns], rotation=35, ha="right", fontsize=7.5)
            ax.set_yticks(range(len(piv_tw.index)))
            ax.set_yticklabels(piv_tw.index, fontsize=8.0, fontweight="bold")
            for i in range(len(piv_tw.index)):
                for j in range(len(piv_tw.columns)):
                    v, pv = piv_tw.iloc[i, j], piv_tp.iloc[i, j]
                    star = "**" if (pd.notna(pv) and pv < 0.005) else ("*" if (pd.notna(pv) and pv < 0.05) else "")
                    if star:
                        ax.text(j, i, f"{v:+.1f}{star}", ha="center", va="center", fontsize=6.6, color="white" if abs(v) > 0.6 * vmax else "black")
            fig.colorbar(im, ax=ax, shrink=0.75, label="Signed ACAT-Calibrated TWAS Z (* p<0.05, ** p<0.005)")
            ax.set_title("Study 104AvA v7.0: Within-Gene Symptom-Polarity Map (Adams 2024 ACAT-TWAS)", fontweight="bold")
            _save_fig(fig, fig_dir / "fig5_adams_twas_symptom_polarity_v7")

    # Fig 6: Multi-Omic Bridge Layer Count & Top Wakefield ABF PIPs
    if not bridge_df.empty and not cs_df.empty:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2))
        top_b = bridge_df.head(15).iloc[::-1]
        y1 = np.arange(len(top_b))
        ax1.barh(y1, top_b["n_layers_p05"], color="#0f766e", alpha=0.86)
        ax1.set_yticks(y1)
        ax1.set_yticklabels([f"{r['gene']} [{r['tier'].split('_')[0]}]" for _, r in top_b.iterrows()], fontsize=8.0, fontweight="bold")
        ax1.set_xlabel("Significant Multi-Omic Layers (p < 0.05 across M_eff, SMR, TWAS, 082A, 106A)")
        ax1.set_title("A. Top Multi-Omic Convergent Maca Loci", fontweight="bold")

        top_cs = cs_df.dropna(subset=["top_pip"]).sort_values("top_pip", ascending=False).head(15).iloc[::-1]
        y2 = np.arange(len(top_cs))
        ax2.barh(y2, top_cs["top_pip"], color="#1d4ed8", alpha=0.86)
        ax2.set_yticks(y2)
        ax2.set_yticklabels([f"{r['gene']} | {r['trait']} (CS95={int(r['cs95_size'])})" for _, r in top_cs.iterrows()], fontsize=7.6)
        ax2.set_xlabel("Wakefield ABF Lead-Variant PIP")
        ax2.set_title("B. Top Fine-Mapped Credible-Set Lead Variants", fontweight="bold")
        fig.tight_layout()
        _save_fig(fig, fig_dir / "fig6_multiomic_bridge_and_abf_pips_v7")


def export_synapse_ledger_json_v7(
    out_path: Path, elapsed_s: float, gdf: pd.DataFrame, faah_df: pd.DataFrame,
    faah_meta: pd.DataFrame, faah_contrast: Dict, tier_meta: pd.DataFrame,
    cs_df: pd.DataFrame, smr_df: pd.DataFrame, twas_df: pd.DataFrame,
    pol_df: pd.DataFrame, cov_df: pd.DataFrame
):
    payload = {
        "study_id": CONFIG["STUDY_ID"], "version": CONFIG["VERSION"],
        "ledger_schema": "cgr-v2.grok.me/synapse_ledger/v7",
        "elapsed_sec": round(elapsed_s, 1),
        "n_traits": int(gdf["trait"].nunique()) if not gdf.empty else 0,
        "n_genes_scored": int(gdf["gene"].nunique()) if not gdf.empty else 0,
        "faah_c385a_found": int(faah_df["found"].sum()) if not faah_df.empty else 0,
        "faah_domain_contrast": faah_contrast,
        "bryois_pct_sign_verified": round(float(smr_df["sign_verified"].mean() * 100.0), 1) if not smr_df.empty else 0.0,
        "locus_coverage_summary": cov_df[cov_df["coverage_status"] != "full_coverage"].to_dict(orient="records") if not cov_df.empty else [],
        "top_gene_meff_hits": gdf[gdf["meff_p"] < 0.05].sort_values("meff_p").head(25).to_dict(orient="records") if not gdf.empty else [],
        "top_bryois_smr_coloc": smr_df.head(20).to_dict(orient="records") if not smr_df.empty else [],
        "top_adams_twas_acat": twas_df.head(20).to_dict(orient="records") if not twas_df.empty else [],
        "top_symptom_polarity_het": pol_df.head(15).to_dict(orient="records") if not pol_df.empty else [],
        "domain_tier_meta_enrichment": tier_meta.head(20).to_dict(orient="records") if not tier_meta.empty else [],
    }
    out_path.write_text(json.dumps(payload, indent=2, default=str))


# ==============================================================================
# 9. BUILT-IN UNIT TESTS (8 TESTS)
# ==============================================================================
def run_unit_tests():
    # 1) Bryois <-> GWAS allele harmonization (direct, flip, strand complement, palindromic drop)
    gw = pd.DataFrame({
        "rsid": ["rs1", "rs2", "rs3", "rs4"],
        "a1": ["A", "G", "A", "A"], "a2": ["G", "A", "C", "T"],
        "beta": [0.1, 0.2, 0.3, 0.4], "se": [0.05] * 4, "af": [0.2, 0.3, 0.2, 0.50],
    })
    eq = pd.DataFrame({
        "rsid": ["rs1", "rs2", "rs3", "rs4"],
        "a1_eqtl": ["A", "A", "T", "A"], "a2_eqtl": ["G", "G", "G", "T"],
        "maf_eqtl": [0.2, 0.3, 0.2, 0.50],
        "b_eqtl": [0.5, 0.5, 0.5, 0.5], "se_eqtl": [0.1] * 4, "p_eqtl": [1e-6] * 4,
    })
    hm, st = harmonize_gwas_eqtl_pair(gw, eq)
    assert st["allele_mode"] == "snp_pos_harmonized" and st["sign_verified"] is True
    assert st["flipped"] == 1 and st["dropped"] == 1
    assert abs(hm.loc[hm["rsid"] == "rs2", "b_eqtl"].iloc[0] + 0.5) < 1e-9
    assert abs(hm.loc[hm["rsid"] == "rs3", "b_eqtl"].iloc[0] - 0.5) < 1e-9

    # 2) Sign-safety guard: missing eQTL alleles must flag sign_verified = False
    eq_noal = eq.drop(columns=["a1_eqtl", "a2_eqtl"])
    _, st_noal = harmonize_gwas_eqtl_pair(gw, eq_noal)
    assert st_noal["sign_verified"] is False and st_noal["allele_mode"] == "rsid_only_unverified"

    # 3) ACAT Cauchy combination: identical correlated p-values must NOT inflate (p_ACAT == p)
    p_ident = cauchy_acat_p(np.array([0.02, 0.02, 0.02, 0.02, 0.02]))
    assert abs(p_ident - 0.02) < 1e-4
    p_tiny = cauchy_acat_p(np.array([1e-20, 0.5, 0.5]))
    assert 0.0 < p_tiny < 1e-18

    # 4) Full 5-hypothesis Wakefield Coloc probability conservation (sum == 1.0)
    z1 = np.array([6.0, 4.0, 2.0, 1.0, 0.5, 0.2])
    z2 = np.array([5.5, 3.8, 1.9, 0.8, 0.4, 0.1])
    v = np.full(6, 0.01)
    col = wakefield_coloc_full(z1, v, z2, v)
    pp_sum = col["PP_H0"] + col["PP_H1"] + col["PP_H2"] + col["PP_H3"] + col["PP_H4"]
    assert abs(pp_sum - 1.0) < 0.01 and col["PP_H4"] > 0.5

    # 5) Weighted Median MR exactness on 3 consistent IVs
    bx = np.array([0.5, 0.6, 0.4])
    by = 0.25 * bx
    b_wm, p_wm = weighted_median_mr(bx, by, np.array([0.01, 0.01, 0.01]), np.random.default_rng(7), n_boot=100)
    assert abs(b_wm - 0.25) < 0.02 and p_wm < 1e-4

    # 6) Within-gene symptom polarity Cochran Q audit
    tw_sim = pd.DataFrame({
        "gene": ["FAAH"] * 6,
        "symptom_twas": ["twas_MDD6_fatigue", "twas_MDD4b_sleepMore", "twas_MDD3b_weightGain",
                         "twas_MDD3a_weightLoss", "twas_MDD4a_sleepProb", "twas_MDD9_death"],
        "TWAS_Z": [-3.0, -3.5, -2.5, 3.0, 3.2, 2.8],
    })
    pol = run_symptom_polarity_audit(tw_sim)
    assert not pol.empty and pol["p_het"].iloc[0] < 1e-6 and pol["Z_Atyp_minus_Mel"].iloc[0] < -5.0

    # 7) BH-FDR monotonicity
    q = bh_fdr(np.array([0.001, 0.03, 0.40]))
    assert q[0] <= q[1] <= q[2]

    # 8) Double-gzipped Zenodo Bryois `snp_pos.txt.gz` peeling & MAF parsing
    tmp_p = Path(CONFIG["TMP_DIR"]) / "_test_double_gz_snp_pos.txt.gz"
    tmp_p.parent.mkdir(parents=True, exist_ok=True)
    sample = "SNP\tSNP_id_hg38\tSNP_id_hg19\teffect_allele\tother_allele\tMAF\nrs8179466\tchr1:264562\tchr1:234313\tT\tC\t0.09635\n"
    tmp_p.write_bytes(gzip.compress(gzip.compress(sample.encode("utf-8"))))
    try:
        parsed = _parse_bryois_allele_file(tmp_p, {"rs8179466"})
        assert "rs8179466" in parsed and parsed["rs8179466"][:2] == ("T", "C") and abs(parsed["rs8179466"][2] - 0.09635) < 1e-5
    finally:
        tmp_p.unlink(missing_ok=True)

    print("  [Unit Tests] PASS (8/8: Bryois Allele Harm, Sign-Safety Guard, ACAT Calibration, Full Coloc H0-H4, Weighted-Median MR, Polarity Q-Audit, BH-FDR, Double-Gzip Zenodo Parser)")


# ==============================================================================
# 10. MAIN ORCHESTRATION
# ==============================================================================
def run_104AvA_v7():
    t0 = time.time()
    ensure_dirs()
    out_dir, fig_dir = Path(CONFIG["OUT_DIR"]), Path(CONFIG["FIG_DIR"])

    print("=" * 98)
    print("STUDY 104AvA v7.0: Double-Gzip-Safe Bryois SMR (F>=10), ACAT-TWAS, Polarity Audit & 6 Vector Figs")
    print(f"Cache Dir : {CONFIG['CACHE_DIR']} (reusing v4 cis-SNP, FAAH & Zenodo snp_pos caches)")
    print(f"Outputs   : {out_dir}")
    print("=" * 98)
    run_unit_tests()

    # 1) Offline 1000G EUR PLINK LD Panel
    ld_panel = PlinkLDPanel(Path(CONFIG["PLINK_REF_PREFIX"]))
    if ld_panel.available:
        ld_panel.index_target_windows(pad=CONFIG["CIS_CACHE_PAD_BP"])

    # 2) Fast-load all 17 cached traits from cache_v4/
    cis_frames, faah_rows = [], []
    for trait, fname in ADAMS2024_GWAS_FILES.items():
        gp = Path(CONFIG["ADAMS_GWAS_DIR"]) / fname
        if gp.exists():
            df, fh = scan_local_gwas_cached(gp, trait, source_acc="Adams2024_Local", default_build="GRCh37")
            if not df.empty:
                cis_frames.append(df)
            faah_rows.append(fh)
    for trait, (rel_path, bld, _) in LOCAL_EXTRA_GWAS.items():
        gp = Path(CONFIG["Z_GWAS_ROOT"]) / rel_path
        if gp.exists():
            df, fh = scan_local_gwas_cached(gp, trait, source_acc=f"Local_{trait}", default_build=bld)
            if not df.empty:
                cis_frames.append(df)
            faah_rows.append(fh)
    for etrait, gcsts in EBI_EXTRA_GWAS.items():
        df, fh = scan_ebi_gwas_cached(etrait, gcsts)
        if not df.empty:
            cis_frames.append(df)
        faah_rows.append(fh)

    cis_all = pd.concat(cis_frames, ignore_index=True) if cis_frames else pd.DataFrame()
    faah_df = pd.DataFrame(faah_rows)

    # 3) Position-Strided M_eff + ACAT-V + Wakefield ABF + Coverage Audit
    gdf, cs_df, cov_df = score_genes_with_ld_acat_and_abf(cis_all, ld_panel)

    # 4) Double-Gzip-Safe Bryois SMR/HEIDI/Cis-MR/Full-Coloc + ACAT-TWAS + Polarity Audit
    eqtl_df = extract_bryois_maca_eqtls_v7()
    smr_df = run_bryois_smr_heidi_cismr_v7(cis_all, eqtl_df, ld_panel)
    twas_df = scan_local_adams_twas_v7()
    pol_df = run_symptom_polarity_audit(twas_df)

    # 5) FAAH Meta, 10,000x Permutation OLS & Significance-Filtered Bridge
    faah_meta, faah_contrast = faah_domain_meta_and_contrast(faah_df)
    tier_df, tier_meta = competitive_tier_enrichment_v7(gdf, score_col="meff_Z_abs") if not gdf.empty else (pd.DataFrame(), pd.DataFrame())
    bridge_df = build_full_082a_106a_bridge_v7(gdf, smr_df, twas_df)

    # 6) Save All Tables (keeping 104AvB-E backward-compatible schema!)
    for df_obj, fname in [
        (cov_df,    "104AvA_v7_locus_coverage_audit.csv"),
        (gdf,       "104AvA_v7_maca_35gene_17trait_simes_meff.csv"),
        (cs_df,     "104AvA_v7_wakefield_abf_credible_sets.csv"),
        (faah_df,   "104AvA_v7_FAAH_rs324420_C385A_17trait.csv"),
        (faah_meta, "104AvA_v7_FAAH_domain_stouffer_meta.csv"),
        (smr_df,    "104AvA_v7_bryois_harmonized_SMR_HEIDI_CisIVW_coloc.csv"),
        (twas_df,   "104AvA_v7_local_adams_TWAS_maca.csv"),
        (pol_df,    "104AvA_v7_symptom_polarity_heterogeneity.csv"),
        (tier_df,   "104AvA_v7_tier_competitive_OLS_perm10k.csv"),
        (tier_meta, "104AvA_v7_domain_tier_meta_enrichment.csv"),
        (bridge_df, "104AvA_v7_082A_106A_filtered_bridge.csv"),
    ]:
        if not df_obj.empty:
            df_obj.to_csv(out_dir / fname, index=False)

    # 7) Generate All 6 Vector Figures & Synapse Ledger JSON
    generate_v7_figures(fig_dir, gdf, faah_df, tier_meta, cs_df, smr_df, twas_df, bridge_df)
    elapsed = time.time() - t0
    export_synapse_ledger_json_v7(
        out_dir / "104AvA_v7_synapse_ledger_export.json",
        elapsed, gdf, faah_df, faah_meta, faah_contrast, tier_meta,
        cs_df, smr_df, twas_df, pol_df, cov_df,
    )

    # 8) Complete 7-Section Master Summary
    pct_ver = round(float(smr_df["sign_verified"].mean() * 100.0), 1) if not smr_df.empty else 0.0
    n_prim = int((smr_df["iv_tier"] == "Primary_StrongIV").sum()) if not smr_df.empty else 0
    summary_path = out_dir / "104AvA_v7_MASTER_summary.txt"
    with open(summary_path, "w") as f:
        f.write("=" * 98 + "\n")
        f.write(
            f"STUDY 104AvA v7.0 MASTER SUMMARY | Elapsed: {elapsed:.1f}s | Traits: {gdf['trait'].nunique() if not gdf.empty else 0}/17 "
            f"| Bryois Sign-Verified: {pct_ver}% (Primary Strong-IV: {n_prim}) | TWAS: {len(twas_df)}\n"
        )
        f.write("=" * 98 + "\n\n")

        f.write("1. LOCUS COVERAGE & CHRX AUDIT (Non-Full Coverage Loci)\n")
        non_full = cov_df[cov_df["coverage_status"] != "full_coverage"] if not cov_df.empty else pd.DataFrame()
        f.write((non_full.to_string(index=False) if not non_full.empty else "All 35 loci covered across 17/17 traits") + "\n\n")

        f.write("2. TOP 20 GENE-LEVEL M_eff + ACAT-V + WAKEFIELD ABF CREDIBLE SETS\n")
        c_cs = ["trait", "gene", "tier", "n_snps", "M_eff", "lead_rsid", "meff_p", "acat_p", "top_pip", "cs95_size"]
        f.write((cs_df[c_cs].head(20).to_string(index=False) if not cs_df.empty else "None") + "\n\n")

        f.write("3. FAAH C385A (rs324420) DOMAIN META-ANALYSIS & COGNITIVE-vs-ATYPICAL CONTRAST\n")
        f.write((faah_meta.to_string(index=False) if not faah_meta.empty else "None") + "\n")
        if faah_contrast:
            f.write(f"  Domain Contrast: {faah_contrast}\n")
        f.write("\n")

        f.write("4. COMPETITIVE 4-TIER DOMAIN ENRICHMENT (10,000x PERMUTATION OLS, Top 16)\n")
        f.write((tier_meta.head(16).to_string(index=False) if not tier_meta.empty else "None") + "\n\n")

        f.write("5. ALLELE-HARMONIZED BRYOIS 2022 CELL-TYPE SMR (F>=10 PRIMARY FIRST) + HEIDI + CIS-MR + FULL COLOC (Top 25)\n")
        c_smr = ["iv_tier", "trait", "gene", "celltype", "top_rsid", "allele_mode", "al_flipped", "F_stat", "b_SMR", "p_SMR", "FDR_SMR", "p_HEIDI", "n_cis_iv", "b_cis_IVW", "p_cis_IVW", "PP_H3", "PP_H4", "PP_H4_cond", "steiger_ok"]
        f.write((smr_df[c_smr].head(25).to_string(index=False) if not smr_df.empty else "None") + "\n\n")

        f.write("6A. ACAT-CALIBRATED ADAMS 2024 SYMPTOM TWAS (Top 25 by p_ACAT)\n")
        c_tw = ["symptom_twas", "gene", "tier", "n_tissues", "TWAS_Z", "TWAS_p", "FDR_TWAS_ACAT", "median_Z", "top_tissue", "sign_concordance"]
        f.write((twas_df[c_tw].head(25).to_string(index=False) if not twas_df.empty else "None") + "\n\n")

        f.write("6B. WITHIN-GENE 12-SYMPTOM POLARITY & HETEROGENEITY AUDIT (Top 15 by p_het)\n")
        f.write((pol_df.head(15).to_string(index=False) if not pol_df.empty else "None") + "\n\n")

        f.write("7. SIGNIFICANCE-FILTERED MULTI-OMIC BRIDGE (p < 0.05 ACROSS M_eff, SMR, ACAT-TWAS, 082A, 106A)\n")
        f.write((bridge_df.to_string(index=False) if not bridge_df.empty else "None") + "\n")

    shutil.rmtree(CONFIG["TMP_DIR"], ignore_errors=True)
    print(f"\n[DONE] 104AvA v7.0 completed in {elapsed:.1f}s. Summary: {summary_path}\n")
    print(summary_path.read_text())


if __name__ == "__main__":
    run_104AvA_v7()
