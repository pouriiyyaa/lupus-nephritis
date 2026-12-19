#!/usr/bin/env python3
"""
01_qpcr_stats_and_roc.py
========================
Primary qRT-PCR statistical analysis, raw Ct reference/sub-block auditing,
partial Spearman correlation modeling, multivariable logistic regression,
and 1,000-iteration stratified Harrell optimism-corrected bootstrap ROC
validation for the Lupus Nephritis (LN) Wnt/beta-catenin lncRNA study.

Target transcripts:
    - LINC00899 (NR_027036.1)
    - LINC00261 (NR_001558.3)
    - WSPAR / lncTCF7 (NR_131252.1)
    - WNT1 (NM_005430.4)
    - GAPDH (NM_002046.7; endogenous reference)

Reproduces:
    - Main Table 2: Non-parametric differential expression (2^-dCt x 10^3 & Livak 2^-ddCt)
    - Main Table 3: Standalone & multivariable ROC curves, LRT, and Harrell bootstrap
    - Supplementary Table S4: Raw Ct variance/shift audit & run-order sub-block audit
    - Supplementary Table S5: Six-pair Spearman / partial Spearman correlations & WNT1 tail
    - Supplementary Fig. S1: Raw Ct distributions and inter-group shift direction (300 DPI)
    - Supplementary Fig. S2: Complete-case (n=75) and LoD-imputed (n=80) log2 ROC curves

Usage:
    python 01_qpcr_stats_and_roc.py \
        --input data/Supplementary_Table_S6_Complete_80Sample_Dataset_v4.xlsx \
        --outdir results/step01_qpcr \
        --n-boot 1000 \
        --seed 42
"""

from __future__ import annotations

import argparse
import os
import re
import warnings
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, roc_curve
import statsmodels.api as sm

warnings.filterwarnings("ignore")

TARGET_GENES: List[str] = ["LINC00899", "LINC00261", "WSPAR", "WNT1"]
ALL_GENES: List[str] = ["GAPDH"] + TARGET_GENES
EFFICIENCIES: Dict[str, float] = {
    "LINC00899": 1.984,
    "LINC00261": 1.991,
    "WSPAR": 1.978,
    "WNT1": 1.987,
    "GAPDH": 1.995,
}


# ---------------------------------------------------------------------------
# Data Loading & Normalization
# ---------------------------------------------------------------------------
def _find_col(columns: List[str], patterns: List[str]) -> Optional[str]:
    """Match a column name case-insensitively against regex patterns."""
    for pat in patterns:
        for col in columns:
            if re.search(pat, str(col).strip(), flags=re.IGNORECASE):
                return col
    return None


def load_qpcr_dataset(filepath: str, sheet_name: Optional[str] = None) -> pd.DataFrame:
    """
    Load the 80-sample qRT-PCR dataset from either:
      1) Supplementary_Table_S6_Complete_80Sample_Dataset_v4.xlsx
      2) Row Data.xlsx (original lab workbook)
      3) A flat CSV export
    Standardizes columns to: Sample, Group, y, GAPDH, LINC00899, LINC00261, WSPAR, WNT1.
    """
    ext = os.path.splitext(filepath)[1].lower()
    if ext == ".csv":
        raw = pd.read_csv(filepath)
    else:
        xls = pd.ExcelFile(filepath)
        if sheet_name is not None:
            raw = pd.read_excel(filepath, sheet_name=sheet_name)
        elif "Supplementary Table S6" in xls.sheet_names:
            # Handle optional title rows above the header row in Table S6
            preview = pd.read_excel(filepath, sheet_name="Supplementary Table S6", header=None)
            header_row = 0
            for idx, row in preview.iterrows():
                joined = " ".join(str(v) for v in row.values if pd.notna(v))
                if "GAPDH" in joined and ("Sample" in joined or "ID" in joined):
                    header_row = int(idx)
                    break
            raw = pd.read_excel(
                filepath,
                sheet_name="Supplementary Table S6",
                header=header_row,
            )
        else:
            raw = pd.read_excel(filepath, sheet_name=xls.sheet_names[0])

    cols = list(raw.columns)
    sample_col = _find_col(cols, [r"^sample", r"sample\s*id", r"^id$"])
    if sample_col is None:
        raise ValueError(f"Could not locate Sample ID column in {cols}")

    gapdh_col = _find_col(cols, [r"gapdh.*c[tq]", r"^gapdh$"])
    l899_col = _find_col(cols, [r"linc00899.*c[tq]", r"^linc00899$"])
    l261_col = _find_col(cols, [r"linc00261.*c[tq]", r"^linc00261$"])
    wspar_col = _find_col(cols, [r"wspar.*c[tq]", r"^wspar$", r"lnc[-_]?wasp", r"lnctcf7"])
    wnt1_col = _find_col(cols, [r"wnt1.*c[tq]", r"^wnt1$", r"^wnt$"])

    missing = [
        name for name, col in [
            ("GAPDH", gapdh_col),
            ("LINC00899", l899_col),
            ("LINC00261", l261_col),
            ("WSPAR", wspar_col),
            ("WNT1", wnt1_col),
        ]
        if col is None
    ]
    if missing:
        raise ValueError(f"Missing required raw Ct columns for {missing}. Found: {cols}")

    df = pd.DataFrame({
        "Sample": raw[sample_col].astype(str).str.strip(),
        "GAPDH": raw[gapdh_col],
        "LINC00899": raw[l899_col],
        "LINC00261": raw[l261_col],
        "WSPAR": raw[wspar_col],
        "WNT1": raw[wnt1_col],
    })

    # Keep only valid sample rows (Case1..Case40, Ctrl1..Ctrl40) and drop footnote rows
    df = df[df["Sample"].str.match(r"^(Case|Ctrl)\d+$", case=False, na=False)].copy()
    df = df.reset_index(drop=True)

    df["Group"] = np.where(df["Sample"].str.lower().str.startswith("case"), "LN", "HC")
    df["y"] = (df["Group"] == "LN").astype(int)
    df["idx_in_group"] = df["Sample"].str.extract(r"(\d+)").astype(int)

    for g in ALL_GENES:
        df[g] = pd.to_numeric(df[g], errors="coerce")

    return df


def compute_expression_metrics(df: pd.DataFrame) -> pd.DataFrame:
    """Compute dCt, -dCt (log2 scale), 2^-dCt x 10^3, and Livak 2^-ddCt."""
    out = df.copy()
    for g in TARGET_GENES:
        out[f"dCt_{g}"] = out[g] - out["GAPDH"]
        out[f"neg_dCt_{g}"] = -out[f"dCt_{g}"]
        out[f"rel1000_{g}"] = (2.0 ** (-out[f"dCt_{g}"])) * 1000.0
        mean_hc_dct = out.loc[out["Group"] == "HC", f"dCt_{g}"].mean()
        out[f"ddCt_{g}"] = out[f"dCt_{g}"] - mean_hc_dct
        out[f"livak_{g}"] = 2.0 ** (-out[f"ddCt_{g}"])

    # Limit-of-Detection (LoD) sensitivity column: impute undetected LINC00261 as Ct = 40.0
    out["LINC00261_imp40"] = out["LINC00261"].fillna(40.0)
    out["dCt_LINC00261_imp40"] = out["LINC00261_imp40"] - out["GAPDH"]
    out["neg_dCt_LINC00261_imp40"] = -out["dCt_LINC00261_imp40"]
    out["rel1000_LINC00261_imp40"] = (2.0 ** (-out["dCt_LINC00261_imp40"])) * 1000.0
    return out


# ---------------------------------------------------------------------------
# Statistical Helpers
# ---------------------------------------------------------------------------
def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> Tuple[float, float]:
    """Two-sided 95% Wilson score confidence interval for a binomial proportion."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1.0 + (z ** 2) / n
    center = (p + (z ** 2) / (2.0 * n)) / denom
    half = (z * np.sqrt((p * (1.0 - p) + (z ** 2) / (4.0 * n)) / n)) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def compute_table2_diff_expression(df: pd.DataFrame) -> pd.DataFrame:
    """Reproduce Main Table 2 differential expression statistics + LoD sensitivity."""
    rows = []
    specs = [
        ("LINC00899", "rel1000_LINC00899", "livak_LINC00899"),
        ("LINC00261 (complete-case)", "rel1000_LINC00261", "livak_LINC00261"),
        ("LINC00261 (LoD Ct=40 imputed)", "rel1000_LINC00261_imp40", None),
        ("WSPAR", "rel1000_WSPAR", "livak_WSPAR"),
        ("WNT1", "rel1000_WNT1", "livak_WNT1"),
    ]
    for label, rel_col, livak_col in specs:
        sub = df[["Group", rel_col]].dropna()
        hc = sub.loc[sub["Group"] == "HC", rel_col]
        ln = sub.loc[sub["Group"] == "LN", rel_col]
        u_stat, p_mwu = stats.mannwhitneyu(ln, hc, alternative="two-sided")

        rec = {
            "Transcript": label,
            "n_HC": len(hc),
            "n_LN": len(ln),
            "HC_Median_2negdCt_x1e3": hc.median(),
            "HC_Q1_2negdCt_x1e3": hc.quantile(0.25),
            "HC_Q3_2negdCt_x1e3": hc.quantile(0.75),
            "LN_Median_2negdCt_x1e3": ln.median(),
            "LN_Q1_2negdCt_x1e3": ln.quantile(0.25),
            "LN_Q3_2negdCt_x1e3": ln.quantile(0.75),
            "Median_Fold_Ratio_LN_vs_HC": ln.median() / hc.median() if hc.median() > 0 else np.nan,
            "MWU_U": u_stat,
            "MWU_P": p_mwu,
            "Bonferroni_Sig_alpha_0.0125": bool(p_mwu < 0.0125),
        }
        if livak_col is not None:
            sub_l = df[["Group", livak_col]].dropna()
            hc_l = sub_l.loc[sub_l["Group"] == "HC", livak_col]
            ln_l = sub_l.loc[sub_l["Group"] == "LN", livak_col]
            rec["HC_Median_Livak_2negddCt"] = hc_l.median()
            rec["HC_IQR_Livak"] = f"{hc_l.quantile(0.25):.3f}-{hc_l.quantile(0.75):.3f}"
            rec["LN_Median_Livak_2negddCt"] = ln_l.median()
            rec["LN_IQR_Livak"] = f"{ln_l.quantile(0.25):.3f}-{ln_l.quantile(0.75):.3f}"
        rows.append(rec)
    return pd.DataFrame(rows)


def compute_raw_ct_and_subblock_audits(df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Reproduce Supplementary Table S4 raw Ct audit and run-order sub-block checks."""
    raw_rows = []
    for g in ALL_GENES:
        ln = df.loc[df["Group"] == "LN", g].dropna()
        hc = df.loc[df["Group"] == "HC", g].dropna()
        shift = ln.mean() - hc.mean()
        _, p_lev_mean = stats.levene(ln, hc, center="mean")
        _, p_lev_med = stats.levene(ln, hc, center="median")
        _, p_welch = stats.ttest_ind(ln, hc, equal_var=False)
        _, p_mwu = stats.mannwhitneyu(ln, hc, alternative="two-sided")
        raw_rows.append({
            "Transcript": g,
            "n_LN": len(ln),
            "n_HC": len(hc),
            "LN_Mean": ln.mean(),
            "LN_SD": ln.std(ddof=1),
            "LN_Median": ln.median(),
            "LN_Q1": ln.quantile(0.25),
            "LN_Q3": ln.quantile(0.75),
            "HC_Mean": hc.mean(),
            "HC_SD": hc.std(ddof=1),
            "HC_Median": hc.median(),
            "HC_Q1": hc.quantile(0.25),
            "HC_Q3": hc.quantile(0.75),
            "Mean_Shift_LN_minus_HC_cycles": shift,
            "Linear_Equivalent_2pow_abs_shift": 2.0 ** abs(shift),
            "Levene_P_mean_centered": p_lev_mean,
            "Levene_P_median_centered": p_lev_med,
            "Welch_t_P": p_welch,
            "Raw_MWU_P": p_mwu,
        })

    # Run-order sub-block audit
    c1_20 = df[(df["Group"] == "HC") & (df["idx_in_group"] <= 20)]
    c21_40 = df[(df["Group"] == "HC") & (df["idx_in_group"] >= 21)]
    ln_all = df[df["Group"] == "LN"]
    hc_all = df[df["Group"] == "HC"]
    case1_20 = df[(df["Group"] == "LN") & (df["idx_in_group"] <= 20)]
    case21_40 = df[(df["Group"] == "LN") & (df["idx_in_group"] >= 21)]
    case1_29 = df[(df["Group"] == "LN") & (df["idx_in_group"] <= 29)]
    case30_40 = df[(df["Group"] == "LN") & (df["idx_in_group"] >= 30)]

    subblock_comparisons = [
        ("LINC00899 (Raw Ct)", "Ctrl1-20 vs Ctrl21-40", c1_20["LINC00899"], c21_40["LINC00899"]),
        ("LINC00899 (Raw Ct)", "LN(all) vs Ctrl1-20", ln_all["LINC00899"], c1_20["LINC00899"]),
        ("LINC00899 (Raw Ct)", "LN(all) vs Ctrl21-40", ln_all["LINC00899"], c21_40["LINC00899"]),
        ("LINC00899 (dCt)", "LN(all) vs Ctrl1-20", ln_all["dCt_LINC00899"], c1_20["dCt_LINC00899"]),
        ("LINC00899 (Raw Ct)", "Case1-20 vs Case21-40", case1_20["LINC00899"], case21_40["LINC00899"]),
        ("GAPDH (Raw Ct)", "Ctrl1-20 vs Ctrl21-40", c1_20["GAPDH"], c21_40["GAPDH"]),
        ("GAPDH (Raw Ct)", "Case1-20 vs Case21-40", case1_20["GAPDH"], case21_40["GAPDH"]),
        ("GAPDH (Raw Ct)", "Case1-29 vs Case30-40", case1_29["GAPDH"], case30_40["GAPDH"]),
        ("LINC00261 (Raw Ct)", "LN(all) vs Ctrl21-35", ln_all["LINC00261"], c21_40["LINC00261"]),
        ("LINC00261 (Raw Ct)", "Case30-40 vs HC(all 35)", case30_40["LINC00261"], hc_all["LINC00261"]),
    ]

    sb_rows = []
    for metric, comp, s1, s2 in subblock_comparisons:
        v1, v2 = s1.dropna(), s2.dropna()
        _, p_mwu = stats.mannwhitneyu(v1, v2, alternative="two-sided")
        _, p_welch = stats.ttest_ind(v1, v2, equal_var=False)
        sb_rows.append({
            "Metric": metric,
            "Comparison": comp,
            "n_Group1": len(v1),
            "Mean_Group1": v1.mean(),
            "n_Group2": len(v2),
            "Mean_Group2": v2.mean(),
            "Mean_Diff_G1_minus_G2": v1.mean() - v2.mean(),
            "MWU_P": p_mwu,
            "Welch_t_P": p_welch,
        })

    return pd.DataFrame(raw_rows), pd.DataFrame(sb_rows)


def compute_correlations_and_wnt1_tail(df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Reproduce Supplementary Table S5 correlations (df = n - 3 = 37) and WNT1 tail audit."""
    ln = df[df["Group"] == "LN"].copy()
    hc = df[df["Group"] == "HC"].copy()
    n_ln = len(ln)
    df_partial = n_ln - 3  # exact partial df = 40 - 3 = 37

    pairs = [
        ("LINC00261", "LINC00899"),
        ("LINC00261", "WSPAR"),
        ("LINC00899", "WSPAR"),
        ("WNT1", "LINC00261"),
        ("WNT1", "LINC00899"),
        ("WNT1", "WSPAR"),
    ]
    rkg = stats.rankdata(ln["GAPDH"].values)
    corr_rows = []
    for g1, g2 in pairs:
        rho_dct, p_dct = stats.spearmanr(ln[f"neg_dCt_{g1}"], ln[f"neg_dCt_{g2}"])
        rho_raw, p_raw = stats.spearmanr(-ln[g1], -ln[g2])

        rk1 = stats.rankdata(ln[f"neg_dCt_{g1}"].values)
        rk2 = stats.rankdata(ln[f"neg_dCt_{g2}"].values)
        res1 = rk1 - np.polyval(np.polyfit(rkg, rk1, 1), rkg)
        res2 = rk2 - np.polyval(np.polyfit(rkg, rk2, 1), rkg)
        r_part, _ = stats.pearsonr(res1, res2)
        t_part = r_part * np.sqrt(df_partial / max(1e-12, 1.0 - r_part ** 2))
        p_part = float(2.0 * stats.t.sf(abs(t_part), df=df_partial))

        corr_rows.append({
            "Pair": f"{g1} vs. {g2}",
            "Normalized_neg_dCt_Spearman_rho": rho_dct,
            "Normalized_neg_dCt_P": p_dct,
            "Normalized_Bonf_Sig_0.00833": bool(p_dct < 0.05 / 6.0),
            "Raw_Ct_Spearman_rho": rho_raw,
            "Raw_Ct_P": p_raw,
            "GAPDH_Controlled_Partial_rho": r_part,
            "Partial_df": df_partial,
            "GAPDH_Controlled_Partial_P": p_part,
            "Partial_Bonf_Sig_0.00833": bool(p_part < 0.05 / 6.0),
        })

    # WNT1 95th percentile upper-tail audit
    hc_p95_norm = hc["rel1000_WNT1"].quantile(0.95)
    hc_p05_raw_ct = hc["WNT1"].quantile(0.05)  # lower Ct = higher raw expression
    norm_tail = ln[ln["rel1000_WNT1"] > hc_p95_norm]
    raw_tail = ln[ln["WNT1"] < hc_p05_raw_ct]

    tail_rows = [
        {
            "Audit_Scale": "Normalized WNT1 (2^-dCt x 10^3) > HC 95th percentile",
            "HC_Threshold": hc_p95_norm,
            "n_LN_Exceeding": len(norm_tail),
            "Pct_LN_Exceeding": 100.0 * len(norm_tail) / n_ln,
            "Sample_IDs": ", ".join(norm_tail["Sample"].tolist()) or "None",
            "Raw_GAPDH_Ct_Values": ", ".join(f"{v:.2f}" for v in norm_tail["GAPDH"].tolist()) or "NA",
        },
        {
            "Audit_Scale": "Raw WNT1 Ct < HC 5th percentile (higher raw expression)",
            "HC_Threshold": hc_p05_raw_ct,
            "n_LN_Exceeding": len(raw_tail),
            "Pct_LN_Exceeding": 100.0 * len(raw_tail) / n_ln,
            "Sample_IDs": ", ".join(raw_tail["Sample"].tolist()) or "None",
            "Raw_GAPDH_Ct_Values": ", ".join(f"{v:.2f}" for v in raw_tail["GAPDH"].tolist()) or "NA",
        },
    ]
    return pd.DataFrame(corr_rows), pd.DataFrame(tail_rows)


def harrell_bootstrap_roc(
    data_df: pd.DataFrame,
    feature_cols: List[str],
    cutoff_scale_col: Optional[str] = None,
    n_boot: int = 1000,
    seed: int = 42,
) -> Dict[str, object]:
    """
    Fit binary logistic regression on `feature_cols`, compute apparent AUC,
    Youden-optimal sensitivity/specificity with Wilson 95% CIs, OR (if 1 feature),
    and 1,000-iteration stratified Harrell optimism-corrected bootstrap AUC & 95% CI.
    """
    sub = data_df.dropna(subset=feature_cols).copy().reset_index(drop=True)
    X_full = sm.add_constant(sub[feature_cols])
    y_full = sub["y"].values
    model = sm.Logit(y_full, X_full).fit(disp=False, maxiter=200)
    pred_full = model.predict(X_full).values
    auc_app = float(roc_auc_score(y_full, pred_full))

    # Youden optimal operating point
    if cutoff_scale_col is not None and len(feature_cols) == 1:
        scores = sub[cutoff_scale_col].values
        fpr, tpr, thresholds = roc_curve(y_full, scores)
    else:
        scores = pred_full
        fpr, tpr, thresholds = roc_curve(y_full, scores)

    youden = tpr - fpr
    max_j = float(np.max(youden))
    tie_count = int(np.sum(np.isclose(youden, max_j, atol=1e-12)))
    best_idx = int(np.argmax(youden))
    best_thr = float(thresholds[best_idx])
    sens = float(tpr[best_idx])
    spec = float(1.0 - fpr[best_idx])
    n_pos = int(np.sum(y_full == 1))
    n_neg = int(np.sum(y_full == 0))
    sens_ci = wilson_ci(int(round(sens * n_pos)), n_pos)
    spec_ci = wilson_ci(int(round(spec * n_neg)), n_neg)

    # Stratified Harrell optimism-corrected bootstrap
    rng = np.random.default_rng(seed)
    idx_pos = np.where(y_full == 1)[0]
    idx_neg = np.where(y_full == 0)[0]
    boot_app, optimisms = [], []

    for _ in range(n_boot):
        b_idx = np.concatenate([
            rng.choice(idx_pos, size=len(idx_pos), replace=True),
            rng.choice(idx_neg, size=len(idx_neg), replace=True),
        ])
        Xb = X_full.iloc[b_idx]
        yb = y_full[b_idx]
        try:
            mb = sm.Logit(yb, Xb).fit(disp=False, maxiter=200)
            auc_b_train = roc_auc_score(yb, mb.predict(Xb))
            auc_b_orig = roc_auc_score(y_full, mb.predict(X_full))
            optimisms.append(auc_b_train - auc_b_orig)
            boot_app.append(roc_auc_score(yb, pred_full[b_idx]))
        except Exception:
            continue

    mean_opt = float(np.mean(optimisms))
    auc_opt_corr = auc_app - mean_opt
    ci_app = np.percentile(boot_app, [2.5, 97.5])
    ci_corr = [max(0.0, float(ci_app[0]) - mean_opt), min(1.0, float(ci_app[1]) - mean_opt)]

    out = {
        "n_total": len(sub),
        "n_LN": n_pos,
        "n_HC": n_neg,
        "Apparent_AUC": auc_app,
        "Apparent_CI_Low": float(ci_app[0]),
        "Apparent_CI_High": float(ci_app[1]),
        "Mean_Optimism": mean_opt,
        "Opt_Corr_AUC": auc_opt_corr,
        "Opt_Corr_CI_Low": ci_corr[0],
        "Opt_Corr_CI_High": ci_corr[1],
        "Youden_J": max_j,
        "Youden_Tie_Count": tie_count,
        "Optimal_Cutoff": best_thr,
        "Sensitivity_pct": 100.0 * sens,
        "Sens_Wilson_95CI": f"{100.0 * sens_ci[0]:.1f}-{100.0 * sens_ci[1]:.1f}",
        "Specificity_pct": 100.0 * spec,
        "Spec_Wilson_95CI": f"{100.0 * spec_ci[0]:.1f}-{100.0 * spec_ci[1]:.1f}",
        "LogLik": float(model.llf),
    }

    if len(feature_cols) == 1:
        f = feature_cols[0]
        coef = float(model.params[f])
        ci_b = model.conf_int().loc[f]
        out["OR_per_1unit"] = float(np.exp(coef))
        out["OR_95CI_Low"] = float(np.exp(ci_b[0]))
        out["OR_95CI_High"] = float(np.exp(ci_b[1]))
        out["Wald_P"] = float(model.pvalues[f])
    else:
        out["OR_per_1unit"] = np.nan
        out["OR_95CI_Low"] = np.nan
        out["OR_95CI_High"] = np.nan
        out["Wald_P"] = np.nan

    return out


def compute_table3_roc_models(df: pd.DataFrame, n_boot: int, seed: int) -> pd.DataFrame:
    """Reproduce Main Table 3 standalone, combined log2, LoD-imputed, and raw models."""
    df75 = df.dropna(subset=["LINC00261"]).copy()
    df75["neg_raw_LINC00261"] = -df75["LINC00261"]
    df75["neg_raw_LINC00899"] = -df75["LINC00899"]

    df_raw80 = df.copy()
    df_raw80["neg_raw_LINC00261_imp40"] = -df_raw80["LINC00261_imp40"]
    df_raw80["neg_raw_LINC00899"] = -df_raw80["LINC00899"]

    model_specs = [
        ("LINC00261 standalone (n=75)", df75, ["neg_dCt_LINC00261"], "rel1000_LINC00261"),
        ("LINC00899 standalone (n=80)", df, ["neg_dCt_LINC00899"], "rel1000_LINC00899"),
        ("LINC00899 standalone (n=75)", df75, ["neg_dCt_LINC00899"], "rel1000_LINC00899"),
        ("WSPAR standalone (n=80)", df, ["neg_dCt_WSPAR"], "rel1000_WSPAR"),
        ("WNT1 standalone (n=80)", df, ["neg_dCt_WNT1"], "rel1000_WNT1"),
        ("Combined Log2 (LINC00261 + LINC00899, n=75)", df75, ["neg_dCt_LINC00261", "neg_dCt_LINC00899"], None),
        ("LoD-Imputed LINC00261 (Ct=40, n=80)", df, ["neg_dCt_LINC00261_imp40"], "rel1000_LINC00261_imp40"),
        ("LoD-Imputed Combined Log2 (Ct=40, n=80)", df, ["neg_dCt_LINC00261_imp40", "neg_dCt_LINC00899"], None),
        ("Unnormalized Raw Dual-Classifier (n=75)", df75, ["neg_raw_LINC00261", "neg_raw_LINC00899"], None),
        ("Unnormalized Raw Dual-Classifier LoD (n=80)", df_raw80, ["neg_raw_LINC00261_imp40", "neg_raw_LINC00899"], None),
    ]

    results = []
    llf_lookup: Dict[str, float] = {}
    for name, dsub, feats, c_col in model_specs:
        res = harrell_bootstrap_roc(dsub, feats, cutoff_scale_col=c_col, n_boot=n_boot, seed=seed)
        res["Model"] = name
        llf_lookup[name] = float(res["LogLik"])
        results.append(res)

    out_df = pd.DataFrame(results)
    # Add nested LRT comparing Combined Log2 vs LINC00261 standalone (n=75 and n=80)
    out_df["LRT_chi2_vs_LINC00261"] = np.nan
    out_df["LRT_P_vs_LINC00261"] = np.nan

    for comb_name, red_name in [
        ("Combined Log2 (LINC00261 + LINC00899, n=75)", "LINC00261 standalone (n=75)"),
        ("LoD-Imputed Combined Log2 (Ct=40, n=80)", "LoD-Imputed LINC00261 (Ct=40, n=80)"),
    ]:
        chi2 = 2.0 * (llf_lookup[comb_name] - llf_lookup[red_name])
        p_lrt = float(stats.chi2.sf(chi2, df=1))
        mask = out_df["Model"] == comb_name
        out_df.loc[mask, "LRT_chi2_vs_LINC00261"] = chi2
        out_df.loc[mask, "LRT_P_vs_LINC00261"] = p_lrt

    # Reorder columns cleanly
    col_order = [
        "Model", "n_total", "n_LN", "n_HC",
        "Apparent_AUC", "Opt_Corr_AUC", "Opt_Corr_CI_Low", "Opt_Corr_CI_High",
        "Optimal_Cutoff", "Youden_J", "Youden_Tie_Count",
        "Sensitivity_pct", "Sens_Wilson_95CI", "Specificity_pct", "Spec_Wilson_95CI",
        "OR_per_1unit", "OR_95CI_Low", "OR_95CI_High", "Wald_P",
        "LRT_chi2_vs_LINC00261", "LRT_P_vs_LINC00261",
    ]
    return out_df[col_order]


# ---------------------------------------------------------------------------
# Publication Figures (300 DPI)
# ---------------------------------------------------------------------------
def generate_figures(df: pd.DataFrame, roc_df: pd.DataFrame, outdir: str) -> None:
    """Generate Supplementary Fig. S1 (Raw Ct audit) and Supplementary Fig. S2 (Log2 ROC)."""
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.edgecolor"] = "#1A1A1A"
    plt.rcParams["axes.linewidth"] = 0.9

    navy, teal, coral, slate = "#0F243E", "#1B6B7B", "#C0392B", "#5D6D7E"

    # --- Supplementary Fig. S1: Raw Ct Distributions & Shift Direction ---
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(10.5, 4.3), dpi=300, gridspec_kw={"width_ratios": [1.32, 1.05]}
    )
    fig.patch.set_facecolor("white")
    rng = np.random.default_rng(42)
    plot_genes = ["GAPDH", "LINC00261", "LINC00899", "WSPAR", "WNT1"]
    x_base = np.arange(len(plot_genes))
    offset = 0.18

    for i, g in enumerate(plot_genes):
        hc_vals = df.loc[df["Group"] == "HC", g].dropna().values
        ln_vals = df.loc[df["Group"] == "LN", g].dropna().values
        for vals, pos, fc, sc in [
            (hc_vals, i - offset, slate, "#1A1A1A"),
            (ln_vals, i + offset, coral, "#7B241C"),
        ]:
            ax1.boxplot(
                [vals], positions=[pos], widths=0.26, patch_artist=True,
                showfliers=False, medianprops=dict(color="white", linewidth=1.4),
                boxprops=dict(facecolor=fc, edgecolor="#1A1A1A", linewidth=0.7, alpha=0.85),
                whiskerprops=dict(color="#1A1A1A", linewidth=0.7),
                capprops=dict(color="#1A1A1A", linewidth=0.7),
            )
            ax1.scatter(
                np.full_like(vals, pos) + rng.uniform(-0.07, 0.07, len(vals)),
                vals, s=9, color=sc, alpha=0.45, zorder=3,
            )

    ax1.scatter([], [], color=slate, marker="s", s=45, label="Healthy Controls (HC)")
    ax1.scatter([], [], color=coral, marker="s", s=45, label="Active LN (LN)")
    ax1.set_xticks(x_base)
    ax1.set_xticklabels(plot_genes, fontsize=8.2, fontweight="bold")
    ax1.set_ylabel(r"Raw Threshold Cycle ($C_t$)", fontsize=8.5, fontweight="bold")
    ax1.set_title(
        r"a   Raw $C_t$ Distributions (Lower $C_t$ = Higher Expression)",
        loc="left", fontsize=9.1, fontweight="bold", color=navy, pad=8,
    )
    ax1.set_ylim(12, 42)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", linestyle=":", alpha=0.45, color="#94A3B8")
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True)

    shifts, ci_errs, bar_cols = [], [], []
    for g in plot_genes:
        ln_v = df.loc[df["Group"] == "LN", g].dropna()
        hc_v = df.loc[df["Group"] == "HC", g].dropna()
        diff = ln_v.mean() - hc_v.mean()
        se = np.sqrt(ln_v.var(ddof=1) / len(ln_v) + hc_v.var(ddof=1) / len(hc_v))
        shifts.append(diff)
        ci_errs.append(1.96 * se)
        bar_cols.append(coral if diff < -1.0 else (slate if g == "GAPDH" else teal))

    y_pos = np.arange(len(plot_genes))
    ax2.barh(
        y_pos, shifts, xerr=ci_errs, height=0.52, color=bar_cols,
        edgecolor="#1A1A1A", linewidth=0.7, capsize=3, zorder=2,
    )
    ax2.axvline(0, color="#1A1A1A", linewidth=1.0)
    ax2.axvline(shifts[0], color=slate, linestyle="--", linewidth=0.9)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(plot_genes, fontsize=8.2, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(-8.4, 4.8)
    ax2.set_xlabel(r"Mean Raw $C_t$ Difference (LN $-$ HC, cycles)", fontsize=8.2, fontweight="bold")
    ax2.set_title(
        r"b   Direction of Raw $C_t$ Shift ($\pm$95% CI)",
        loc="left", fontsize=9.1, fontweight="bold", color=navy, pad=8,
    )
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", linestyle=":", alpha=0.45, color="#94A3B8")

    for yi, val, err in zip(y_pos, shifts, ci_errs):
        x_txt = val - err - 0.18 if val < 0 else val + err + 0.18
        ha = "right" if val < 0 else "left"
        ax2.text(x_txt, yi, f"{val:+.2f}", va="center", ha=ha, fontsize=7.6, fontweight="bold")

    plt.tight_layout(pad=1.3)
    plt.savefig(os.path.join(outdir, "fig_supp_s1_raw_ct_audit.png"), dpi=300)
    plt.close()

    # --- Supplementary Fig. S2: Complete-Case (n=75) & LoD-Imputed (n=80) ROC ---
    def _lookup_auc(model_name: str) -> Tuple[float, float]:
        row = roc_df[roc_df["Model"] == model_name].iloc[0]
        return float(row["Apparent_AUC"]), float(row["Opt_Corr_AUC"])

    df75 = df.dropna(subset=["LINC00261"]).copy()
    p75_comb = sm.Logit(
        df75["y"], sm.add_constant(df75[["neg_dCt_LINC00261", "neg_dCt_LINC00899"]])
    ).fit(disp=False).predict(sm.add_constant(df75[["neg_dCt_LINC00261", "neg_dCt_LINC00899"]]))

    p80_comb = sm.Logit(
        df["y"], sm.add_constant(df[["neg_dCt_LINC00261_imp40", "neg_dCt_LINC00899"]])
    ).fit(disp=False).predict(sm.add_constant(df[["neg_dCt_LINC00261_imp40", "neg_dCt_LINC00899"]]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.4), dpi=300)
    fig.patch.set_facecolor("white")

    a_c75, oc_c75 = _lookup_auc("Combined Log2 (LINC00261 + LINC00899, n=75)")
    a_261, oc_261 = _lookup_auc("LINC00261 standalone (n=75)")
    a_899, oc_899 = _lookup_auc("LINC00899 standalone (n=75)")

    for score, lbl, col, ls in [
        (p75_comb, f"Combined Log2 (App={a_c75:.4f}; Opt-Corr={oc_c75:.4f})", navy, "-"),
        (df75["neg_dCt_LINC00261"], f"LINC00261 (App={a_261:.4f}; Opt-Corr={oc_261:.4f})", teal, "--"),
        (df75["neg_dCt_LINC00899"], f"LINC00899 (App={a_899:.4f}; Opt-Corr={oc_899:.4f})", coral, "-."),
    ]:
        fpr, tpr, _ = roc_curve(df75["y"], score)
        ax1.plot(fpr, tpr, label=lbl, color=col, linestyle=ls, linewidth=1.8)

    ax1.plot([0, 1], [0, 1], color="#94A3B8", linestyle=":", linewidth=1.0)
    ax1.set_xlabel("1 - Specificity (False Positive Rate)", fontsize=8.4, fontweight="bold")
    ax1.set_ylabel("Sensitivity (True Positive Rate)", fontsize=8.4, fontweight="bold")
    ax1.set_title(r"a   Complete-Case $\log_2$ ($-\Delta C_t$) ROC Curves (n = 75)", loc="left", fontsize=9.1, fontweight="bold", color=navy, pad=8)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(linestyle=":", alpha=0.4, color="#94A3B8")
    ax1.legend(loc="lower right", fontsize=6.7, frameon=True)

    a_c80, oc_c80 = _lookup_auc("LoD-Imputed Combined Log2 (Ct=40, n=80)")
    a_261_80, oc_261_80 = _lookup_auc("LoD-Imputed LINC00261 (Ct=40, n=80)")
    a_899_80, oc_899_80 = _lookup_auc("LINC00899 standalone (n=80)")

    for score, lbl, col, ls in [
        (p80_comb, f"Combined Log2 LoD (App={a_c80:.4f}; Opt-Corr={oc_c80:.4f})", navy, "-"),
        (df["neg_dCt_LINC00261_imp40"], f"LINC00261 LoD (App={a_261_80:.4f}; Opt-Corr={oc_261_80:.4f})", teal, "--"),
        (df["neg_dCt_LINC00899"], f"LINC00899 (App={a_899_80:.4f}; Opt-Corr={oc_899_80:.4f})", coral, "-."),
    ]:
        fpr, tpr, _ = roc_curve(df["y"], score)
        ax2.plot(fpr, tpr, label=lbl, color=col, linestyle=ls, linewidth=1.8)

    ax2.plot([0, 1], [0, 1], color="#94A3B8", linestyle=":", linewidth=1.0)
    ax2.set_xlabel("1 - Specificity (False Positive Rate)", fontsize=8.4, fontweight="bold")
    ax2.set_ylabel("Sensitivity (True Positive Rate)", fontsize=8.4, fontweight="bold")
    ax2.set_title(r"b   Full-Cohort LoD-Imputed ($C_t$ = 40) Sensitivity ROC (n = 80)", loc="left", fontsize=9.1, fontweight="bold", color=navy, pad=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(linestyle=":", alpha=0.4, color="#94A3B8")
    ax2.legend(loc="lower right", fontsize=6.7, frameon=True)

    plt.tight_layout(pad=1.3)
    plt.savefig(os.path.join(outdir, "fig_supp_s2_log2_roc.png"), dpi=300)
    plt.close()


# ---------------------------------------------------------------------------
# Main CLI Entry Point
# ---------------------------------------------------------------------------
def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run qRT-PCR statistical analyses, audits, and Harrell bootstrap ROC models."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Path to Supplementary_Table_S6_Complete_80Sample_Dataset_v4.xlsx or Row Data.xlsx",
    )
    parser.add_argument(
        "--sheet",
        default=None,
        help="Optional worksheet name (auto-detected if omitted).",
    )
    parser.add_argument(
        "--outdir",
        default="results/step01_qpcr",
        help="Output directory for CSV tables and 300-DPI figures.",
    )
    parser.add_argument("--n-boot", type=int, default=1000, help="Bootstrap iterations (default: 1000).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42).")
    args = parser.parse_args(
        [
            "--input",
            "tables/Supplementary_Table_S6_Complete_80Sample_Dataset_v4.xlsx",
            "--outdir",
            "results/step01_qpcr",
            "--n-boot",
            "1000",
            "--seed",
            "42",
        ]
    )

    os.makedirs(args.outdir, exist_ok=True)

    print(f"[1/6] Loading qRT-PCR dataset: {args.input}")
    df = load_qpcr_dataset(args.input, sheet_name=args.sheet)
    df = compute_expression_metrics(df)
    print(f"      Loaded {len(df)} samples (LN={int((df['y']==1).sum())}, HC={int((df['y']==0).sum())})")

    print("[2/6] Computing Table 2 (Differential Expression & LoD Sensitivity)...")
    t2 = compute_table2_diff_expression(df)
    t2.to_csv(os.path.join(args.outdir, "out_table2_diff_expr.csv"), index=False)
    print(t2[["Transcript", "n_HC", "n_LN", "HC_Median_2negdCt_x1e3", "LN_Median_2negdCt_x1e3", "MWU_P"]].to_string(index=False))

    print("\n[3/6] Computing Supplementary Table S4 (Raw Ct & Run-Order Sub-Block Audits)...")
    s4_raw, s4_sb = compute_raw_ct_and_subblock_audits(df)
    s4_raw.to_csv(os.path.join(args.outdir, "out_supp_s4_raw_ct_audit.csv"), index=False)
    s4_sb.to_csv(os.path.join(args.outdir, "out_supp_s4_subblock_audit.csv"), index=False)
    print(s4_raw[["Transcript", "LN_Mean", "HC_Mean", "Mean_Shift_LN_minus_HC_cycles", "Levene_P_mean_centered", "Raw_MWU_P"]].to_string(index=False))

    print("\n[4/6] Computing Supplementary Table S5 (Spearman / Partial Spearman & WNT1 Tail)...")
    s5_corr, s5_tail = compute_correlations_and_wnt1_tail(df)
    s5_corr.to_csv(os.path.join(args.outdir, "out_supp_s5_correlations.csv"), index=False)
    s5_tail.to_csv(os.path.join(args.outdir, "out_supp_s5_wnt1_tail.csv"), index=False)
    print(s5_corr[["Pair", "Normalized_neg_dCt_Spearman_rho", "Normalized_neg_dCt_P", "GAPDH_Controlled_Partial_rho", "GAPDH_Controlled_Partial_P"]].to_string(index=False))

    print(f"\n[5/6] Computing Table 3 (ROC Models & {args.n_boot}-Iteration Harrell Bootstrap, seed={args.seed})...")
    t3 = compute_table3_roc_models(df, n_boot=args.n_boot, seed=args.seed)
    t3.to_csv(os.path.join(args.outdir, "out_table3_roc_bootstrap.csv"), index=False)
    print(t3[["Model", "n_total", "Apparent_AUC", "Opt_Corr_AUC", "Opt_Corr_CI_Low", "Opt_Corr_CI_High", "LRT_P_vs_LINC00261"]].to_string(index=False))

    print("\n[6/6] Rendering 300-DPI figures (Supplementary Fig. S1 & S2)...")
    generate_figures(df, t3, args.outdir)
    print(f"Done. All outputs saved to: {args.outdir}")


if __name__ == "__main__":
    main()
