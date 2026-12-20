#!/usr/bin/env python3
"""
04_geo_gse232381_rnaseq.py
==========================
Target-gene extraction, expression summarization, and EBSeq PPEE/PPDE
statistical auditing for GEO dataset GSE232381 (GPL24676, Illumina NovaSeq
6000; PBMC bulk RNA-seq comparing Active LN vs. Inactive/Remission LN).

Target transcripts & aliases:
    - LINC00899 (Ensembl: ENSG00000249859)
    - LINC00261 (Ensembl: ENSG00000259974)
    - WSPAR     (alias: lncTCF7; Ensembl fallback guarded to prevent mislabeling)
    - WNT1      (Ensembl: ENSG00000125084)

Methodological note (EBSeq PPEE vs. PPDE):
    In EBSeq output tables, `PPEE` stands for *Posterior Probability of Equal
    Expression*, and `PPDE = 1 - PPEE` is the *Posterior Probability of
    Differential Expression*. A high PPEE (e.g., 0.9648) corresponds to a low
    PPDE (0.0352) and indicates NO statistically significant differential
    expression (FDR >= 0.05). This script explicitly computes PPDE, verifies
    the mathematical consistency between `Fold change`, `Log2FC`, and `PPEE`,
    and prints a clear diagnostic flag whenever PPEE is high.

Outputs:
    - out_gse232381_target_summary.csv  : Per-target expression & EBSeq audit summary
    - out_gse232381_sample_metrics.csv  : Long-format sample-level Expected count/TPM/FPKM
    - fig_gse232381_rnaseq.png          : 300-DPI two-panel summary figure

Usage (offline, local CSV/TSV/XLSX file):
    python 04_geo_gse232381_rnaseq.py --input data/Final_RNAseq_Comparison_GSE232381.csv --outdir results/step04_gse232381

Usage (check/download GSE232381 supplementary file list from NCBI GEO FTP):
    python 04_geo_gse232381_rnaseq.py --download --outdir results/step04_gse232381
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GSE232381_SUPPL_DIR = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232381/suppl/"
)

TARGET_SPECS: List[Dict[str, object]] = [
    {
        "target": "LINC00261",
        "aliases": ["LINC00261"],
        "ensembl_candidates": ["ENSG00000259974"],
    },
    {
        "target": "LINC00899",
        "aliases": ["LINC00899"],
        "ensembl_candidates": ["ENSG00000249859", "ENSG00000231711"],
    },
    {
        "target": "WSPAR",
        "aliases": ["WSPAR", "lncTCF7"],
        "ensembl_candidates": [],  # Avoid erroneous cross-gene Ensembl fallbacks
    },
    {
        "target": "WNT1",
        "aliases": ["WNT1"],
        "ensembl_candidates": ["ENSG00000125084"],
    },
]


# ---------------------------------------------------------------------------
# Download & File Loading Utilities
# ---------------------------------------------------------------------------
def download_gse232381_suppl(dest_dir: str, url: str = GSE232381_SUPPL_DIR, timeout: int = 120) -> str:
    """Discover and download the first tabular supplementary file from NCBI GEO FTP."""
    try:
        import requests
    except ImportError as exc:
        raise ImportError(
            "The `requests` package is required for --download. Install it with `pip install requests`."
        ) from exc

    os.makedirs(dest_dir, exist_ok=True)
    print(f"[INFO] Listing supplementary files at {url} ...")
    resp = requests.get(url, timeout=timeout)
    resp.raise_for_status()

    matches = re.findall(r'href="([^"]+\.(?:csv|tsv|txt|xlsx|xls)(?:\.gz)?)"', resp.text, flags=re.I)
    if not matches:
        raise FileNotFoundError(
            f"No tabular supplementary file found at {url}. Please download manually from NCBI GEO."
        )

    fname = matches[0]
    file_url = url + fname
    dest_path = os.path.join(dest_dir, fname)
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 0:
        print(f"[INFO] Using cached file: {dest_path}")
        return dest_path

    print(f"[INFO] Downloading {file_url} ...")
    with requests.get(file_url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        with open(dest_path, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1024 * 256):
                if chunk:
                    fh.write(chunk)
    print(f"[INFO] Download completed: {dest_path} ({os.path.getsize(dest_path):,} bytes)")
    return dest_path


def load_rnaseq_table(filepath: str, sheet_name: Optional[str] = None) -> pd.DataFrame:
    """Load GSE232381 RNA-seq table from CSV, TSV/TXT (optionally gzipped), or Excel."""
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Input file not found: {filepath}")

    lower = filepath.lower()
    if lower.endswith((".xlsx", ".xls")):
        xls = pd.ExcelFile(filepath)
        sheet = sheet_name if sheet_name is not None else xls.sheet_names[0]
        return pd.read_excel(filepath, sheet_name=sheet)
    if lower.endswith(".csv") or lower.endswith(".csv.gz"):
        return pd.read_csv(filepath, low_memory=False)
    return pd.read_csv(filepath, sep="\t", low_memory=False)


def _find_col(columns: List[str], patterns: List[str]) -> Optional[str]:
    for pat in patterns:
        for col in columns:
            if re.search(pat, str(col).strip(), flags=re.IGNORECASE):
                return col
    return None


def _detect_sample_cols(columns: List[str], prefix_pattern: str) -> List[str]:
    return [c for c in columns if re.search(prefix_pattern, str(c).strip(), flags=re.IGNORECASE)]


def _extract_sample_id(col_name: str) -> str:
    m = re.search(r"\(([^)]+)\)", str(col_name))
    return m.group(1).strip() if m else str(col_name).strip()


# ---------------------------------------------------------------------------
# Target Extraction & EBSeq Statistical Audit
# ---------------------------------------------------------------------------
def analyze_gse232381(df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Extract the 4 target genes, summarize sample-level Expected count / TPM / FPKM,
    and audit EBSeq Fold change, Log2FC, PPEE, and PPDE (= 1 - PPEE).
    """
    cols = list(df.columns)
    gene_id_col = _find_col(cols, [r"^gene\s*id$", r"^gene$", r"^symbol$", r"ensembl"])
    target_col = _find_col(cols, [r"^target[_\s]*gene$"])
    alias_col = _find_col(cols, [r"^matched[_\s]*alias$"])
    desc_col = _find_col(cols, [r"^description$"])
    fc_col = _find_col(cols, [r"fold\s*change.*active.*inactive", r"^fold\s*change", r"^fc$"])
    log2fc_col = _find_col(cols, [r"^log2\s*fc$", r"log2.*fold.*change"])
    ppee_col = _find_col(cols, [r"^ppee", r"posterior.*equal"])
    ppde_col = _find_col(cols, [r"^ppde", r"posterior.*diff"])
    sig_col = _find_col(cols, [r"^significance$", r"^sig$"])

    exp_cols = _detect_sample_cols(cols, r"^expected\s*count\s*\(")
    tpm_cols = _detect_sample_cols(cols, r"^tpm\s*\(")
    fpkm_cols = _detect_sample_cols(cols, r"^fpkm\s*\(")

    summary_rows: List[Dict[str, object]] = []
    long_rows: List[Dict[str, object]] = []

    for spec in TARGET_SPECS:
        target = str(spec["target"])
        aliases_upper = {a.upper() for a in spec["aliases"]}
        ens_upper = {e.upper() for e in spec["ensembl_candidates"]}

        matched = df.iloc[0:0]
        match_source = "None"

        if target_col is not None:
            m = df[df[target_col].astype(str).str.strip().str.upper() == target.upper()]
            if not m.empty:
                matched = m
                match_source = target_col

        if matched.empty and gene_id_col is not None:
            gid_norm = df[gene_id_col].astype(str).str.strip().str.replace(r"\.\d+$", "", regex=True).str.upper()
            m = df[gid_norm.isin(aliases_upper)]
            if not m.empty:
                matched = m
                match_source = gene_id_col

        if matched.empty and alias_col is not None:
            m = df[df[alias_col].astype(str).str.strip().str.upper().isin(aliases_upper)]
            if not m.empty:
                matched = m
                match_source = alias_col

        if matched.empty and gene_id_col is not None and ens_upper:
            gid_norm = df[gene_id_col].astype(str).str.strip().str.replace(r"\.\d+$", "", regex=True).str.upper()
            m = df[gid_norm.isin(ens_upper)]
            if not m.empty:
                matched = m
                match_source = f"{gene_id_col} (Ensembl)"

        if matched.empty:
            summary_rows.append({
                "Target_Gene": target,
                "Status": "Absent from GSE232381 table",
                "Match_Source": match_source,
                "Matched_GeneID": "NA",
                "Description": "NA",
                "n_Samples_Total": len(exp_cols) or len(tpm_cols) or len(fpkm_cols),
                "n_NonZero_ExpectedCount": pd.NA,
                "ExpCount_Median_IQR": "NA",
                "ExpCount_Mean_SD": "NA",
                "n_NonZero_TPM": pd.NA,
                "TPM_Median_IQR": "NA",
                "TPM_Mean_SD": "NA",
                "TPM_Min_Max": "NA",
                "n_NonZero_FPKM": pd.NA,
                "FPKM_Median_IQR": "NA",
                "FPKM_Mean_SD": "NA",
                "Fold_Change_Active_vs_Inactive": np.nan,
                "Log2FC_Reported": np.nan,
                "Log2FC_Recomputed": np.nan,
                "PPEE": np.nan,
                "PPDE_1_minus_PPEE": np.nan,
                "Reported_Significance": pd.NA,
                "EBSeq_Interpretation": "Not evaluated (absent from file)",
            })
            continue

        if len(matched) > 1:
            print(f"[WARNING] Multiple rows ({len(matched)}) matched {target}; using the first row.")
        row = matched.iloc[0]

        def _summarize_vec(sample_cols: List[str]) -> Tuple[object, str, str, str]:
            if not sample_cols:
                return pd.NA, "NA", "NA", "NA"
            vals = pd.to_numeric(row[sample_cols], errors="coerce").dropna()
            if vals.empty:
                return 0, "NA", "NA", "NA"
            nz = int((vals > 0).sum())
            med_iqr = f"{vals.median():.2f} ({vals.quantile(0.25):.2f}-{vals.quantile(0.75):.2f})"
            mean_sd = f"{vals.mean():.2f} ({vals.std(ddof=1):.2f})"
            min_max = f"{vals.min():.2f}-{vals.max():.2f}"
            return nz, med_iqr, mean_sd, min_max

        nz_exp, exp_med, exp_mean, _ = _summarize_vec(exp_cols)
        nz_tpm, tpm_med, tpm_mean, tpm_mm = _summarize_vec(tpm_cols)
        nz_fpkm, fpkm_med, fpkm_mean, _ = _summarize_vec(fpkm_cols)

        # Store sample-level long table for plotting/QC
        sample_map: Dict[str, Dict[str, object]] = {}
        for metric_lbl, s_cols in [("Expected_Count", exp_cols), ("TPM", tpm_cols), ("FPKM", fpkm_cols)]:
            for c in s_cols:
                sid = _extract_sample_id(c)
                if sid not in sample_map:
                    sample_map[sid] = {"Target_Gene": target, "Sample_ID": sid}
                sample_map[sid][metric_lbl] = pd.to_numeric(row[c], errors="coerce")
        long_rows.extend(sample_map.values())

        # Extract and audit EBSeq stats
        fc_val = float(pd.to_numeric(row[fc_col], errors="coerce")) if fc_col else np.nan
        l2fc_rep = float(pd.to_numeric(row[log2fc_col], errors="coerce")) if log2fc_col else np.nan
        l2fc_calc = float(np.log2(fc_val)) if (pd.notna(fc_val) and fc_val > 0) else np.nan

        if ppee_col is not None:
            ppee_val = float(pd.to_numeric(row[ppee_col], errors="coerce"))
            ppde_val = float(1.0 - ppee_val) if pd.notna(ppee_val) else np.nan
        elif ppde_col is not None:
            ppde_val = float(pd.to_numeric(row[ppde_col], errors="coerce"))
            ppee_val = float(1.0 - ppde_val) if pd.notna(ppde_val) else np.nan
        else:
            ppee_val, ppde_val = np.nan, np.nan

        sig_rep = row[sig_col] if sig_col is not None else pd.NA

        # Determine clear status and EBSeq interpretation
        if (isinstance(nz_exp, int) and nz_exp == 0) and (isinstance(nz_tpm, int) and nz_tpm == 0):
            status_lbl = "All-zero counts across all samples"
            interp = "Unexpressed / not testable in EBSeq"
        elif pd.notna(ppee_val):
            status_lbl = "Expressed and tested in EBSeq"
            if ppee_val > 0.05:
                interp = f"NOT significant (PPEE={ppee_val:.4f} -> PPDE={ppde_val:.4f} < 0.95)"
                print(
                    f"[AUDIT FLAG] {target}: PPEE={ppee_val:.4f} means Posterior Probability of EQUAL "
                    f"Expression is {100.0 * ppee_val:.1f}% (PPDE={ppde_val:.4f}; NOT significant at FDR < 0.05)."
                )
            else:
                interp = f"Significant (PPEE={ppee_val:.4f} -> PPDE={ppde_val:.4f} >= 0.95)"
        else:
            status_lbl = "Present without EBSeq test statistics"
            interp = "EBSeq PPEE/PPDE unavailable"

        summary_rows.append({
            "Target_Gene": target,
            "Status": status_lbl,
            "Match_Source": match_source,
            "Matched_GeneID": str(row[gene_id_col]).strip() if gene_id_col else target,
            "Description": str(row[desc_col]).strip() if (desc_col and pd.notna(row[desc_col])) else "NA",
            "n_Samples_Total": len(exp_cols) or len(tpm_cols) or len(fpkm_cols),
            "n_NonZero_ExpectedCount": nz_exp,
            "ExpCount_Median_IQR": exp_med,
            "ExpCount_Mean_SD": exp_mean,
            "n_NonZero_TPM": nz_tpm,
            "TPM_Median_IQR": tpm_med,
            "TPM_Mean_SD": tpm_mean,
            "TPM_Min_Max": tpm_mm,
            "n_NonZero_FPKM": nz_fpkm,
            "FPKM_Median_IQR": fpkm_med,
            "FPKM_Mean_SD": fpkm_mean,
            "Fold_Change_Active_vs_Inactive": fc_val,
            "Log2FC_Reported": l2fc_rep,
            "Log2FC_Recomputed": l2fc_calc,
            "PPEE": ppee_val,
            "PPDE_1_minus_PPEE": ppde_val,
            "Reported_Significance": sig_rep,
            "EBSeq_Interpretation": interp,
        })

    sum_df = pd.DataFrame(summary_rows)
    for c in ("n_NonZero_ExpectedCount", "n_NonZero_TPM", "n_NonZero_FPKM"):
        sum_df[c] = sum_df[c].astype("Int64")

    return sum_df, pd.DataFrame(long_rows)


# ---------------------------------------------------------------------------
# Visualization (300 DPI Two-Panel Figure)
# ---------------------------------------------------------------------------
def plot_gse232381_summary(
    sum_df: pd.DataFrame,
    long_df: pd.DataFrame,
    out_path: str,
) -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.edgecolor"] = "#1A1A1A"
    plt.rcParams["axes.linewidth"] = 0.85

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(10.2, 4.4), dpi=300, gridspec_kw={"width_ratios": [1.05, 1.15]}
    )
    fig.patch.set_facecolor("white")

    # Panel a: Active vs. Inactive Log2FC + PPEE annotation
    genes = sum_df["Target_Gene"].tolist()
    l2fcs = [
        float(v) if pd.notna(v) else 0.0
        for v in sum_df["Log2FC_Recomputed"].combine_first(sum_df["Log2FC_Reported"])
    ]
    colors = []
    for _, r in sum_df.iterrows():
        if pd.notna(r["PPEE"]) and float(r["PPEE"]) <= 0.05:
            colors.append("#C0392B")
        elif pd.notna(r["Log2FC_Recomputed"]) or pd.notna(r["Log2FC_Reported"]):
            colors.append("#2E86AB")
        else:
            colors.append("#CBD5E1")

    x = np.arange(len(genes))
    bars = ax1.bar(x, l2fcs, width=0.52, color=colors, edgecolor="#1A1A1A", linewidth=0.7, zorder=3)
    ax1.axhline(0, color="#1A1A1A", linewidth=1.0, zorder=2)

    ymin = min(min(l2fcs), -0.1) - 0.14
    ymax = max(max(l2fcs), 0.1) + 0.12
    ax1.set_ylim(ymin, ymax)

    for rect, (_, r) in zip(bars, sum_df.iterrows()):
        fc_val = r["Log2FC_Recomputed"] if pd.notna(r["Log2FC_Recomputed"]) else r["Log2FC_Reported"]
        xc = rect.get_x() + rect.get_width() / 2.0
        if pd.isna(fc_val):
            status_short = "Absent" if "Absent" in str(r["Status"]) else "All-zero"
            ax1.text(xc, 0.02, status_short, ha="center", va="bottom", fontsize=7.4, style="italic", color="#4B5563")
        else:
            ppee_s = f"\nPPEE={r['PPEE']:.3f} (ns)" if pd.notna(r["PPEE"]) and float(r["PPEE"]) > 0.05 else (
                f"\nPPEE={r['PPEE']:.3f} *" if pd.notna(r["PPEE"]) else ""
            )
            va = "top" if fc_val < 0 else "bottom"
            y_txt = fc_val - 0.015 if fc_val < 0 else fc_val + 0.015
            ax1.text(xc, y_txt, f"{fc_val:+.4f}{ppee_s}", ha="center", va=va, fontsize=7.1, fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels(genes, fontsize=8.8, fontweight="bold", style="italic")
    ax1.set_ylabel("Log2 Fold Change (Active / Inactive LN)", fontsize=8.6, fontweight="bold")
    ax1.set_title("a   GSE232381 PBMC RNA-seq Log2FC (EBSeq)", loc="left", fontsize=9.6, fontweight="bold", color="#0F243E", pad=8)
    ax1.grid(axis="y", linestyle=":", alpha=0.45, color="#94A3B8", zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel b: Sample-level TPM distribution for expressed target(s)
    rng = np.random.default_rng(42)
    tpm_sub = long_df.dropna(subset=["TPM"]).copy() if (not long_df.empty and "TPM" in long_df.columns) else pd.DataFrame()
    if tpm_sub.empty:
        ax2.text(0.5, 0.5, "No sample-level TPM columns available.", ha="center", va="center", transform=ax2.transAxes)
    else:
        present_genes = [g for g in genes if g in set(tpm_sub["Target_Gene"])]
        data_groups = [tpm_sub.loc[tpm_sub["Target_Gene"] == g, "TPM"].to_numpy(dtype=float) for g in present_genes]
        positions = np.arange(len(present_genes))

        bp = ax2.boxplot(
            data_groups,
            positions=positions,
            widths=0.42,
            patch_artist=True,
            showfliers=False,
            medianprops=dict(color="#111827", linewidth=1.5),
            whiskerprops=dict(color="#111827", linewidth=0.9),
            capprops=dict(color="#111827", linewidth=0.9),
        )
        for patch, g in zip(bp["boxes"], present_genes):
            patch.set_facecolor("#2E86AB" if g == "LINC00899" else "#CBD5E1")
            patch.set_alpha(0.75)
            patch.set_edgecolor("#111827")

        for xi, vals in zip(positions, data_groups):
            jitter = rng.uniform(-0.14, 0.14, size=len(vals))
            ax2.scatter(np.full_like(vals, xi) + jitter, vals, s=16, color="#0F243E", alpha=0.55, zorder=3)

        ax2.set_xticks(positions)
        ax2.set_xticklabels(present_genes, fontsize=8.8, fontweight="bold", style="italic")
        ax2.set_ylabel("TPM (Individual PBMC Samples)", fontsize=8.6, fontweight="bold")
        ax2.set_title("b   Sample-Level TPM Distribution (n = 25 Samples)", loc="left", fontsize=9.6, fontweight="bold", color="#0F243E", pad=8)
        ax2.grid(axis="y", linestyle=":", alpha=0.45, color="#94A3B8", zorder=0)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)

    plt.tight_layout(pad=1.4)
    plt.savefig(out_path, dpi=300)
    plt.close()


# ---------------------------------------------------------------------------
# Main CLI Entry Point
# ---------------------------------------------------------------------------
def main() -> None:
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_input = os.path.join(script_dir, "Final_RNAseq_Comparison_GSE232381.csv")

    parser = argparse.ArgumentParser(
        description="Analyze GSE232381 (GPL24676) PBMC bulk RNA-seq target genes and audit EBSeq PPEE/PPDE."
    )
    parser.add_argument("--input", default=None, help="Local path to Final_RNAseq_Comparison_GSE232381.csv or supplementary file.")
    parser.add_argument("--sheet", default=None, help="Optional Excel worksheet name.")
    parser.add_argument("--download", action="store_true", help="Attempt to download supplementary table from NCBI GEO FTP.")
    parser.add_argument("--cache-dir", default=os.path.join(script_dir, "data", "gse232381"), help="Cache directory for --download.")
    parser.add_argument("--outdir", default=os.path.join(script_dir, "results", "step04_gse232381"), help="Output directory.")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    if args.input is not None:
        in_path = args.input
    elif args.download:
        in_path = download_gse232381_suppl(args.cache_dir)
    elif os.path.exists(default_input):
        in_path = default_input
    else:
        print("[ERROR] Provide either --input <path/to/GSE232381_table.csv> or --download.", file=sys.stderr)
        sys.exit(1)

    print(f"[1/4] Loading GSE232381 dataset: {in_path}")
    raw_df = load_rnaseq_table(in_path, sheet_name=args.sheet)
    print(f"      Loaded shape: {raw_df.shape[0]:,} rows x {raw_df.shape[1]:,} columns")

    print("[2/4] Extracting target genes & auditing EBSeq PPEE/PPDE...")
    sum_df, long_df = analyze_gse232381(raw_df)

    sum_csv = os.path.join(args.outdir, "out_gse232381_target_summary.csv")
    long_csv = os.path.join(args.outdir, "out_gse232381_sample_metrics.csv")
    sum_df.to_csv(sum_csv, index=False)
    long_df.to_csv(long_csv, index=False)

    print("\n--- GSE232381 Target Gene Summary ---")
    print(
        sum_df[[
            "Target_Gene", "Status", "n_NonZero_TPM", "TPM_Median_IQR",
            "Fold_Change_Active_vs_Inactive", "Log2FC_Recomputed", "PPEE", "PPDE_1_minus_PPEE", "EBSeq_Interpretation",
        ]].to_string(index=False)
    )

    print("\n[3/4] Checking Log2FC arithmetic consistency...")
    for _, r in sum_df.iterrows():
        if pd.notna(r["Log2FC_Reported"]) and pd.notna(r["Log2FC_Recomputed"]):
            diff = abs(float(r["Log2FC_Reported"]) - float(r["Log2FC_Recomputed"]))
            status = "OK" if diff < 1e-4 else f"DIFF={diff:.6f}"
            print(f"      {r['Target_Gene']}: reported={r['Log2FC_Reported']:.6f}, recomputed=log2(FC)={r['Log2FC_Recomputed']:.6f} [{status}]")

    print("\n[4/4] Generating 300-DPI publication figure...")
    fig_path = os.path.join(args.outdir, "fig_gse232381_rnaseq.png")
    plot_gse232381_summary(sum_df, long_df, fig_path)
    print(f"Done. Saved:\n  - {sum_csv}\n  - {long_csv}\n  - {fig_path}")


if __name__ == "__main__":
    main()