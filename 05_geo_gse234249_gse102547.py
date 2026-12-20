#!/usr/bin/env python3
"""
05_geo_gse234249_gse102547.py
=============================
Cross-platform microarray analysis and platform probe-coverage audit for:
  - Part A: GSE234249 (GPL26963 — Agilent-085982 Arraystar Human LncRNA V5;
            whole blood, exploratory cohort, n = 3 LN vs. n = 3 Healthy)
  - Part B: GSE102547 (GPL21572 — Arraystar Human LncRNA Microarray V3.0;
            cell-free plasma, platform probe-coverage audit across 61,184 probes)

Target transcripts & RefSeq/alias mappings:
    - WNT1      : WNT1, NM_005430
    - LINC00261 : LINC00261, NR_001558
    - LINC00899 : LINC00899, NR_027036
    - WSPAR     : WSPAR, lncTCF7, NR_131252
      (Note: WNT5A-AS1 and ENSG00000251201 [TMED7-TICAM2] are intentionally
       excluded to prevent erroneous cross-gene mapping.)

Outputs:
    - out_gse234249_stats.csv           : Per-gene stats + exact MWU P + BH-FDR
    - out_gse102547_platform_audit.csv  : GPL21572 probe coverage audit table
    - fig_gse234249_expression.png      : 300-DPI grouped boxplot + sample points

Usage (offline, local files):
    python 05_geo_gse234249_gse102547.py \
      --gse234249-matrix data/GSE234249_series_matrix.txt.gz \
      --gse234249-gpl data/GPL26963.annot.gz \
      --gse102547-gpl data/GPL21572.annot.gz \
      --outdir results/step05_gse234249_gse102547

Usage (auto-download from NCBI GEO FTP):
    python 05_geo_gse234249_gse102547.py --download --outdir results/step05_gse234249_gse102547
"""

from __future__ import annotations

import argparse
import gzip
import math
import os
import re
import sys
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

GSE234249_MATRIX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234249/matrix/"
    "GSE234249_series_matrix.txt.gz"
)
GSE102547_MATRIX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102547/matrix/"
    "GSE102547_series_matrix.txt.gz"
)
GPL26963_SOFT_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL26963&targ=self&form=text&view=data"
)
GPL21572_SOFT_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL21572&targ=self&form=text&view=data"
)

TARGET_QUERIES: List[Tuple[str, List[str]]] = [
    ("WNT1", ["WNT1", "NM_005430"]),
    ("LINC00261", ["LINC00261", "NR_001558"]),
    ("LINC00899", ["LINC00899", "NR_027036"]),
    ("WSPAR", ["WSPAR", "LNCTCF7", "NR_131252"]),
]


# ---------------------------------------------------------------------------
# Generic I/O & Statistical Helpers
# ---------------------------------------------------------------------------
def _is_valid_gzip(path: str) -> bool:
    """Return True if path is a complete, readable gzip file."""
    try:
        with gzip.open(path, "rb") as fh:
            while fh.read(1024 * 1024):
                pass
        return True
    except (OSError, EOFError, gzip.BadGzipFile):
        return False


def download_file(url: str, dest_path: str, timeout: int = 180) -> str:
    """Download a file from NCBI GEO with integrity-checked local caching."""
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 0:
        if not dest_path.lower().endswith(".gz") or _is_valid_gzip(dest_path):
            print(f"[INFO] Using cached file: {dest_path}")
            return dest_path
        print(f"[WARN] Cached file is corrupted or truncated; re-downloading: {dest_path}", file=sys.stderr)
        os.remove(dest_path)
    try:
        import requests
    except ImportError as exc:
        raise ImportError(
            "The `requests` package is required for --download. Install it with `pip install requests`."
        ) from exc

    os.makedirs(os.path.dirname(os.path.abspath(dest_path)), exist_ok=True)
    tmp_path = f"{dest_path}.part"
    print(f"[INFO] Downloading {url} ...")
    with requests.get(url, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        with open(tmp_path, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 512):
                if chunk:
                    fh.write(chunk)
    if dest_path.lower().endswith(".gz") and not _is_valid_gzip(tmp_path):
        os.remove(tmp_path)
        raise EOFError(f"Downloaded file is corrupted or incomplete (invalid gzip stream): {dest_path}")
    os.replace(tmp_path, dest_path)
    print(f"[INFO] Downloaded: {dest_path} ({os.path.getsize(dest_path):,} bytes)")
    return dest_path


def _open_text(filepath: str):
    if filepath.lower().endswith(".gz"):
        return gzip.open(filepath, "rt", encoding="utf-8", errors="replace")
    return open(filepath, "r", encoding="utf-8", errors="replace")


def _split_geo_line(line: str) -> List[str]:
    return [p.strip().strip('"') for p in line.rstrip("\r\n").split("\t")]


def parse_series_matrix(filepath: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series matrix (.txt or .txt.gz) into (expr_df, meta_df)."""
    sample_ids: List[str] = []
    titles: List[str] = []
    char_rows: List[List[str]] = []
    data_start: Optional[int] = None

    with _open_text(filepath) as fh:
        for idx, line in enumerate(fh):
            if line.startswith("!Sample_geo_accession"):
                sample_ids = _split_geo_line(line)[1:]
            elif line.startswith("!Sample_title"):
                titles = _split_geo_line(line)[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append(_split_geo_line(line)[1:])
            elif line.startswith("!series_matrix_table_begin"):
                data_start = idx + 1
                break

    if data_start is None:
        raise ValueError(f"Missing `!series_matrix_table_begin` in {filepath}")

    meta_records = []
    for i, gsm in enumerate(sample_ids):
        rec = {
            "GSM": gsm,
            "Title": titles[i] if i < len(titles) else "",
        }
        chars = [cr[i] for cr in char_rows if i < len(cr) and cr[i]]
        rec["raw_characteristics"] = " | ".join(chars)
        meta_records.append(rec)
    meta_df = pd.DataFrame(meta_records)

    expr_df = pd.read_csv(
        filepath,
        sep="\t",
        skiprows=data_start,
        comment="!",
        index_col=0,
        low_memory=False,
    )
    expr_df.index = expr_df.index.astype(str).str.strip().str.strip('"')
    expr_df.columns = [str(c).strip().strip('"') for c in expr_df.columns]
    expr_df = expr_df.apply(pd.to_numeric, errors="coerce").dropna(how="all")

    common = [c for c in meta_df["GSM"] if c in expr_df.columns]
    meta_df = meta_df[meta_df["GSM"].isin(common)].set_index("GSM").loc[common].reset_index()
    return expr_df[common], meta_df


def load_platform_table(filepath: str) -> pd.DataFrame:
    """Load GEO GPL annotation table (.annot.gz, SOFT text, .txt, .tsv, .csv)."""
    lower = filepath.lower()
    if lower.endswith((".csv", ".csv.gz")):
        df = pd.read_csv(filepath, comment="#", low_memory=False, dtype=str)
    else:
        skiprows = 0
        with _open_text(filepath) as fh:
            for idx, line in enumerate(fh):
                if line.startswith("!platform_table_begin"):
                    skiprows = idx + 1
                    break
        df = pd.read_csv(
            filepath,
            sep="\t",
            skiprows=skiprows,
            comment="!",
            low_memory=False,
            dtype=str,
            on_bad_lines="skip",
        )
        # Drop any comment/metadata rows if no !platform_table_begin header existed
        if skiprows == 0 and len(df.columns) > 0:
            first_col = df.columns[0]
            df = df[~df[first_col].astype(str).str.startswith(("#", "^"))]
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    return df


def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    """Exact Benjamini-Hochberg FDR adjustment preserving NaNs."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    valid = np.isfinite(p)
    pv = p[valid]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty_like(pv)
    res[order] = adj
    out[valid] = res
    return out


def min_exact_mwu_pvalue(n1: int, n2: int) -> float:
    """Exact theoretical minimum two-sided Mann-Whitney U P-value: 2 / C(n1 + n2, n1)."""
    return 2.0 / math.comb(n1 + n2, n1)


def _match_probes(annot_df: pd.DataFrame, tokens: List[str]) -> pd.DataFrame:
    """Search across all annotation columns for exact word-boundary/accession matches."""
    searchable = annot_df.fillna("").agg(" | ".join, axis=1).str.upper()
    parts = []
    for tok in tokens:
        t_up = tok.upper()
        if t_up.startswith(("NM_", "NR_", "ENSG")):
            parts.append(re.escape(t_up))
        else:
            parts.append(r"\b" + re.escape(t_up) + r"\b")
    pat = "(?:" + "|".join(parts) + ")"
    return annot_df[searchable.str.contains(pat, regex=True, na=False)]


def _classify_gse234249_groups(meta_df: pd.DataFrame) -> pd.DataFrame:
    """Assign each GSE234249 whole-blood sample to 'LN' or 'Healthy'."""
    out = meta_df.copy()
    groups = []
    for _, row in out.iterrows():
        txt = f"{row.get('Title', '')} | {row.get('raw_characteristics', '')}".lower()
        if any(k in txt for k in ("healthy", "control", "normal", "hc")):
            groups.append("Healthy")
        elif any(k in txt for k in ("lupus nephritis", "ln", "nephritis", "patient", "sle")):
            groups.append("LN")
        else:
            groups.append("Unknown")
    out["Group"] = groups
    return out


# ---------------------------------------------------------------------------
# Part A: GSE234249 (Whole Blood, GPL26963, n=3 vs. n=3)
# ---------------------------------------------------------------------------
def analyze_gse234249(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    gpl_df: pd.DataFrame,
) -> Tuple[pd.DataFrame, Dict[str, Tuple[np.ndarray, np.ndarray]]]:
    meta_df = _classify_gse234249_groups(meta_df)
    ln_ids = meta_df.loc[meta_df["Group"] == "LN", "GSM"].tolist()
    hc_ids = meta_df.loc[meta_df["Group"] == "Healthy", "GSM"].tolist()

    if len(ln_ids) == 0 or len(hc_ids) == 0:
        raise ValueError(
            f"Could not stratify GSE234249 groups (n_LN={len(ln_ids)}, n_Healthy={len(hc_ids)})."
        )

    p_min_exact = min_exact_mwu_pvalue(len(ln_ids), len(hc_ids))
    print(
        f"[PART A] GSE234249 groups: n_LN={len(ln_ids)}, n_Healthy={len(hc_ids)} | "
        f"Theoretical minimum two-sided exact MWU P = {p_min_exact:.4f}"
    )

    id_col = gpl_df.columns[0]
    rows = []
    plot_data: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}

    for gene, tokens in TARGET_QUERIES:
        hits = _match_probes(gpl_df, tokens)
        matched_ids = [
            str(pid).strip().strip('"')
            for pid in hits[id_col].tolist()
            if str(pid).strip().strip('"') in expr_df.index
        ]

        if not matched_ids:
            rows.append({
                "Gene": gene,
                "Probes_Count": 0,
                "n_Healthy": len(hc_ids),
                "n_LN": len(ln_ids),
                "Mean_Healthy": np.nan,
                "Median_IQR_Healthy": "NA",
                "Mean_LN": np.nan,
                "Median_IQR_LN": "NA",
                "Log2FC": np.nan,
                "P_val_MannWhitney": np.nan,
                "Min_Theoretical_MWU_P": p_min_exact,
                "P_val_Welch_Ttest": np.nan,
            })
            continue

        # Collapse multi-probe genes by mean normalized intensity per sample
        collapsed = expr_df.loc[matched_ids].mean(axis=0)
        v_hc = collapsed[hc_ids].dropna().to_numpy(dtype=float)
        v_ln = collapsed[ln_ids].dropna().to_numpy(dtype=float)
        plot_data[gene] = (v_ln, v_hc)

        _, p_mwu = stats.mannwhitneyu(v_ln, v_hc, alternative="two-sided", method="exact")
        _, p_ttest = stats.ttest_ind(v_ln, v_hc, equal_var=False)

        rows.append({
            "Gene": gene,
            "Probes_Count": len(matched_ids),
            "n_Healthy": len(v_hc),
            "n_LN": len(v_ln),
            "Mean_Healthy": float(np.mean(v_hc)),
            "Median_IQR_Healthy": f"{np.median(v_hc):.3f} ({np.percentile(v_hc, 25):.3f}-{np.percentile(v_hc, 75):.3f})",
            "Mean_LN": float(np.mean(v_ln)),
            "Median_IQR_LN": f"{np.median(v_ln):.3f} ({np.percentile(v_ln, 25):.3f}-{np.percentile(v_ln, 75):.3f})",
            "Log2FC": float(np.mean(v_ln) - np.mean(v_hc)),
            "P_val_MannWhitney": float(p_mwu),
            "Min_Theoretical_MWU_P": p_min_exact,
            "P_val_Welch_Ttest": float(p_ttest),
        })

    out_df = pd.DataFrame(rows)
    out_df["BH_FDR_MWU_4genes"] = benjamini_hochberg(out_df["P_val_MannWhitney"].to_numpy(dtype=float))
    out_df["BH_FDR_Ttest_4genes"] = benjamini_hochberg(out_df["P_val_Welch_Ttest"].to_numpy(dtype=float))
    return out_df, plot_data


def plot_gse234249(plot_data: Dict[str, Tuple[np.ndarray, np.ndarray]], stats_df: pd.DataFrame, out_path: str) -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.edgecolor"] = "#1A1A1A"
    plt.rcParams["axes.linewidth"] = 0.85

    genes = [g for g, _ in TARGET_QUERIES if g in plot_data]
    fig, ax = plt.subplots(figsize=(9.2, 4.7), dpi=300)
    fig.patch.set_facecolor("white")
    rng = np.random.default_rng(42)

    width = 0.30
    for idx, g in enumerate(genes):
        v_ln, v_hc = plot_data[g]
        pos_ln, pos_hc = idx - 0.17, idx + 0.17

        for vals, pos, col in [(v_ln, pos_ln, "#C0392B"), (v_hc, pos_hc, "#2E9D6A")]:
            bp = ax.boxplot(
                [vals],
                positions=[pos],
                widths=width,
                patch_artist=True,
                showfliers=False,
                medianprops=dict(color="#111827", linewidth=1.4),
                whiskerprops=dict(color="#111827", linewidth=0.9),
                capprops=dict(color="#111827", linewidth=0.9),
            )
            bp["boxes"][0].set_facecolor(col)
            bp["boxes"][0].set_alpha(0.82)
            bp["boxes"][0].set_edgecolor("#111827")
            jitter = rng.uniform(-0.07, 0.07, size=len(vals))
            ax.scatter(np.full_like(vals, pos) + jitter, vals, s=26, color="#1F2937", alpha=0.75, zorder=3)

        r = stats_df[stats_df["Gene"] == g].iloc[0]
        y_top = max(float(np.max(v_ln)), float(np.max(v_hc)))
        ax.text(idx, y_top + 0.05, f"P={r['P_val_MannWhitney']:.2f}\nLog2FC={r['Log2FC']:+.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#0F243E")

    ax.scatter([], [], color="#C0392B", marker="s", s=55, label="LN (n = 3)")
    ax.scatter([], [], color="#2E9D6A", marker="s", s=55, label="Healthy (n = 3)")
    ax.set_xticks(np.arange(len(genes)))
    ax.set_xticklabels(genes, fontsize=9.2, fontweight="bold", style="italic")
    ax.set_ylabel("Expression Intensity (Normalized Log2)", fontsize=9.0, fontweight="bold")
    ax.set_title("GSE234249 (GPL26963): Target Gene Expression in Whole Blood (n = 3 vs. n = 3)", fontsize=10.5, fontweight="bold", color="#0F243E", pad=12)
    ax.grid(axis="y", linestyle=":", alpha=0.45, color="#94A3B8")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower left", fontsize=8.4, frameon=True)

    plt.tight_layout(pad=1.3)
    plt.savefig(out_path, dpi=300)
    plt.close()


# ---------------------------------------------------------------------------
# Part B: GSE102547 (Plasma, GPL21572, Platform Probe-Coverage Audit)
# ---------------------------------------------------------------------------
def audit_gse102547_platform(gpl_df: pd.DataFrame) -> pd.DataFrame:
    total_probes = len(gpl_df)
    print(f"[PART B] Auditing GPL21572 (Arraystar Human LncRNA V3.0): {total_probes:,} total probes")

    rows = []
    for gene, tokens in TARGET_QUERIES:
        hits = _match_probes(gpl_df, tokens)
        n_det = int(len(hits))
        rows.append({
            "Dataset": "GSE102547",
            "Platform": "GPL21572 (Arraystar Human LncRNA V3.0)",
            "Sample_Type": "Plasma",
            "Gene": gene,
            "Probes_Checked": total_probes,
            "Probes_Detected": n_det,
            "Status": "Not Annotated / Absent" if n_det == 0 else f"Detected ({n_det} probes)",
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Main CLI Entry Point
# ---------------------------------------------------------------------------
def main() -> None:
    script_dir = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(
        description="Analyze GSE234249 (GPL26963) whole blood and audit GSE102547 (GPL21572) plasma platform."
    )
    parser.add_argument("--gse234249-matrix", default=None, help="Local path to GSE234249_series_matrix.txt[.gz].")
    parser.add_argument("--gse234249-gpl", default=None, help="Local path to GPL26963 annotation table.")
    parser.add_argument("--gse102547-gpl", default=None, help="Local path to GPL21572 annotation table.")
    parser.add_argument("--download", action="store_true", help="Auto-download GEO files if local paths are omitted.")
    parser.add_argument("--cache-dir", default=os.path.join(script_dir, "data", "step05"), help="Local cache directory for --download.")
    parser.add_argument("--outdir", default=os.path.join(script_dir, "results", "step05_gse234249_gse102547"), help="Output directory.")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    m249 = args.gse234249_matrix
    g249 = args.gse234249_gpl
    g102 = args.gse102547_gpl

    default_m249 = os.path.join(args.cache_dir, "GSE234249_series_matrix.txt.gz")
    default_g249 = os.path.join(args.cache_dir, "GPL26963_platform.txt")
    default_g102 = os.path.join(args.cache_dir, "GPL21572_platform.txt")

    if m249 is None:
        m249 = default_m249 if os.path.exists(default_m249) else download_file(GSE234249_MATRIX_URL, default_m249)
    if g249 is None:
        g249 = default_g249 if os.path.exists(default_g249) else download_file(GPL26963_SOFT_URL, default_g249)
    if g102 is None:
        g102 = default_g102 if os.path.exists(default_g102) else download_file(GPL21572_SOFT_URL, default_g102)

    # Part A
    if m249 and g249:
        expr_249, meta_249 = parse_series_matrix(m249)
        gpl_249 = load_platform_table(g249)
        stats_df, plot_data = analyze_gse234249(expr_249, meta_249, gpl_249)

        out_249 = os.path.join(args.outdir, "out_gse234249_stats.csv")
        stats_df.to_csv(out_249, index=False)
        print("\n--- GSE234249 Whole-Blood Differential Expression (n=3 vs. n=3) ---")
        print(
            stats_df[[
                "Gene", "Probes_Count", "Mean_Healthy", "Mean_LN",
                "Log2FC", "P_val_MannWhitney", "P_val_Welch_Ttest", "BH_FDR_MWU_4genes",
            ]].to_string(index=False)
        )

        if plot_data:
            fig_path = os.path.join(args.outdir, "fig_gse234249_expression.png")
            plot_gse234249(plot_data, stats_df, fig_path)
            print(f"Saved: {out_249}, {fig_path}")
    else:
        print("[SKIP] Part A (GSE234249): provide --gse234249-matrix and --gse234249-gpl (or --download).")

    # Part B
    if g102:
        gpl_102 = load_platform_table(g102)
        audit_df = audit_gse102547_platform(gpl_102)
        out_102 = os.path.join(args.outdir, "out_gse102547_platform_audit.csv")
        audit_df.to_csv(out_102, index=False)
        print("\n--- GSE102547 (GPL21572) Plasma Platform Probe-Coverage Audit ---")
        print(audit_df.to_string(index=False))
        print(f"Saved: {out_102}")
    else:
        print("[SKIP] Part B (GSE102547): provide --gse102547-gpl (or --download).")


if __name__ == "__main__":
    main()