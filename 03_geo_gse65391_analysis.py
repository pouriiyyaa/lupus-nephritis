#!/usr/bin/env python3
"""
03_geo_gse65391_analysis.py
===========================
Comprehensive transcriptomic analysis of GEO dataset GSE65391 (Platform
GPL10558 — Illumina HumanHT-12 V4.0 Expression BeadChip; longitudinal
whole-blood SLE cohort, ~924 profiles).

Target probes & genes:
    - LINC00261 : ILMN_3268403
    - WNT1      : ILMN_1814443
    - LINC00899 : audited for presence/absence on GPL10558
    - WSPAR     : audited (aliases: WSPAR, lncTCF7, WNT5A-AS1)

Analyses performed:
    1. Series matrix parsing & metadata stratification (LN vs. Non-renal SLE vs. Healthy)
    2. Primary unblocked comparison across all profiles (Log2FC, MWU, Welch t, BH-FDR)
    3. Longitudinal-aware sensitivity analyses:
       (a) Baseline / first visit per unique subject
       (b) Per-subject mean expression across repeated visits
    4. Optional GPL10558 annotation audit for missing lncRNA targets
    5. 300-DPI two-panel comparison figure (fig_gse65391_comparison.png)

Outputs:
    - out_gse65391_summary.csv            : Unblocked vs. baseline vs. subject-mean stats
    - out_gse65391_metadata_audit.csv     : Parsed sample metadata & group assignments
    - out_gse65391_annotation_audit.csv   : GPL10558 probe coverage check for all 4 targets
    - fig_gse65391_comparison.png         : 300-DPI two-panel boxplot + stripplot

Usage (offline, local series matrix):
    python 03_geo_gse65391_analysis.py --input data/GSE65391_series_matrix.txt.gz --outdir results/step03_gse65391

Usage (with optional GPL10558 annotation table):
    python 03_geo_gse65391_analysis.py --input data/GSE65391_series_matrix.txt.gz --gpl data/GPL10558.annot.gz --outdir results/step03_gse65391

Usage (auto-download from NCBI GEO FTP):
    python 03_geo_gse65391_analysis.py --download --outdir results/step03_gse65391
"""

from __future__ import annotations

import argparse
import gzip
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

GSE65391_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65391/matrix/"
    "GSE65391_series_matrix.txt.gz"
)

TARGET_PROBES: Dict[str, str] = {
    "WNT1": "ILMN_1814443",
    "LINC00261": "ILMN_3268403",
}

AUDIT_GENES: Dict[str, List[str]] = {
    "WNT1": ["WNT1"],
    "LINC00261": ["LINC00261"],
    "LINC00899": ["LINC00899"],
    "WSPAR": ["WSPAR", "LNCTCF7", "WNT5A-AS1"],
}


# ---------------------------------------------------------------------------
# Download & Parsing Utilities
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


def download_file(dest_path: str, url: str = GSE65391_URL, timeout: int = 180) -> str:
    """Download GSE65391 series matrix from NCBI GEO FTP with integrity-checked caching."""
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
    if tmp_path.lower().endswith(".gz") or dest_path.lower().endswith(".gz"):
        if not _is_valid_gzip(tmp_path):
            os.remove(tmp_path)
            raise EOFError("Downloaded file is corrupted or incomplete (invalid gzip stream).")
    os.replace(tmp_path, dest_path)
    print(f"[INFO] Download completed: {dest_path} ({os.path.getsize(dest_path):,} bytes)")
    return dest_path


def _open_text(filepath: str):
    if filepath.lower().endswith(".gz"):
        return gzip.open(filepath, "rt", encoding="utf-8", errors="replace")
    return open(filepath, "r", encoding="utf-8", errors="replace")


def _split_geo_line(line: str) -> List[str]:
    parts = line.rstrip("\r\n").split("\t")
    return [p.strip().strip('"') for p in parts]


def parse_series_matrix(filepath: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Parse a GEO series matrix file (.txt or .txt.gz).
    Returns:
        expr_df : DataFrame (rows = Probe ID, cols = GSM sample IDs)
        meta_df : DataFrame (rows = GSM sample IDs, cols = parsed metadata fields)
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Series matrix file not found: {filepath}")

    sample_ids: List[str] = []
    titles: List[str] = []
    char_rows: List[List[str]] = []
    data_start_line: Optional[int] = None

    with _open_text(filepath) as fh:
        for line_idx, line in enumerate(fh):
            if line.startswith("!Sample_geo_accession"):
                sample_ids = _split_geo_line(line)[1:]
            elif line.startswith("!Sample_title"):
                titles = _split_geo_line(line)[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append(_split_geo_line(line)[1:])
            elif line.startswith("!series_matrix_table_begin"):
                data_start_line = line_idx + 1
                break

    if data_start_line is None:
        raise ValueError("Could not find `!series_matrix_table_begin` in series matrix file.")

    # Build metadata table
    n_samples = len(sample_ids)
    meta_records: List[Dict[str, str]] = []
    for s_idx in range(n_samples):
        rec: Dict[str, str] = {
            "GSM": sample_ids[s_idx],
            "Title": titles[s_idx] if s_idx < len(titles) else "",
        }
        all_chars: List[str] = []
        for crow in char_rows:
            val = crow[s_idx] if s_idx < len(crow) else ""
            if val:
                all_chars.append(val)
                if ":" in val:
                    k, v = val.split(":", 1)
                    key = re.sub(r"\s+", "_", k.strip().lower())
                    rec[key] = v.strip()
        rec["raw_characteristics"] = " | ".join(all_chars)
        meta_records.append(rec)

    meta_df = pd.DataFrame(meta_records)

    # Read expression matrix
    expr_df = pd.read_csv(
        filepath,
        sep="\t",
        skiprows=data_start_line,
        comment="!",
        index_col=0,
        low_memory=False,
    )
    expr_df.index = expr_df.index.astype(str).str.strip().str.strip('"')
    expr_df.columns = [str(c).strip().strip('"') for c in expr_df.columns]
    expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    expr_df = expr_df.dropna(how="all")

    # Align metadata and expression columns
    common_cols = [c for c in meta_df["GSM"] if c in expr_df.columns]
    meta_df = meta_df[meta_df["GSM"].isin(common_cols)].set_index("GSM").loc[common_cols].reset_index()
    expr_df = expr_df[common_cols]

    return expr_df, meta_df


def ensure_log2_scale(expr_df: pd.DataFrame) -> Tuple[pd.DataFrame, str]:
    """Detect whether matrix is already log2-transformed; apply log2(x+1) only if raw."""
    vals = expr_df.to_numpy(dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return expr_df, "empty"

    q99 = float(np.percentile(vals, 99))
    vmax = float(np.max(vals))
    vmin = float(np.min(vals))

    if vmax <= 25.0 and q99 <= 20.0:
        return expr_df, f"already_log2 (min={vmin:.2f}, q99={q99:.2f}, max={vmax:.2f})"

    shifted = expr_df.copy()
    if vmin < 0:
        shifted = shifted - vmin
    shifted = np.log2(shifted + 1.0)
    return shifted, f"log2_transformed (raw min={vmin:.2f}, q99={q99:.2f}, max={vmax:.2f})"


# ---------------------------------------------------------------------------
# Metadata Stratification (LN vs. Non-renal SLE vs. Healthy)
# ---------------------------------------------------------------------------
def _extract_subject_id(row: pd.Series) -> str:
    """Extract unique patient/donor identifier from GEO characteristics."""
    for key in ("subject_id", "patient_id", "patient", "individual", "donor_id", "subject"):
        if key in row and str(row[key]).strip():
            return str(row[key]).strip()
    m = re.search(r"(?:sle|hd|ctrl|healthy|patient)[_\-\s]*([A-Za-z0-9]+)", str(row["Title"]), re.I)
    return m.group(0) if m else str(row["GSM"])


def _extract_visit_num(row: pd.Series) -> float:
    """Extract longitudinal visit number for baseline/first-visit sorting."""
    for key in ("visit", "visit_number", "timepoint", "time_point", "visit_no"):
        if key in row and str(row[key]).strip():
            m = re.search(r"(\d+(?:\.\d+)?)", str(row[key]))
            if m:
                return float(m.group(1))
    m = re.search(r"(?:v|visit)[_\-\s]*(\d+)", str(row["Title"]), re.I)
    return float(m.group(1)) if m else 1.0


def classify_groups(meta_df: pd.DataFrame) -> pd.DataFrame:
    """
    Assign each sample to one of: 'LN', 'Non-renal_SLE', 'Healthy', or 'Unknown'.
    Handles standard GSE65391 field names (`disease_state`, `nephritis`, `sledai_nephritis`, etc.).
    """
    out = meta_df.copy()
    groups: List[str] = []

    for _, row in out.iterrows():
        raw_low = str(row.get("raw_characteristics", "")).lower()
        title_low = str(row.get("Title", "")).lower()
        combined = f"{raw_low} | {title_low}"

        # Identify Healthy Controls first
        disease_val = str(row.get("disease_state", row.get("disease_status", row.get("disease", "")))).lower()
        if any(tok in disease_val for tok in ("healthy", "control", "normal")) or re.search(
            r"\b(healthy|control)\b", title_low
        ):
            groups.append("Healthy")
            continue

        # Identify LN vs Non-renal SLE
        ln_val = ""
        for k in ("nephritis", "lupus_nephritis", "renal", "ln_status", "renal_involvement", "ln"):
            if k in row and str(row[k]).strip():
                ln_val = str(row[k]).strip().lower()
                break

        if ln_val in {"yes", "1", "true", "positive", "ln", "active", "present"} or (
            "nephritis: yes" in combined or "nephritis: 1" in combined or re.search(r"\bln\b", ln_val)
        ):
            groups.append("LN")
        elif ln_val in {"no", "0", "false", "negative", "none", "non-renal", "absent"} or (
            "nephritis: no" in combined or "nephritis: 0" in combined
        ):
            groups.append("Non-renal_SLE")
        elif "sle" in disease_val or "lupus" in combined:
            groups.append("Non-renal_SLE")
        else:
            groups.append("Unknown")

    out["Group"] = groups
    out["Subject_ID"] = out.apply(_extract_subject_id, axis=1)
    out["Visit_Num"] = out.apply(_extract_visit_num, axis=1)
    return out


# ---------------------------------------------------------------------------
# Statistical Analysis Helpers
# ---------------------------------------------------------------------------
def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    """Exact Benjamini-Hochberg FDR adjustment preserving NaN positions."""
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


def run_ln_vs_nonrenal(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    mode_label: str,
) -> pd.DataFrame:
    """
    Compare LN vs. Non-renal SLE across ALL probes in `expr_df` to compute
    exact genome-wide BH-FDR, then return rows for target probes.
    """
    ln_ids = meta_df.loc[meta_df["Group"] == "LN", "GSM"].tolist()
    nr_ids = meta_df.loc[meta_df["Group"] == "Non-renal_SLE", "GSM"].tolist()

    if len(ln_ids) == 0 or len(nr_ids) == 0:
        raise ValueError(
            f"[{mode_label}] Insufficient group samples: n_LN={len(ln_ids)}, n_NonRenal={len(nr_ids)}. "
            "Check metadata parsing (`out_gse65391_metadata_audit.csv`)."
        )

    mat_ln = expr_df[ln_ids].to_numpy(dtype=float)
    mat_nr = expr_df[nr_ids].to_numpy(dtype=float)

    # Vectorized Welch's t-test across all probes for array-wide BH-FDR
    t_stat, t_pvals = stats.ttest_ind(mat_ln, mat_nr, axis=1, equal_var=False, nan_policy="omit")
    fdr_welch = benjamini_hochberg(np.asarray(t_pvals, dtype=float))

    idx_map = {pid: i for i, pid in enumerate(expr_df.index)}
    rows = []
    for gene, probe in TARGET_PROBES.items():
        if probe not in idx_map:
            rows.append({
                "Analysis_Mode": mode_label,
                "Gene": gene,
                "Probe_ID": probe,
                "Status": "Probe missing from matrix",
                "n_LN": len(ln_ids),
                "n_NonRenal_SLE": len(nr_ids),
                "Mean_LN": np.nan,
                "Mean_NonRenal_SLE": np.nan,
                "Log2FC": np.nan,
                "MWU_P": np.nan,
                "Welch_t_P": np.nan,
                "Array_Wide_BH_FDR_Welch": np.nan,
            })
            continue

        row_i = idx_map[probe]
        v_ln = mat_ln[row_i, :]
        v_nr = mat_nr[row_i, :]
        v_ln = v_ln[np.isfinite(v_ln)]
        v_nr = v_nr[np.isfinite(v_nr)]

        _, p_mwu = stats.mannwhitneyu(v_ln, v_nr, alternative="two-sided")
        rows.append({
            "Analysis_Mode": mode_label,
            "Gene": gene,
            "Probe_ID": probe,
            "Status": "Evaluated",
            "n_LN": len(v_ln),
            "n_NonRenal_SLE": len(v_nr),
            "Mean_LN": float(np.mean(v_ln)),
            "Mean_NonRenal_SLE": float(np.mean(v_nr)),
            "Log2FC": float(np.mean(v_ln) - np.mean(v_nr)),
            "MWU_P": float(p_mwu),
            "Welch_t_P": float(t_pvals[row_i]),
            "Array_Wide_BH_FDR_Welch": float(fdr_welch[row_i]),
        })

    return pd.DataFrame(rows)


def collapse_by_subject(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    strategy: str = "baseline",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Collapse repeated longitudinal visits per unique Subject_ID.
      strategy='baseline': retain the earliest visit per subject.
      strategy='mean'    : average expression across all visits per subject.
    """
    sle_meta = meta_df[meta_df["Group"].isin(["LN", "Non-renal_SLE"])].copy()
    if strategy == "baseline":
        sle_meta = sle_meta.sort_values(["Subject_ID", "Visit_Num", "GSM"])
        dedup_meta = sle_meta.groupby("Subject_ID", as_index=False).first()
        dedup_expr = expr_df[dedup_meta["GSM"].tolist()].copy()
        return dedup_expr, dedup_meta

    if strategy == "mean":
        # If a subject ever had LN in any visit, label as LN; otherwise Non-renal_SLE
        subj_groups = (
            sle_meta.groupby("Subject_ID")["Group"]
            .apply(lambda s: "LN" if "LN" in set(s) else "Non-renal_SLE")
        )
        mean_cols: Dict[str, pd.Series] = {}
        meta_rows = []
        for sid, gdf in sle_meta.groupby("Subject_ID"):
            gsm_list = gdf["GSM"].tolist()
            mean_cols[f"SUBJ_{sid}"] = expr_df[gsm_list].mean(axis=1)
            meta_rows.append({
                "GSM": f"SUBJ_{sid}",
                "Subject_ID": sid,
                "Group": subj_groups[sid],
                "n_Visits_Averaged": len(gsm_list),
            })
        return pd.DataFrame(mean_cols, index=expr_df.index), pd.DataFrame(meta_rows)

    raise ValueError(f"Unknown collapse strategy: {strategy}")


# ---------------------------------------------------------------------------
# GPL10558 Annotation Audit
# ---------------------------------------------------------------------------
def audit_gpl_annotations(gpl_path: Optional[str]) -> pd.DataFrame:
    """Check GPL10558 annotation file (if supplied) for all 4 target genes."""
    if gpl_path is None or not os.path.exists(gpl_path):
        return pd.DataFrame([
            {
                "Target_Gene": g,
                "Queried_Aliases": "; ".join(aliases),
                "GPL_File_Provided": False,
                "Probes_Matched": pd.NA,
                "Matched_Probe_IDs": "GPL file not provided",
                "Status": "Skipped (pass --gpl to verify)",
            }
            for g, aliases in AUDIT_GENES.items()
        ])

    df_annot = pd.read_csv(gpl_path, sep="\t", comment="#", low_memory=False, dtype=str)
    id_col = df_annot.columns[0]
    searchable = df_annot.fillna("").agg(" | ".join, axis=1).str.upper()

    rows = []
    for g, aliases in AUDIT_GENES.items():
        pat = r"\b(?:" + "|".join(re.escape(a.upper()) for a in aliases) + r")\b"
        hits = df_annot[searchable.str.contains(pat, regex=True, na=False)]
        probe_ids = hits[id_col].tolist()[:10]
        rows.append({
            "Target_Gene": g,
            "Queried_Aliases": "; ".join(aliases),
            "GPL_File_Provided": True,
            "Probes_Matched": len(hits),
            "Matched_Probe_IDs": "; ".join(probe_ids) if probe_ids else "None",
            "Status": "Present" if len(hits) > 0 else "Not Annotated / Absent on GPL10558",
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Visualization (300 DPI Two-Panel Boxplot + Stripplot)
# ---------------------------------------------------------------------------
def plot_gse65391_panels(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    unblocked_df: pd.DataFrame,
    out_path: str,
) -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.edgecolor"] = "#1A1A1A"
    plt.rcParams["axes.linewidth"] = 0.85

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.5), dpi=300)
    fig.patch.set_facecolor("white")
    rng = np.random.default_rng(42)

    ln_ids = meta_df.loc[meta_df["Group"] == "LN", "GSM"].tolist()
    nr_ids = meta_df.loc[meta_df["Group"] == "Non-renal_SLE", "GSM"].tolist()
    colors = ["#C0392B", "#2E86AB"]

    for ax, (gene, probe) in zip(axes, TARGET_PROBES.items()):
        if probe not in expr_df.index:
            ax.text(0.5, 0.5, f"{gene} ({probe}) not found", ha="center", va="center")
            continue

        v_ln = expr_df.loc[probe, ln_ids].dropna().to_numpy(dtype=float)
        v_nr = expr_df.loc[probe, nr_ids].dropna().to_numpy(dtype=float)

        bp = ax.boxplot(
            [v_ln, v_nr],
            positions=[0, 1],
            widths=0.48,
            patch_artist=True,
            showfliers=False,
            medianprops=dict(color="#111827", linewidth=1.4),
            whiskerprops=dict(color="#111827", linewidth=0.9),
            capprops=dict(color="#111827", linewidth=0.9),
        )
        for patch, c in zip(bp["boxes"], colors):
            patch.set_facecolor(c)
            patch.set_alpha(0.82)
            patch.set_edgecolor("#111827")

        for x_i, vals in [(0, v_ln), (1, v_nr)]:
            jitter = rng.uniform(-0.16, 0.16, size=len(vals))
            ax.scatter(np.full_like(vals, x_i) + jitter, vals, s=7, color="#1F2937", alpha=0.25, zorder=3)

        row_stat = unblocked_df[unblocked_df["Gene"] == gene].iloc[0]
        p_txt = f"P = {row_stat['MWU_P']:.4f}" + (" *" if row_stat["MWU_P"] < 0.05 else " ns")
        fc_txt = f"Log2FC = {row_stat['Log2FC']:.4f}"
        ax.text(
            0.5, 0.94, f"{p_txt}\n{fc_txt}",
            transform=ax.transAxes, ha="center", va="top",
            fontsize=8.3, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#6B7280", alpha=0.92),
        )

        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"LN\n(n={len(v_ln)})", f"Non-renal SLE\n(n={len(v_nr)})"], fontsize=9.0, fontweight="bold")
        ax.set_ylabel("Log2 Expression Intensity", fontsize=9.0, fontweight="bold")
        ax.set_title(f"{gene}\nProbe: {probe}", fontsize=10.0, fontweight="bold", color="#0F243E", pad=8)
        ax.grid(axis="y", linestyle=":", alpha=0.45, color="#94A3B8")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle(
        "GSE65391 (GPL10558): Whole-Blood Target Expression in LN vs. Non-renal SLE",
        fontsize=11.0, fontweight="bold", color="#0F243E", y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    plt.savefig(out_path, dpi=300)
    plt.close()


# ---------------------------------------------------------------------------
# Main CLI Entry Point
# ---------------------------------------------------------------------------
def main() -> None:
    script_dir = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(
        description="Analyze GSE65391 (GPL10558) LN vs. Non-renal SLE with longitudinal sensitivity checks."
    )
    parser.add_argument("--input", default=None, help="Local path to GSE65391_series_matrix.txt[.gz].")
    parser.add_argument("--gpl", default=None, help="Optional local path to GPL10558 annotation table.")
    parser.add_argument("--download", action="store_true", help="Auto-download GSE65391 from NCBI GEO FTP.")
    parser.add_argument(
        "--cache-path",
        default=os.path.join(script_dir, "data", "GSE65391_series_matrix.txt.gz"),
        help="Cache path for --download.",
    )
    parser.add_argument(
        "--outdir",
        default=os.path.join(script_dir, "results", "step03_gse65391"),
        help="Output directory.",
    )
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    if args.input is not None:
        matrix_path = args.input
    elif args.download:
        matrix_path = download_file(args.cache_path)
    elif os.path.exists(args.cache_path):
        if args.cache_path.lower().endswith(".gz") and not _is_valid_gzip(args.cache_path):
            print(
                f"[WARN] Cached file appears truncated/corrupted; re-downloading: {args.cache_path}",
                file=sys.stderr,
            )
            matrix_path = download_file(args.cache_path)
        else:
            matrix_path = args.cache_path
    else:
        print("[ERROR] Provide either --input <GSE65391_series_matrix.txt.gz> or --download.", file=sys.stderr)
        sys.exit(1)

    print(f"[1/5] Parsing series matrix: {matrix_path}")
    expr_df, meta_df = parse_series_matrix(matrix_path)
    expr_df, scale_note = ensure_log2_scale(expr_df)
    print(f"      Probes: {expr_df.shape[0]:,} | Profiles: {expr_df.shape[1]:,} | Scale: {scale_note}")

    print("[2/5] Classifying sample groups & longitudinal subjects...")
    meta_df = classify_groups(meta_df)
    meta_csv = os.path.join(args.outdir, "out_gse65391_metadata_audit.csv")
    meta_df.to_csv(meta_csv, index=False)

    print("\n      Profile counts by group:")
    print(meta_df["Group"].value_counts().to_string())
    print("\n      Unique Subject_ID counts by group:")
    print(meta_df.groupby("Group")["Subject_ID"].nunique().to_string())

    print("\n[3/5] Running unblocked + longitudinal deduplicated comparisons...")
    res_unblocked = run_ln_vs_nonrenal(expr_df, meta_df, "All_Profiles_Unblocked")

    expr_base, meta_base = collapse_by_subject(expr_df, meta_df, strategy="baseline")
    res_baseline = run_ln_vs_nonrenal(expr_base, meta_base, "Subject_Baseline_FirstVisit")

    expr_mean, meta_mean = collapse_by_subject(expr_df, meta_df, strategy="mean")
    res_mean = run_ln_vs_nonrenal(expr_mean, meta_mean, "Subject_Mean_AcrossVisits")

    summary_df = pd.concat([res_unblocked, res_baseline, res_mean], ignore_index=True)
    sum_csv = os.path.join(args.outdir, "out_gse65391_summary.csv")
    summary_df.to_csv(sum_csv, index=False)

    print("\n--- GSE65391 LN vs. Non-renal SLE Summary (All Modes) ---")
    print(
        summary_df[[
            "Analysis_Mode", "Gene", "Probe_ID", "n_LN", "n_NonRenal_SLE",
            "Log2FC", "MWU_P", "Welch_t_P", "Array_Wide_BH_FDR_Welch",
        ]].to_string(index=False)
    )

    print("\n[4/5] Auditing GPL10558 annotations for target genes...")
    audit_df = audit_gpl_annotations(args.gpl)
    audit_csv = os.path.join(args.outdir, "out_gse65391_annotation_audit.csv")
    audit_df.to_csv(audit_csv, index=False)
    print(audit_df[["Target_Gene", "Probes_Matched", "Status"]].to_string(index=False))

    print("\n[5/5] Generating 300-DPI comparison figure...")
    fig_path = os.path.join(args.outdir, "fig_gse65391_comparison.png")
    plot_gse65391_panels(expr_df, meta_df, res_unblocked, fig_path)
    print(f"Done. Saved:\n  - {sum_csv}\n  - {meta_csv}\n  - {audit_csv}\n  - {fig_path}")


if __name__ == "__main__":
    main()