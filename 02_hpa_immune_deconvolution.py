#!/usr/bin/env python3
"""
02_hpa_immune_deconvolution.py
==============================
Reference immune-cell expression mapping across all 18 flow-sorted resting
human peripheral blood leukocyte subsets from the Human Protein Atlas (HPA)
v23.0 RNA immune-cell dataset (Ensembl v109 / GENCODE v43; file:
`rna_immune_cell.tsv` or `rna_immune_cell.tsv.zip`).

Methodological note:
    Despite the numbered pipeline filename (`02_hpa_immune_deconvolution.py`),
    this analysis performs *reference immune-cell expression mapping* of basal
    transcript levels (nTPM) across isolated healthy leukocyte subsets rather
    than mathematical bulk deconvolution (e.g., CIBERSORTx or MuSiC).
    All 18 sorted immune-cell populations are retained and displayed without
    selective omission or pooling; `total PBMC` (if present) is reported
    separately and excluded from sorted-subset ranking.

Target transcripts & queried aliases:
    - LINC00261 (Ensembl candidate: ENSG00000259974; guarded by symbol check)
    - LINC00899 (Ensembl candidates: ENSG00000231711, ENSG00000249859; guarded)
    - WSPAR     (alias: lncTCF7; Ensembl fallback disabled because
                 ENSG00000251201 maps to TMED7-TICAM2, not WSPAR)
    - WNT1      (Ensembl candidate: ENSG00000125084; guarded by symbol check)

Outputs:
    - out_hpa_v23_blood_deconvolution.csv : Per-target summary table
    - out_hpa_v23_all_subsets_matrix.csv  : Complete target x immune-subset nTPM matrix
    - fig_hpa_deconvolution.png           : 300-DPI two-panel heatmap + bar chart (all 18 subsets)

Usage (offline, local file):
    python 02_hpa_immune_deconvolution.py --input data/rna_immune_cell.tsv --outdir results/step02_hpa

Usage (auto-download from HPA):
    python 02_hpa_immune_deconvolution.py --download --outdir results/step02_hpa
"""

from __future__ import annotations

import argparse
import os
import re
import sys
import zipfile
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HPA_IMMUNE_URL = "https://www.proteinatlas.org/download/rna_immune_cell.tsv.zip"

# Target specification: verified symbols/aliases and guarded Ensembl candidates.
# Note: WNT5A-AS1 and ENSG00000251201 (which maps to TMED7-TICAM2 in HPA) are
# intentionally excluded from WSPAR to prevent erroneous cross-gene mapping.
TARGET_SPECS: List[Dict[str, object]] = [
    {
        "target": "LINC00261",
        "aliases": ["LINC00261"],
        "ensembl_candidates": ["ENSG00000259974"],
    },
    {
        "target": "LINC00899",
        "aliases": ["LINC00899"],
        "ensembl_candidates": ["ENSG00000231711", "ENSG00000249859"],
    },
    {
        "target": "WSPAR",
        "aliases": ["WSPAR", "lncTCF7"],
        "ensembl_candidates": [],  # ENSG00000251201 removed (maps to TMED7-TICAM2)
    },
    {
        "target": "WNT1",
        "aliases": ["WNT1"],
        "ensembl_candidates": ["ENSG00000125084"],
    },
]

# Canonical display ordering and lineage grouping for all 18 HPA sorted blood subsets.
SORTED_SUBSET_ORDER: List[Tuple[str, str]] = [
    # Granulocytes
    ("neutrophil", "Granulocytes"),
    ("eosinophil", "Granulocytes"),
    ("basophil", "Granulocytes"),
    # Monocytes
    ("classical monocyte", "Monocytes"),
    ("intermediate monocyte", "Monocytes"),
    ("non-classical monocyte", "Monocytes"),
    # Dendritic cells
    ("myeloid DC", "Dendritic cells"),
    ("plasmacytoid DC", "Dendritic cells"),
    # B cells
    ("naive B-cell", "B cells"),
    ("memory B-cell", "B cells"),
    # T cells
    ("naive CD4 T-cell", "T cells"),
    ("memory CD4 T-cell", "T cells"),
    ("T-reg", "T cells"),
    ("naive CD8 T-cell", "T cells"),
    ("memory CD8 T-cell", "T cells"),
    ("MAIT T-cell", "T cells"),
    ("gdT-cell", "T cells"),
    # NK cells
    ("NK-cell", "NK cells"),
]

LINEAGE_COLORS: Dict[str, str] = {
    "Granulocytes": "#7F8C8D",
    "Monocytes": "#C0392B",
    "Dendritic cells": "#D35400",
    "B cells": "#2E86AB",
    "T cells": "#1B6B7B",
    "NK cells": "#6C3483",
    "Other sorted": "#34495E",
}


# ---------------------------------------------------------------------------
# Download & File Loading Utilities
# ---------------------------------------------------------------------------
def download_hpa_dataset(dest_path: str, url: str = HPA_IMMUNE_URL, timeout: int = 120) -> str:
    """Download `rna_immune_cell.tsv.zip` from HPA with local caching."""
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 0:
        print(f"[INFO] Using cached HPA archive: {dest_path}")
        return dest_path

    try:
        import requests
    except ImportError as exc:
        raise ImportError(
            "The `requests` package is required for --download. Install it with `pip install requests`."
        ) from exc

    os.makedirs(os.path.dirname(os.path.abspath(dest_path)), exist_ok=True)
    print(f"[INFO] Downloading HPA immune-cell dataset from {url} ...")
    with requests.get(url, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        with open(dest_path, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 256):
                if chunk:
                    fh.write(chunk)
    print(f"[INFO] Download completed: {dest_path} ({os.path.getsize(dest_path):,} bytes)")
    return dest_path


def _find_col(columns: List[str], patterns: List[str]) -> Optional[str]:
    """Return the first column matching any case-insensitive regex pattern."""
    for pat in patterns:
        for col in columns:
            if re.search(pat, str(col).strip(), flags=re.IGNORECASE):
                return col
    return None


def load_hpa_table(filepath: str) -> Tuple[pd.DataFrame, str]:
    """
    Load HPA immune-cell gene expression data from `.tsv`, `.tsv.gz`, `.tsv.zip`,
    `.zip`, or `.csv`. Returns standardized DataFrame with columns:
        Ensembl_ID, Gene_Name, Immune_Cell, Expr_Value
    and the detected expression metric name (e.g., `nTPM`).
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Input HPA file not found: {filepath}")

    lower = filepath.lower()
    if lower.endswith(".zip"):
        with zipfile.ZipFile(filepath, "r") as zf:
            members = [m for m in zf.namelist() if m.lower().endswith((".tsv", ".txt", ".csv"))]
            if not members:
                raise ValueError(f"No .tsv/.txt/.csv file found inside zip archive: {filepath}")
            member = members[0]
            sep = "," if member.lower().endswith(".csv") else "\t"
            with zf.open(member) as fh:
                raw = pd.read_csv(fh, sep=sep, low_memory=False)
    elif lower.endswith(".csv"):
        raw = pd.read_csv(filepath, low_memory=False)
    else:
        raw = pd.read_csv(filepath, sep="\t", low_memory=False)

    cols = list(raw.columns)
    cols_lower = {str(c).strip().lower() for c in cols}
    if "hpa sample id" in cols_lower and "ntpm" not in cols_lower:
        raise ValueError(
            "This file appears to be sample metadata (`rna_immune_cell_samples.tsv`), "
            "not gene expression data. Please pass `rna_immune_cell.tsv` or `rna_immune_cell.tsv.zip`."
        )

    ens_col = _find_col(cols, [r"^gene$", r"ensembl", r"^ensg"])
    name_col = _find_col(cols, [r"^gene\s*name$", r"symbol", r"^hgnc"])
    cell_col = _find_col(cols, [r"immune\s*cell", r"cell\s*type", r"^cell$"])
    expr_col = _find_col(cols, [r"^ntpm$", r"^nx$", r"^ptpm$", r"^tpm$"])

    missing = [
        lbl for lbl, col in [
            ("Gene name / symbol", name_col),
            ("Immune cell", cell_col),
            ("Expression value (nTPM/NX/TPM)", expr_col),
        ]
        if col is None
    ]
    if missing:
        raise ValueError(f"Missing required column(s) {missing}. Detected columns: {cols}")

    metric_name = str(expr_col).strip()
    if metric_name.lower() != "ntpm":
        print(
            f"[WARNING] Exact `nTPM` column not found; using `{metric_name}` instead. "
            "Verify that your file corresponds to HPA v23.0."
        )

    out = pd.DataFrame({
        "Ensembl_ID": (
            raw[ens_col].astype(str).str.strip().str.replace(r"\.\d+$", "", regex=True)
            if ens_col is not None
            else ""
        ),
        "Gene_Name": raw[name_col].astype(str).str.strip(),
        "Immune_Cell": raw[cell_col].astype(str).str.strip(),
        "Expr_Value": pd.to_numeric(raw[expr_col], errors="coerce"),
    })
    out = out.dropna(subset=["Expr_Value"]).copy()
    return out, metric_name


def _is_total_pbmc(label: str) -> bool:
    """Detect aggregate PBMC label so it can be separated from the 18 sorted subsets."""
    norm = re.sub(r"[\s\-_]+", "", label.lower())
    return norm in {"totalpbmc", "pbmc", "totalpbmcs", "allpbmc"}


def _canonical_cell_key(label: str) -> str:
    return re.sub(r"[\s\-_]+", " ", label.strip().lower()).strip()


def _order_and_group_cells(unique_cells: List[str]) -> Tuple[List[Tuple[str, str]], Optional[str]]:
    """
    Order all sorted subsets using the canonical 18-subset HPA ordering while
    retaining any extra sorted populations. Separates `total PBMC` if present.
    """
    pbmc_label: Optional[str] = None
    sorted_lookup: Dict[str, str] = {}
    for cell in unique_cells:
        if _is_total_pbmc(cell):
            pbmc_label = cell
        else:
            sorted_lookup[_canonical_cell_key(cell)] = cell

    ordered: List[Tuple[str, str]] = []
    seen_keys = set()
    for canon_name, lineage in SORTED_SUBSET_ORDER:
        key = _canonical_cell_key(canon_name)
        if key in sorted_lookup:
            ordered.append((sorted_lookup[key], lineage))
            seen_keys.add(key)

    for key in sorted(sorted_lookup.keys()):
        if key not in seen_keys:
            ordered.append((sorted_lookup[key], "Other sorted"))

    return ordered, pbmc_label


# ---------------------------------------------------------------------------
# Target Querying & Summarization (With Strict Ensembl Fallback Guard)
# ---------------------------------------------------------------------------
def extract_target_mapping(
    df: pd.DataFrame,
    ordered_sorted: List[Tuple[str, str]],
    pbmc_label: Optional[str],
    metric_name: str,
    strict_ensembl: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Match each target gene by symbol/alias first, then by Ensembl ID ONLY if
    the matched Gene_Name is in the target's allowed alias list. Any mismatched
    Ensembl hit is rejected (or raises ValueError when `strict_ensembl=True`)
    so an unrelated gene is never labeled or plotted as the target transcript.
    """
    sorted_cell_names = [c for c, _ in ordered_sorted]
    df_name_upper = df["Gene_Name"].str.upper()
    df_ens_upper = df["Ensembl_ID"].str.upper()

    summary_rows: List[Dict[str, object]] = []
    matrix_rows: List[Dict[str, object]] = []

    for spec in TARGET_SPECS:
        target = str(spec["target"])
        aliases = [str(a) for a in spec["aliases"]]
        allowed_upper = {a.upper() for a in aliases}
        ens_cands = [str(e).upper() for e in spec["ensembl_candidates"]]

        # Step 1: exact symbol/alias match
        matched = df[df_name_upper.isin(allowed_upper)].copy()
        match_method = "symbol/alias"
        rejection_note: Optional[str] = None

        # Step 2: guarded fallback to Ensembl ID match
        if matched.empty and ens_cands:
            ens_hits = df[df_ens_upper.isin(ens_cands)].copy()
            if not ens_hits.empty:
                hit_names = sorted(ens_hits["Gene_Name"].unique().tolist())
                hit_ids = sorted([x for x in ens_hits["Ensembl_ID"].unique().tolist() if x])
                unexpected_names = [n for n in hit_names if n.upper() not in allowed_upper]
                if unexpected_names:
                    msg = (
                        f"[ERROR] Ensembl ID fallback mismatch for {target}: candidate "
                        f"{hit_ids} mapped to unexpected gene symbol(s) {unexpected_names} "
                        f"(allowed: {aliases}). Match rejected to prevent mislabeling."
                    )
                    if strict_ensembl:
                        raise ValueError(msg)
                    print(msg, file=sys.stderr)
                    rejection_note = (
                        f"Rejected Ensembl mismatch ({'; '.join(hit_names)} / {'; '.join(hit_ids)})"
                    )
                    matched = matched.iloc[0:0]
                else:
                    matched = ens_hits
                    match_method = "ensembl_id"

        if matched.empty:
            status_text = (
                rejection_note
                if rejection_note is not None
                else "Not profiled/indexed in HPA v23.0 blood dataset"
            )
            summary_rows.append({
                "Target_Gene": target,
                "Annotation_Status": status_text,
                "Match_Method": "Rejected" if rejection_note else "None",
                "Matched_Gene_Name": "NA",
                "Matched_Ensembl_ID": "NA",
                "n_Sorted_Subsets_Profiled": 0,
                "Dominant_Sorted_Subset": "NA",
                f"Dominant_{metric_name}": np.nan,
                "Second_Sorted_Subset": "NA",
                f"Second_{metric_name}": np.nan,
                f"Max_{metric_name}_Sorted": np.nan,
                f"Mean_{metric_name}_Sorted": np.nan,
                f"Median_{metric_name}_Sorted": np.nan,
                f"SD_{metric_name}_Sorted": np.nan,
                "NonZero_Expression_Subsets_Count": pd.NA,
                "Zero_Expression_Subsets_Count": pd.NA,
                "Zero_Expression_Subsets": "NA",
                f"Total_PBMC_{metric_name}": np.nan,
            })
            mat_row: Dict[str, object] = {
                "Target_Gene": target,
                "Annotation_Status": status_text,
                "Matched_Gene_Name": "NA",
                "Matched_Ensembl_ID": "NA",
            }
            for cell in sorted_cell_names:
                mat_row[cell] = np.nan
            if pbmc_label is not None:
                mat_row[pbmc_label] = np.nan
            matrix_rows.append(mat_row)
            continue

        matched_names = sorted(matched["Gene_Name"].unique().tolist())
        matched_ids = sorted([x for x in matched["Ensembl_ID"].unique().tolist() if x])

        if len(matched_ids) > 1:
            print(
                f"[WARNING] Multiple Ensembl IDs matched for {target}: "
                f"{list(zip(matched_names, matched_ids))}. Taking mean per immune cell; verify manually."
            )
        elif matched_ids and ens_cands and matched_ids[0].upper() not in ens_cands:
            print(
                f"[NOTE] {target} matched `{matched_names[0]}` ({matched_ids[0]}), which differs "
                f"from candidate list {ens_cands}. Verify Ensembl release mapping."
            )

        cell_expr = matched.groupby("Immune_Cell", as_index=True)["Expr_Value"].mean()

        # Rank strictly across sorted immune-cell subsets (excluding aggregate total PBMC)
        sorted_series = pd.Series(
            {cell: float(cell_expr[cell]) for cell in sorted_cell_names if cell in cell_expr.index},
            dtype=float,
        )
        ranked = sorted_series.sort_values(ascending=False)

        dom_cell = str(ranked.index[0]) if len(ranked) >= 1 else "NA"
        dom_val = float(ranked.iloc[0]) if len(ranked) >= 1 else np.nan
        sec_cell = str(ranked.index[1]) if len(ranked) >= 2 else "NA"
        sec_val = float(ranked.iloc[1]) if len(ranked) >= 2 else np.nan
        if pd.notna(sec_val) and sec_val == 0.0:
            sec_cell = "None (all others 0.0)"

        nonzero_count = int((sorted_series > 0.0).sum())
        zero_cells = [str(c) for c in sorted_cell_names if c in cell_expr.index and float(cell_expr[c]) == 0.0]
        pbmc_val = float(cell_expr[pbmc_label]) if (pbmc_label is not None and pbmc_label in cell_expr.index) else np.nan

        summary_rows.append({
            "Target_Gene": target,
            "Annotation_Status": "Profiled in HPA v23.0 blood dataset",
            "Match_Method": match_method,
            "Matched_Gene_Name": "; ".join(matched_names),
            "Matched_Ensembl_ID": "; ".join(matched_ids) if matched_ids else "NA",
            "n_Sorted_Subsets_Profiled": int(len(sorted_series)),
            "Dominant_Sorted_Subset": dom_cell,
            f"Dominant_{metric_name}": round(dom_val, 4) if pd.notna(dom_val) else np.nan,
            "Second_Sorted_Subset": sec_cell,
            f"Second_{metric_name}": round(sec_val, 4) if pd.notna(sec_val) else np.nan,
            f"Max_{metric_name}_Sorted": round(float(ranked.max()), 4) if len(ranked) else np.nan,
            f"Mean_{metric_name}_Sorted": round(float(sorted_series.mean()), 4) if len(sorted_series) else np.nan,
            f"Median_{metric_name}_Sorted": round(float(sorted_series.median()), 4) if len(sorted_series) else np.nan,
            f"SD_{metric_name}_Sorted": round(float(sorted_series.std(ddof=1)), 4) if len(sorted_series) > 1 else np.nan,
            "NonZero_Expression_Subsets_Count": nonzero_count,
            "Zero_Expression_Subsets_Count": len(zero_cells),
            "Zero_Expression_Subsets": "; ".join(zero_cells) if zero_cells else "None",
            f"Total_PBMC_{metric_name}": round(pbmc_val, 4) if pd.notna(pbmc_val) else np.nan,
        })

        mat_row = {
            "Target_Gene": target,
            "Annotation_Status": "Profiled in HPA v23.0 blood dataset",
            "Matched_Gene_Name": "; ".join(matched_names),
            "Matched_Ensembl_ID": "; ".join(matched_ids) if matched_ids else "NA",
        }
        for cell in sorted_cell_names:
            mat_row[cell] = float(cell_expr[cell]) if cell in cell_expr.index else np.nan
        if pbmc_label is not None:
            mat_row[pbmc_label] = pbmc_val
        matrix_rows.append(mat_row)

    summary_df = pd.DataFrame(summary_rows)
    for col in ("NonZero_Expression_Subsets_Count", "Zero_Expression_Subsets_Count"):
        summary_df[col] = summary_df[col].astype("Int64")

    return summary_df, pd.DataFrame(matrix_rows)


# ---------------------------------------------------------------------------
# Visualization (All 18 Flow-Sorted Immune-Cell Subsets, 300 DPI)
# ---------------------------------------------------------------------------
def plot_hpa_expression(
    matrix_df: pd.DataFrame,
    ordered_sorted: List[Tuple[str, str]],
    pbmc_label: Optional[str],
    metric_name: str,
    out_path: str,
) -> None:
    """
    Generate a 300-DPI two-panel figure displaying ALL flow-sorted subsets
    (standard HPA v23.0: 18 subsets) plus `total PBMC` separated if present:
      a) Annotated heatmap across all 4 targets (missing/rejected rows in grey)
      b) Grouped bar profile of all validly profiled targets across every subset
    """
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
    plt.rcParams["axes.edgecolor"] = "#1A1A1A"
    plt.rcParams["axes.linewidth"] = 0.85

    sorted_cells = [c for c, _ in ordered_sorted]
    lineages = [lin for _, lin in ordered_sorted]
    display_cols = list(sorted_cells)
    if pbmc_label is not None and pbmc_label in matrix_df.columns:
        display_cols.append(pbmc_label)

    genes = matrix_df["Target_Gene"].tolist()
    val_mat = matrix_df[display_cols].to_numpy(dtype=float)

    masked = np.ma.masked_invalid(val_mat)
    cmap = plt.cm.YlOrRd.copy()
    cmap.set_bad(color="#E5E7EB")

    vmax = float(np.nanmax(val_mat)) if not np.all(np.isnan(val_mat)) else 1.0
    vmax = max(vmax, 1.0)

    fig, (ax_hm, ax_bar) = plt.subplots(
        2, 1, figsize=(12.2, 7.6), dpi=300, gridspec_kw={"height_ratios": [1.0, 1.55]}
    )
    fig.patch.set_facecolor("white")

    # --- Panel a: Complete Heatmap ---
    im = ax_hm.imshow(masked, aspect="auto", cmap=cmap, vmin=0.0, vmax=vmax)

    if pbmc_label is not None and pbmc_label in display_cols:
        ax_hm.axvline(len(sorted_cells) - 0.5, color="#0F243E", linestyle="--", linewidth=1.3)

    for r_idx in range(val_mat.shape[0]):
        status = str(matrix_df.iloc[r_idx]["Annotation_Status"])
        if status != "Profiled in HPA v23.0 blood dataset":
            ax_hm.text(
                (val_mat.shape[1] - 1) / 2.0,
                r_idx,
                status,
                ha="center",
                va="center",
                fontsize=7.6,
                style="italic",
                color="#374151",
            )
            continue
        for c_idx in range(val_mat.shape[1]):
            v = val_mat[r_idx, c_idx]
            if np.isnan(v):
                txt, tcol = "NA", "#6B7280"
            else:
                txt = "0" if v == 0 else f"{v:.1f}"
                tcol = "white" if v > 0.62 * vmax else "#111827"
            ax_hm.text(
                c_idx,
                r_idx,
                txt,
                ha="center",
                va="center",
                fontsize=6.8,
                color=tcol,
                fontweight="bold" if (not np.isnan(v) and v >= 2.0) else "normal",
            )

    ax_hm.set_yticks(np.arange(len(genes)))
    ax_hm.set_yticklabels(genes, fontsize=9.0, fontweight="bold", style="italic")
    ax_hm.set_xticks(np.arange(len(display_cols)))
    ax_hm.set_xticklabels(display_cols, rotation=38, ha="right", fontsize=7.6)
    ax_hm.set_title(
        f"a   HPA v23.0 Reference Blood Immune-Cell Expression ({metric_name}; All {len(sorted_cells)} Sorted Subsets)",
        loc="left",
        fontsize=10.2,
        fontweight="bold",
        color="#0F243E",
        pad=10,
    )

    cbar = fig.colorbar(im, ax=ax_hm, fraction=0.02, pad=0.015)
    cbar.set_label(metric_name, fontsize=8.2, fontweight="bold")
    cbar.ax.tick_params(labelsize=7.5)

    # --- Panel b: Grouped Bar Plot Across All Sorted Subsets (Validly Profiled Targets) ---
    profiled_df = matrix_df[matrix_df["Annotation_Status"] == "Profiled in HPA v23.0 blood dataset"].copy()
    x = np.arange(len(sorted_cells))
    n_prof = len(profiled_df)

    if n_prof == 0:
        ax_bar.text(
            0.5, 0.5, "No target genes validly profiled in this HPA file.",
            ha="center", va="center", transform=ax_bar.transAxes, fontsize=10, color="#6B7280",
        )
    else:
        bar_w = 0.58 if n_prof == 1 else (0.78 / n_prof)
        palette = ["#1B6B7B", "#C0392B", "#0F243E", "#8E44AD"]
        label_min = 0.0 if n_prof == 1 else 0.3

        for g_idx, (_, row) in enumerate(profiled_df.iterrows()):
            vals = [float(row[c]) if pd.notna(row[c]) else 0.0 for c in sorted_cells]
            offs = (g_idx - (n_prof - 1) / 2.0) * bar_w
            bars = ax_bar.bar(
                x + offs,
                vals,
                width=bar_w * 0.92,
                color=palette[g_idx % len(palette)],
                edgecolor="#1A1A1A",
                linewidth=0.45,
                label=str(row["Target_Gene"]),
                zorder=3,
            )
            for rect, v in zip(bars, vals):
                if v > label_min:
                    ax_bar.text(
                        rect.get_x() + rect.get_width() / 2.0,
                        v + 0.02 * vmax,
                        f"{v:.1f}",
                        ha="center",
                        va="bottom",
                        fontsize=6.6 if n_prof == 1 else 6.2,
                        fontweight="bold",
                    )

        leg = ax_bar.legend(
            title="Profiled target genes",
            loc="upper right",
            fontsize=7.8,
            title_fontsize=7.8,
            frameon=True,
            ncol=min(4, n_prof),
        )
        for text in leg.get_texts():
            text.set_fontstyle("italic")

    start_idx = 0
    block_idx = 0
    for idx in range(1, len(lineages) + 1):
        if idx == len(lineages) or lineages[idx] != lineages[start_idx]:
            lin_col = LINEAGE_COLORS.get(lineages[start_idx], "#CBD5E1")
            if (block_idx % 2) == 0:
                ax_bar.axvspan(start_idx - 0.5, idx - 0.5, color=lin_col, alpha=0.07, zorder=1)
            ax_bar.text(
                (start_idx + idx - 1) / 2.0,
                vmax * 1.13,
                lineages[start_idx],
                ha="center",
                va="bottom",
                fontsize=6.9,
                fontweight="bold",
                color=lin_col,
            )
            if idx < len(lineages):
                ax_bar.axvline(idx - 0.5, color="#CBD5E1", linestyle=":", linewidth=0.8, zorder=2)
            start_idx = idx
            block_idx += 1

    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels(sorted_cells, rotation=38, ha="right", fontsize=7.8)
    ax_bar.set_ylabel(f"Consensus {metric_name}", fontsize=8.8, fontweight="bold")
    ax_bar.set_ylim(0, vmax * 1.24)
    ax_bar.grid(axis="y", linestyle=":", alpha=0.45, color="#94A3B8", zorder=0)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.set_title(
        f"b   Lineage-Stratified Resting {metric_name} Across All {len(sorted_cells)} Flow-Sorted Populations",
        loc="left",
        fontsize=10.2,
        fontweight="bold",
        color="#0F243E",
        pad=14,
    )

    plt.tight_layout(pad=1.6)
    plt.savefig(out_path, dpi=300)
    plt.close()


# ---------------------------------------------------------------------------
# Main CLI Entry Point
# ---------------------------------------------------------------------------
def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Map basal resting immune-cell expression (nTPM) of LINC00261, LINC00899, "
            "WSPAR (alias lncTCF7), and WNT1 across all 18 HPA v23.0 sorted blood subsets."
        )
    )
    parser.add_argument(
        "--input",
        default=None,
        help="Path to local `rna_immune_cell.tsv`, `.tsv.zip`, `.tsv.gz`, or `.csv` file.",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Automatically download `rna_immune_cell.tsv.zip` from proteinatlas.org if --input is omitted.",
    )
    parser.add_argument(
        "--cache-path",
        default="data/rna_immune_cell.tsv.zip",
        help="Local cache path for --download (default: data/rna_immune_cell.tsv.zip).",
    )
    parser.add_argument(
        "--strict-ensembl",
        action="store_true",
        help="Abort with an error if any Ensembl ID fallback maps to an unexpected gene symbol.",
    )
    parser.add_argument(
        "--outdir",
        default="results/step02_hpa",
        help="Output directory for CSV tables and 300-DPI figure (default: results/step02_hpa).",
    )
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    if args.input is not None:
        hpa_path = args.input
    elif args.download:
        hpa_path = download_hpa_dataset(args.cache_path)
    elif os.path.exists(args.cache_path):
        print(f"[INFO] Found cached HPA file: {args.cache_path}")
        hpa_path = args.cache_path
    else:
        print(
            "[ERROR] Provide either --input <path/to/rna_immune_cell.tsv[.zip]> or --download.",
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"[1/4] Loading HPA immune-cell dataset: {hpa_path}")
    hpa_df, metric_name = load_hpa_table(hpa_path)
    unique_genes = hpa_df["Gene_Name"].nunique()
    unique_cells = sorted(hpa_df["Immune_Cell"].unique().tolist())
    ordered_sorted, pbmc_label = _order_and_group_cells(unique_cells)
    print(
        f"      Loaded {len(hpa_df):,} rows | {unique_genes:,} unique gene symbols | "
        f"{len(ordered_sorted)} sorted immune subsets"
        + (f" + aggregate `{pbmc_label}`" if pbmc_label else "")
        + f" | metric: `{metric_name}`"
    )
    if len(ordered_sorted) != 18:
        print(f"[NOTE] Expected 18 sorted blood subsets in HPA v23.0; detected {len(ordered_sorted)}.")

    print("[2/4] Querying target genes & Ensembl IDs across all sorted subsets...")
    summary_df, matrix_df = extract_target_mapping(
        hpa_df,
        ordered_sorted,
        pbmc_label,
        metric_name,
        strict_ensembl=args.strict_ensembl,
    )

    sum_csv = os.path.join(args.outdir, "out_hpa_v23_blood_deconvolution.csv")
    mat_csv = os.path.join(args.outdir, "out_hpa_v23_all_subsets_matrix.csv")
    summary_df.to_csv(sum_csv, index=False)
    matrix_df.to_csv(mat_csv, index=False)

    print("\n--- HPA v23.0 Reference Blood Immune-Cell Expression Summary ---")
    display_cols = [
        "Target_Gene",
        "Annotation_Status",
        "Matched_Ensembl_ID",
        "Dominant_Sorted_Subset",
        f"Dominant_{metric_name}",
        "Second_Sorted_Subset",
        f"Second_{metric_name}",
        "NonZero_Expression_Subsets_Count",
        "Zero_Expression_Subsets_Count",
    ]
    print(summary_df[display_cols].to_string(index=False))

    print("\n[3/4] Printing full target x subset matrix (all sorted subsets):")
    mat_print_cols = ["Target_Gene"] + [c for c, _ in ordered_sorted] + ([pbmc_label] if pbmc_label else [])
    print(matrix_df[mat_print_cols].to_string(index=False))

    print("\n[4/4] Generating 300-DPI publication figure...")
    fig_path = os.path.join(args.outdir, "fig_hpa_deconvolution.png")
    plot_hpa_expression(matrix_df, ordered_sorted, pbmc_label, metric_name, fig_path)
    print(f"Done. Saved:\n  - {sum_csv}\n  - {mat_csv}\n  - {fig_path}")


if __name__ == "__main__":
    main()