#!/usr/bin/env python3
"""Deterministically generate publication-quality white-background figures (PNG + PDF)
purely from frozen repository snapshots in data/ (zero network calls)."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve, auc

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"
FIGS = REPO / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.transparent": False,
})

PALETTE = {
    "AG2_merged_splice": "#1B4F72",
    "AG2_splice_sites": "#2E86C1",
    "Atlas_AVI_fi_splice": "#0E6251",
    "Atlas_AVI_phred": "#16A085",
    "SpliceAI_DS_max": "#C0392B",
    "Pangolin_DS_max": "#D68910",
}


def make_fig1_calibration():
    df = pd.read_parquet(DATA / "calibration_scored_merged.parquet")
    summ = pd.read_csv(DATA / "calibration_summary.tsv", sep="\t")

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.5), dpi=300)
    fig.subplots_adjust(hspace=0.34, wspace=0.28)

    # Panel A: MaveDB BRCA1 SGE ROC (n=389)
    ax = axes[0, 0]
    sub = df[df["suite"] == "MaveDB_BRCA1_SGE"]
    for mname, col, lbl, ls in [
        ("AG2_merged_splice", "ag2_merged_splice", "AlphaGenome 2 (Merged Splice)", "-"),
        ("Atlas_AVI_fi_splice", "avi_splice_fi", "Atlas AVI (Splice Attribution)", "-."),
        ("Atlas_AVI_phred", "avi_phred", "Atlas AVI (Pan-Modality)", ":"),
        ("SpliceAI_DS_max", "spliceai_ds_max", "SpliceAI (5-model)", "--"),
        ("Pangolin_DS_max", "pangolin_ds_max", "Pangolin (12-model)", "--"),
    ]:
        v = sub.dropna(subset=[col])
        fpr, tpr, _ = roc_curve(v["label"], v[col])
        row = summ[(summ["group"] == "MaveDB_SGE_ALL_NONCANON") & (summ["model"] == mname)].iloc[0]
        ax.plot(fpr, tpr, lw=2.1, ls=ls, color=PALETTE[mname],
                label=f"{lbl} (AUC={row['auroc']:.3f}, R@1%={100*row['rec_1pct_fpr']:.1f}%)")
    ax.axvline(0.01, color="#666666", lw=0.9, ls=":", alpha=0.8)
    ax.set_xlim(-0.01, 0.25)
    ax.set_ylim(0.0, 1.03)
    ax.set_xlabel("False Positive Rate (zoomed 0–25%)", fontsize=10)
    ax.set_ylabel("True Positive Rate (Recall)", fontsize=10)
    ax.set_title("A. MaveDB BRCA1 SGE Non-Canonical Controls (n=389; 118 LOF)", fontsize=10.5, fontweight="bold", loc="left")
    ax.legend(fontsize=7.8, loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    ax.grid(alpha=0.22)

    # Panel B: ClinVar >=2-star Deep-Intronic ROC (n=224)
    ax = axes[0, 1]
    sub = df[(df["suite"] == "ClinVar_2star") & (df["stratum"] == "deep_intronic")]
    for mname, col, lbl, ls in [
        ("Atlas_AVI_fi_splice", "avi_splice_fi", "Atlas AVI (Splice Attribution)", "-"),
        ("AG2_splice_sites", "ag2_splice_sites", "AlphaGenome 2 (Splice Sites)", "-"),
        ("AG2_merged_splice", "ag2_merged_splice", "AlphaGenome 2 (Merged)", "-."),
        ("Atlas_AVI_phred", "avi_phred", "Atlas AVI (Pan-Modality)", ":"),
        ("SpliceAI_DS_max", "spliceai_ds_max", "SpliceAI (5-model)", "--"),
        ("Pangolin_DS_max", "pangolin_ds_max", "Pangolin (12-model)", "--"),
    ]:
        v = sub.dropna(subset=[col])
        fpr, tpr, _ = roc_curve(v["label"], v[col])
        row = summ[(summ["group"] == "ClinVar_deep_intronic") & (summ["model"] == mname)].iloc[0]
        ax.plot(fpr, tpr, lw=2.0, ls=ls, color=PALETTE[mname],
                label=f"{lbl} (AUC={row['auroc']:.3f}, R@1%={100*row['rec_1pct_fpr']:.1f}%)")
    ax.axvline(0.01, color="#666666", lw=0.9, ls=":", alpha=0.8)
    ax.set_xlim(-0.01, 0.25)
    ax.set_ylim(0.0, 1.03)
    ax.set_xlabel("False Positive Rate (zoomed 0–25%)", fontsize=10)
    ax.set_ylabel("True Positive Rate (Recall)", fontsize=10)
    ax.set_title("B. ClinVar ≥2★ Deep-Intronic (>20 bp; n=224; 74 P/LP)", fontsize=10.5, fontweight="bold", loc="left")
    ax.legend(fontsize=7.6, loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    ax.grid(alpha=0.22)

    # Panel C: Recall@1%FPR (or @2%FPR for UTR/Promoter) bar comparison across 4 strata
    ax = axes[1, 0]
    strata_cfg = [
        ("MaveDB_SGE_ALL_NONCANON", "MaveDB SGE\nAll NC (n=389)", "rec_1pct_fpr"),
        ("MaveDB_SGE_synonymous", "MaveDB SGE\nSynon. (n=142)", "rec_1pct_fpr"),
        ("ClinVar_deep_intronic", "ClinVar ≥2★\nDeep Intr. (n=224)", "rec_1pct_fpr"),
        ("ClinVar_utr_promoter", "ClinVar ≥2★\nUTR/Prom. (@2%)", "rec_2pct_fpr"),
    ]
    models_bar = [
        ("AG2_merged_splice", "AG2 Merged"),
        ("Atlas_AVI_fi_splice", "AVI Splice"),
        ("Atlas_AVI_phred", "AVI Pan"),
        ("SpliceAI_DS_max", "SpliceAI"),
        ("Pangolin_DS_max", "Pangolin"),
    ]
    x = np.arange(len(strata_cfg))
    w = 0.155
    for mi, (mname, mlbl) in enumerate(models_bar):
        vals = []
        for gname, _, rcol in strata_cfg:
            row = summ[(summ["group"] == gname) & (summ["model"] == mname)].iloc[0]
            vals.append(100.0 * float(row[rcol]))
        bars = ax.bar(x + (mi - 2) * w, vals, width=w, color=PALETTE[mname], label=mlbl, edgecolor="white", lw=0.5)
        for b, val in zip(bars, vals):
            if val >= 20:
                ax.text(b.get_x() + b.get_width() / 2, val + 1.5, f"{val:.0f}", ha="center", va="bottom", fontsize=7.0, color="#222222")
    ax.set_xticks(x)
    ax.set_xticklabels([s[1] for s in strata_cfg], fontsize=8.2)
    ax.set_ylim(0, 122)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Sensitivity at Strict Low FPR (%)", fontsize=10)
    ax.set_title("C. High-Specificity Recall (1% FPR; UTR/Promoter 2% FPR)", fontsize=10.5, fontweight="bold", loc="left")
    ax.legend(fontsize=7.8, ncol=3, loc="upper center", frameon=True, facecolor="white", framealpha=0.95)
    ax.grid(axis="y", alpha=0.22)

    # Panel D: Blind-spot rescue scatter on calibration positives
    ax = axes[1, 1]
    pos_cv = df[(df["suite"] == "ClinVar_2star") & (df["stratum"] != "utr_promoter") & (df["label"] == 1)].dropna(subset=["spliceai_ds_max", "ag2_merged_splice"])
    pos_mave = df[(df["suite"] == "MaveDB_BRCA1_SGE") & (df["label"] == 1)].dropna(subset=["spliceai_ds_max", "ag2_merged_splice"])

    thr_cv = float(summ[(summ["group"] == "ClinVar_ALL_SPLICING_NC") & (summ["model"] == "AG2_merged_splice")]["thr_1pct_fpr"].iloc[0])
    ax.axvspan(0.0, 0.20, color="#FADBD8", alpha=0.35, label="SpliceAI < 0.20 blind spot")
    ax.axvspan(0.20, 0.50, color="#FCF3CF", alpha=0.35, label="SpliceAI 0.20–0.50 gray zone")
    ax.axhline(thr_cv, color="#1B4F72", ls="--", lw=1.2, label=f"AG2 1% FPR threshold ({thr_cv:.2f})")

    ax.scatter(pos_cv["spliceai_ds_max"], pos_cv["ag2_merged_splice"], s=24, alpha=0.72, color="#1B4F72", edgecolors="white", lw=0.4, label=f"ClinVar ≥2★ P/LP (n={len(pos_cv)})")
    ax.scatter(pos_mave["spliceai_ds_max"], pos_mave["ag2_merged_splice"], s=28, alpha=0.78, marker="^", color="#0E6251", edgecolors="white", lw=0.4, label=f"MaveDB BRCA1 SGE LOF (n={len(pos_mave)})")
    ax.set_xlim(-0.02, 1.03)
    ax.set_ylim(-0.1, 4.4)
    ax.set_xlabel("SpliceAI Max Delta Score (DS_max)", fontsize=10)
    ax.set_ylabel("AlphaGenome 2 Merged Splice Score", fontsize=10)
    ax.set_title("D. True-Positive Blind-Spot Rescue (Calibration Positives)", fontsize=10.5, fontweight="bold", loc="left")
    ax.legend(fontsize=7.6, loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    ax.grid(alpha=0.22)

    fig.suptitle("Phase 1 Empirical Calibration Across 20 Actionable Rare Disease & Cancer Genes (n=1,229 Unique SNVs)", fontsize=12.5, fontweight="bold", y=0.98)
    for ext in ("png", "pdf"):
        kw = {"metadata": {"CreationDate": None}} if ext == "pdf" else {"metadata": {"Software": "matplotlib"}}
        fig.savefig(FIGS / f"fig1_calibration_roc_pr.{ext}", bbox_inches="tight", dpi=300, facecolor="white", transparent=False, **kw)
    plt.close(fig)
    print("[OK] Generated figures/fig1_calibration_roc_pr.{png,pdf}")


def make_fig2_shortlist_routing():
    df = pd.read_csv(DATA / "vetted_shortlist_21.tsv", sep="\t")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.2), dpi=300, gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.subplots_adjust(wspace=0.34)

    # Panel A: SpliceAI vs AG2 Merged across 21 finalists
    tier_cfg = {
        "Tier1A_TrackA_ASO_PE": ("#0E6251", "o", "Tier 1A: Track A Deep-Intronic ASO PE (n=5)"),
        "Tier1B_TrackB_DeepIntronic_PTC": ("#1F618D", "s", "Tier 1B: Track B Deep-Intronic PTC/PE (n=6)"),
        "Tier2A_BlindSpot_Rescue_PTC": ("#C0392B", "^", "Tier 2A: AG2 Blind-Spot Rescue, FS/PTC (n=6)"),
        "Tier2B_BlindSpot_Rescue_InFrame_Domain": ("#D68910", "D", "Tier 2B: AG2 Rescue, Critical Domain (n=4)"),
    }
    ax1.axvspan(0.0, 0.20, color="#FADBD8", alpha=0.32)
    ax1.axvspan(0.20, 0.35, color="#FCF3CF", alpha=0.30)
    ax1.axvline(0.20, color="#922B21", ls=":", lw=1.0)
    ax1.axhline(0.607, color="#1B4F72", ls="--", lw=1.1, label="ClinVar 1% FPR threshold (0.61)")

    for tier, (col, mk, lbl) in tier_cfg.items():
        sub = df[df["tier"] == tier]
        ax1.scatter(sub["spliceai_ds_max"], sub["ag2_merged"], s=85, color=col, marker=mk, edgecolors="white", lw=0.8, label=lbl, zorder=4)

    # Non-overlapping curated annotations (absolute xytext for clean separation)
    abs_labels = {
        "chr17:43071355:A>C": (0.48, 3.96, "BRCA1 c.4676-117T>G"),
        "chr17:31231743:A>G": (0.52, 3.70, "NF1 c.3198-330A>G"),
        "chr3:36994236:G>A":  (0.50, 3.43, "MLH1 c.116+573G>A"),
        "chr11:108240144:A>G": (0.39, 3.16, "ATM c.497-3809A>G"),
        "chr1:94101197:C>A":  (0.49, 2.84, "ABCA4 c.570+1818G>T"),
        "chrX:31932080:C>T":  (0.14, 2.90, "DMD c.6762G>A (SA=0.07)"),
        "chr2:47408558:A>T":  (0.14, 2.55, "MSH2 c.366+3A>T (SA=0.07)"),
        "chr17:31356604:T>C": (0.28, 2.33, "NF1 c.7738+22T>C"),
        "chrX:32595879:G>C":  (0.24, 1.98, "DMD c.1483-3C>G"),
        "chr11:108236004:T>C": (0.38, 1.40, "ATM c.496+170T>C (PE)"),
        "chr13:48379608:A>G": (0.24, 1.07, "RB1 c.1347A>G"),
        "chrX:31206690:A>T":  (0.08, 0.78, "DMD c.9564-23T>A (SA=0.02)"),
    }
    for _, r in df.iterrows():
        if r["variant_str"] in abs_labels:
            tx, ty, txt = abs_labels[r["variant_str"]]
            ax1.annotate(
                txt,
                xy=(r["spliceai_ds_max"], r["ag2_merged"]),
                xytext=(tx, ty),
                fontsize=7.3,
                color="#1A1A1A",
                arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6, shrinkA=0, shrinkB=4),
            )

    ax1.text(0.015, 3.92, "Legacy Blind Spot\n(SpliceAI < 0.20)", fontsize=8.2, color="#922B21", fontweight="bold")
    ax1.set_xlim(-0.02, 1.05)
    ax1.set_ylim(0.45, 4.22)
    ax1.set_xlabel("SpliceAI Max Delta Score (DS_max)", fontsize=10)
    ax1.set_ylabel("AlphaGenome 2 Disease-Tissue Merged Splice Score", fontsize=10)
    ax1.set_title("A. 21 Never-Assayed Finalist VUS: Deep-Intronic ASO vs. Blind-Spot Rescues", fontsize=10.5, fontweight="bold", loc="left")
    ax1.legend(fontsize=7.6, loc="lower right", frameon=True, facecolor="white", framealpha=0.95)
    ax1.grid(alpha=0.22)

    # Panel B: Disease-Tissue vs LCL AG2 score + GTEx Assay Routing
    def route_color(a: str) -> str:
        if "Direct Blood/LCL" in a:
            return "#1E8449"
        if "Patient LCL/PHA" in a:
            return "#2874A6"
        return "#B03A2E"
    short_labels = [f"#{int(r['rank'])} {r['gene']} {r['c_hgvs']}" for _, r in df.iterrows()]
    y = np.arange(len(df))[::-1]
    ax2.barh(y + 0.18, df["ag2_merged"], height=0.35, color="#AED6F1", edgecolor="#1B4F72", lw=0.6, label="Disease Tissue AG2")
    bar_cols = [route_color(a) for a in df["assay_routing"]]
    ax2.barh(y - 0.18, df["lcl_ag2_merged"], height=0.35, color=bar_cols, edgecolor="#222222", lw=0.4, label="LCL (EFO:0000572) AG2")

    ax2.set_yticks(y)
    ax2.set_yticklabels(short_labels, fontsize=7.6)
    ax2.set_xlim(0, 4.15)
    ax2.set_xlabel("AlphaGenome 2 Merged Splice Score", fontsize=10)
    ax2.set_title("B. Wet-Lab Assay Routing (GTEx v10/v8 + LCL AG2 Concordance)", fontsize=10.5, fontweight="bold", loc="left")
    ax2.grid(axis="x", alpha=0.22)

    legend_handles = [
        mpatches.Patch(facecolor="#AED6F1", edgecolor="#1B4F72", label="Disease-matched tissue AG2"),
        mpatches.Patch(facecolor="#1E8449", label="LCL AG2: Direct Blood/LCL RT-PCR (n=10)"),
        mpatches.Patch(facecolor="#2874A6", label="LCL AG2: LCL/PHA-Lymph RT-PCR or Minigene (n=7)"),
        mpatches.Patch(facecolor="#B03A2E", label="LCL AG2: Hybrid Minigene required (n=4; ABCA4/DMD)"),
    ]
    ax2.legend(handles=legend_handles, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.48, -0.11), ncol=2, frameon=True, facecolor="white", framealpha=0.95)

    fig.suptitle("Translational Landscape & Wet-Lab Assay Routing of the 21 Locked Finalist VUS", fontsize=12.5, fontweight="bold", y=0.98)
    for ext in ("png", "pdf"):
        kw = {"metadata": {"CreationDate": None}} if ext == "pdf" else {"metadata": {"Software": "matplotlib"}}
        fig.savefig(FIGS / f"fig2_blindspot_rescue_matrix.{ext}", bbox_inches="tight", dpi=300, facecolor="white", transparent=False, **kw)
    plt.close(fig)
    print("[OK] Generated figures/fig2_blindspot_rescue_matrix.{png,pdf}")


def draw_sashimi_arc(ax, x1, x2, h, color, lw=1.6, ls="-", label_txt=None, va="bottom"):
    t = np.linspace(0, np.pi, 80)
    xs = 0.5 * (x1 + x2) - 0.5 * (x2 - x1) * np.cos(t)
    ys = h * np.sin(t)
    ax.plot(xs, ys, color=color, lw=lw, ls=ls, alpha=0.92)
    if label_txt:
        y_off = h * 1.04 if h > 0 else h * 1.08
        ax.text(0.5 * (x1 + x2), y_off, label_txt, ha="center", va=va, fontsize=7.1, color=color, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.82))


def make_fig3_crown_jewels():
    tracks = json.loads((DATA / "fig3_crown_jewel_tracks.json").read_text(encoding="utf-8"))
    specs = {s["variant_str"]: s for s in json.loads((DATA / "bench_validation_specs_21.json").read_text(encoding="utf-8"))}

    order = [
        ("chr1:94101197:C>A", "A. ABCA4 c.570+1818G>T (Track A ASO Pseudoexon; Camera-Type Eye)"),
        ("chr17:31231743:A>G", "B. NF1 c.3198-330A>G (Track A ASO Pseudoexon; Tibial Nerve)"),
        ("chrX:31932080:C>T", "C. DMD c.6762G>A (Track A Rescue, SpliceAI=0.07; Skeletal Muscle)"),
        ("chr2:47408558:A>T", "D. MSH2 c.366+3A>T (Track B Rescue, SpliceAI=0.07; Transverse Colon)"),
    ]

    fig = plt.figure(figsize=(15.0, 11.2), dpi=300)
    outer = fig.add_gridspec(2, 2, wspace=0.20, hspace=0.32)

    for idx, (vstr, title) in enumerate(order):
        tr = tracks[vstr]
        sp = specs[vstr]
        inner = outer[idx // 2, idx % 2].subgridspec(3, 1, height_ratios=[1.15, 1.35, 0.45], hspace=0.08)
        ax_j = fig.add_subplot(inner[0])
        ax_r = fig.add_subplot(inner[1], sharex=ax_j)
        ax_g = fig.add_subplot(inner[2], sharex=ax_j)

        ws, we = tr["win_start"], tr["win_end"]
        pos1 = tr["pos1"]
        xs = np.array(tr["x_coords"], dtype=float)
        ref_rna = np.array(tr["ref_rna"], dtype=float)
        alt_rna = np.array(tr["alt_rna"], dtype=float)

        # 1. Top subpanel: Sashimi ALT - REF Splice Junction Arcs
        ax_j.axhline(0, color="#444444", lw=0.8)
        ax_j.axvline(pos1, color="#C0392B", ls="--", lw=1.0, alpha=0.8)
        gains = [j for j in tr["junctions"] if j["delta"] > 0.50][:2]
        losses = [j for j in tr["junctions"] if j["delta"] < -0.50][:2]

        # Plot arcs clipped cleanly into display window when flanking exons lie outside
        max_h = 1.0
        for gi, j in enumerate(gains):
            s_c = max(ws + 40, min(we - 40, j["start0"]))
            e_c = max(ws + 40, min(we - 40, j["end0"]))
            if abs(e_c - s_c) < 35:
                continue
            h = min(abs(j["delta"]), 30.0)
            max_h = max(max_h, h)
            draw_sashimi_arc(ax_j, s_c, e_c, h, "#C0392B", lw=2.0, label_txt=f"+{j['delta']:.2f}", va="bottom")
        for li, j in enumerate(losses):
            s_c = max(ws + 40, min(we - 40, j["start0"]))
            e_c = max(ws + 40, min(we - 40, j["end0"]))
            if abs(e_c - s_c) < 35:
                continue
            h = -min(abs(j["delta"]), 30.0)
            max_h = max(max_h, abs(h))
            draw_sashimi_arc(ax_j, s_c, e_c, h, "#2471A3", lw=1.8, ls="--", label_txt=f"{j['delta']:.2f}", va="top")

        ax_j.set_ylim(-max_h * 1.48, max_h * 1.52)
        ax_j.set_ylabel("Δ Junction\n(ALT−REF)", fontsize=8.3)
        sc = sp["scores"]
        info = f"AG2={sc['ag2_merged_splice']:.2f} | AVI={sc['atlas_avi_phred']:.1f} | SA={sc['spliceai_ds_max']:.2f} | locRNA={sc['local_500bp_rna_lfc']:+.2f}"
        ax_j.set_title(f"{title}\n{info}", fontsize=9.1, fontweight="bold", loc="left", pad=5)
        plt.setp(ax_j.get_xticklabels(), visible=False)
        ax_j.grid(axis="y", alpha=0.18)

        # 2. Middle subpanel: Co-plotted Continuous RNA-seq Coverage (REF vs ALT)
        ax_r.fill_between(xs, 0, ref_rna, color="#5DADE2", alpha=0.35, label="REF RNA-seq")
        ax_r.plot(xs, ref_rna, color="#1B4F72", lw=1.25)
        ax_r.fill_between(xs, 0, alt_rna, color="#E74C3C", alpha=0.28, label="ALT RNA-seq")
        ax_r.plot(xs, alt_rna, color="#B03A2E", lw=1.45)
        ax_r.axvline(pos1, color="#C0392B", ls="--", lw=1.0, alpha=0.8)
        ax_r.set_ylabel("RNA-seq\nCoverage", fontsize=8.3)
        ax_r.legend(fontsize=7.3, loc="upper right", frameon=True, facecolor="white", framealpha=0.9)
        ax_r.grid(alpha=0.18)
        plt.setp(ax_r.get_xticklabels(), visible=False)

        # 3. Bottom subpanel: MANE Select Exon + Predicted Pseudoexon / Skipped Exon Track
        ax_g.axhline(0.5, color="#7F8C8D", lw=1.2, zorder=1)
        for ex in tr["exons_in_window"]:
            rect = mpatches.Rectangle((ex["start1"], 0.22), ex["end1"] - ex["start1"], 0.56,
                                      facecolor="#2C3E50", edgecolor="#1A252F", lw=0.8, zorder=3)
            ax_g.add_patch(rect)
            mid = 0.5 * (ex["start1"] + ex["end1"])
            ax_g.text(mid, 0.5, f"Ex{ex['exon_number']}", ha="center", va="center", color="white", fontsize=7.0, fontweight="bold", zorder=4)
        ms = sp["mechanism"]
        if ms["event_type"] == "deep_intronic_pseudoexon":
            pe_rect = mpatches.Rectangle((ms["pe_start1"], 0.22), ms["pe_len_bp"], 0.56,
                                         facecolor="#E74C3C", edgecolor="#922B21", lw=1.0, zorder=4)
            ax_g.add_patch(pe_rect)
            ax_g.text(0.5 * (ms["pe_start1"] + ms["pe_end1"]), 0.90, f"PE ({ms['pe_len_bp']}bp)",
                      ha="center", va="bottom", color="#922B21", fontsize=7.3, fontweight="bold")
        ax_g.axvline(pos1, color="#C0392B", ls="--", lw=1.1, zorder=5)
        ax_g.set_ylim(0.0, 1.25)
        ax_g.set_yticks([])
        ax_g.set_xlim(ws, we)
        ax_g.set_xlabel(f"{tr['chrom']} GRCh38 ({tr['strand']} strand) — {ms['summary_label']}", fontsize=8.2)
        ax_g.ticklabel_format(axis="x", style="plain", useOffset=False)
        for lbl in ax_g.get_xticklabels():
            lbl.set_fontsize(7.3)

    fig.suptitle("Live AlphaGenome 2 Mechanistic Splicing & Continuous RNA-seq Co-Plots (4 Crown-Jewel Finalists)", fontsize=12.5, fontweight="bold", y=0.98)
    for ext in ("png", "pdf"):
        kw = {"metadata": {"CreationDate": None}} if ext == "pdf" else {"metadata": {"Software": "matplotlib"}}
        fig.savefig(FIGS / f"fig3_crown_jewel_sashimi_rnaseq.{ext}", bbox_inches="tight", dpi=300, facecolor="white", transparent=False, **kw)
    plt.close(fig)
    print("[OK] Generated figures/fig3_crown_jewel_sashimi_rnaseq.{png,pdf}")


def main():
    make_fig1_calibration()
    make_fig2_shortlist_routing()
    make_fig3_crown_jewels()


if __name__ == "__main__":
    main()
