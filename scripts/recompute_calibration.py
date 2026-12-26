#!/usr/bin/env python3
"""Deterministically recompute Phase 1 calibration metrics, 1,000x bootstrap 95% CIs,
empirical 1%/2% FPR thresholds, and SpliceAI blind-spot rescue rates from frozen
data/calibration_scored_merged.parquet, and assert full agreement with
data/calibration_summary.tsv and data/calibration_thresholds.json."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"


def bootstrap_metric(y_true, y_score, fn, n_boot: int = 1000, seed: int = 42) -> dict[str, float]:
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(y_score, dtype=float)
    est = float(fn(y, s))
    rng = np.random.default_rng(seed)
    idx_pos = np.where(y == 1)[0]
    idx_neg = np.where(y == 0)[0]
    vals = []
    for _ in range(n_boot):
        bp = rng.choice(idx_pos, size=len(idx_pos), replace=True)
        bn = rng.choice(idx_neg, size=len(idx_neg), replace=True)
        idx = np.concatenate([bp, bn])
        vals.append(float(fn(y[idx], s[idx])))
    lo, hi = np.quantile(vals, [0.025, 0.975])
    return {"est": est, "lo": float(lo), "hi": float(hi)}


def recall_at_fpr(y_true, y_score, max_fpr: float = 0.01) -> tuple[float, float, float]:
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(y_score, dtype=float)
    negs = np.sort(s[y == 0])
    pos = s[y == 1]
    n_neg = len(negs)
    max_fp = int(np.floor(max_fpr * n_neg))
    if max_fp == 0:
        thr = float(negs[-1] + 1e-12)
    else:
        thr = float(negs[n_neg - max_fp - 1] + 1e-12)
    emp_fpr = float(np.mean(negs >= thr))
    rec = float(np.mean(pos >= thr))
    return rec, thr, emp_fpr


def main() -> int:
    df = pd.read_parquet(DATA / "calibration_scored_merged.parquet")
    frozen = pd.read_csv(DATA / "calibration_summary.tsv", sep="\t")
    frozen_thrs = json.loads((DATA / "calibration_thresholds.json").read_text(encoding="utf-8"))

    assert len(df) == 1243, f"Expected 1243 calibration rows, got {len(df)}"
    assert df["variant_str"].nunique() == 1229, f"Expected 1229 unique SNVs, got {df['variant_str'].nunique()}"
    intronic_rows = df[df["stratum"].isin(["intronic_noncanonical", "extended_splice_intronic", "deep_intronic"])]
    assert len(intronic_rows) > 0 and (intronic_rows["dist_to_splice"] >= 3).all(), "Canonical intronic +/-1,2 leakage detected!"

    models_to_eval = [
        ("AG2_merged_splice", "ag2_merged_splice"),
        ("AG2_splice_sites", "ag2_splice_sites"),
        ("AG2_splice_usage", "ag2_splice_usage"),
        ("AG2_splice_junctions", "ag2_splice_junctions"),
        ("AG2_rna_seq_abs", "ag2_rna_seq_abs"),
        ("Atlas_AVI_phred", "avi_phred"),
        ("Atlas_AVI_fi_splice", "avi_splice_fi"),
        ("SpliceAI_DS_max", "spliceai_ds_max"),
        ("Pangolin_DS_max", "pangolin_ds_max"),
    ]

    groups = [
        ("MaveDB_SGE_ALL_NONCANON", df[df["suite"] == "MaveDB_BRCA1_SGE"]),
        ("MaveDB_SGE_intronic_nc", df[(df["suite"] == "MaveDB_BRCA1_SGE") & (df["stratum"] == "intronic_noncanonical")]),
        ("MaveDB_SGE_synonymous", df[(df["suite"] == "MaveDB_BRCA1_SGE") & (df["stratum"].isin(["synonymous_edge", "synonymous_interior"]))]),
        ("ClinVar_ALL_SPLICING_NC", df[(df["suite"] == "ClinVar_2star") & (df["stratum"] != "utr_promoter")]),
        ("ClinVar_deep_intronic", df[(df["suite"] == "ClinVar_2star") & (df["stratum"] == "deep_intronic")]),
        ("ClinVar_ext_splice_intr", df[(df["suite"] == "ClinVar_2star") & (df["stratum"] == "extended_splice_intronic")]),
        ("ClinVar_ext_splice_syn", df[(df["suite"] == "ClinVar_2star") & (df["stratum"] == "extended_splice_synonymous")]),
        ("ClinVar_syn_interior", df[(df["suite"] == "ClinVar_2star") & (df["stratum"] == "synonymous_interior")]),
        ("ClinVar_utr_promoter", df[(df["suite"] == "ClinVar_2star") & (df["stratum"] == "utr_promoter")]),
    ]

    recomputed = []
    rescue_report = {}
    for gname, gsub in groups:
        thrs = {}
        for mname, col in models_to_eval:
            valid = gsub.dropna(subset=[col])
            auroc = bootstrap_metric(valid["label"], valid[col], roc_auc_score, n_boot=1000, seed=42)
            auprc = bootstrap_metric(valid["label"], valid[col], average_precision_score, n_boot=1000, seed=42)
            rec1, thr1, fpr1 = recall_at_fpr(valid["label"], valid[col], max_fpr=0.01)
            rec2, thr2, fpr2 = recall_at_fpr(valid["label"], valid[col], max_fpr=0.02)
            rec1_b = bootstrap_metric(valid["label"], valid[col], lambda y, s: recall_at_fpr(y, s, 0.01)[0], n_boot=500, seed=42)
            thrs[mname] = thr1

            # Assert exact match against calibration_thresholds.json
            ft = frozen_thrs[gname][mname]
            assert abs(thr1 - ft["thr_1pct_fpr"]) < 1e-9
            assert abs(thr2 - ft["thr_2pct_fpr"]) < 1e-9
            assert abs(rec1 - ft["rec_1pct_fpr"]) < 1e-9
            assert abs(rec2 - ft["rec_2pct_fpr"]) < 1e-9

            recomputed.append({
                "group": gname,
                "n": len(valid),
                "n_pos": int(valid["label"].sum()),
                "n_neg": int((valid["label"] == 0).sum()),
                "model": mname,
                "auroc": auroc["est"],
                "auroc_lo": auroc["lo"],
                "auroc_hi": auroc["hi"],
                "auprc": auprc["est"],
                "auprc_lo": auprc["lo"],
                "auprc_hi": auprc["hi"],
                "rec_1pct_fpr": rec1,
                "rec_1pct_lo": rec1_b["lo"],
                "rec_1pct_hi": rec1_b["hi"],
                "thr_1pct_fpr": thr1,
                "rec_2pct_fpr": rec2,
                "thr_2pct_fpr": thr2,
            })

        # Blind-spot rescue audit: union (AG2_merged_splice >= thr1) OR (Atlas_AVI_phred >= thr1)
        pos_only = gsub[gsub["label"] == 1].dropna(subset=["spliceai_ds_max", "ag2_merged_splice", "avi_phred"])
        rescue_report[gname] = {}
        for sa_cut in (0.20, 0.50):
            missed = pos_only[pos_only["spliceai_ds_max"] < sa_cut]
            n_m = len(missed)
            if n_m > 0:
                r_ag2 = int((missed["ag2_merged_splice"] >= thrs["AG2_merged_splice"]).sum())
                r_avi = int((missed["avi_phred"] >= thrs["Atlas_AVI_phred"]).sum())
                r_any = int(((missed["ag2_merged_splice"] >= thrs["AG2_merged_splice"]) | (missed["avi_phred"] >= thrs["Atlas_AVI_phred"])).sum())
                rescue_report[gname][f"sa_lt_{sa_cut:.2f}"] = {
                    "n_pos_total": len(pos_only),
                    "n_missed_by_spliceai": n_m,
                    "rescued_by_ag2_1pct": r_ag2,
                    "rescued_by_avi_1pct": r_avi,
                    "rescued_by_either_1pct": r_any,
                    "rescue_rate_either_pct": round(100.0 * r_any / n_m, 1),
                }

    rec_df = pd.DataFrame(recomputed)
    merged = rec_df.merge(frozen, on=["group", "model"], suffixes=("_recomp", "_frozen"))
    assert len(merged) == len(frozen) == 81, f"Row count mismatch: {len(merged)} vs {len(frozen)}"

    all_checked_cols = (
        "auroc", "auroc_lo", "auroc_hi",
        "auprc", "auprc_lo", "auprc_hi",
        "rec_1pct_fpr", "rec_1pct_lo", "rec_1pct_hi",
        "thr_1pct_fpr", "rec_2pct_fpr", "thr_2pct_fpr",
    )
    max_all = 0.0
    for col in all_checked_cols:
        max_diff = float(np.max(np.abs(merged[f"{col}_recomp"] - merged[f"{col}_frozen"])))
        assert max_diff < 1e-9, f"Drift in {col}: max_diff={max_diff}"
        max_all = max(max_all, max_diff)

    # Assert exact headline blind-spot rescue fractions (union AG2_merged OR AVI_phred at 1% FPR)
    assert rescue_report["MaveDB_SGE_ALL_NONCANON"]["sa_lt_0.50"]["rescued_by_either_1pct"] == 5
    assert rescue_report["MaveDB_SGE_synonymous"]["sa_lt_0.50"]["rescued_by_either_1pct"] == 3
    assert rescue_report["ClinVar_ALL_SPLICING_NC"]["sa_lt_0.20"]["rescued_by_either_1pct"] == 5
    assert rescue_report["ClinVar_ALL_SPLICING_NC"]["sa_lt_0.50"]["rescued_by_either_1pct"] == 40
    assert rescue_report["ClinVar_deep_intronic"]["sa_lt_0.20"]["rescued_by_either_1pct"] == 3
    assert rescue_report["ClinVar_deep_intronic"]["sa_lt_0.50"]["rescued_by_either_1pct"] == 14

    print(
        f"[PASS] Recomputed all 81 (group x model) calibration rows, 1,000x/500x bootstrap 95% CIs, "
        f"calibration_thresholds.json, and all headline blind-spot rescue fractions: max diff = {max_all:.2e}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
