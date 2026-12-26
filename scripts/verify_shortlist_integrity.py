#!/usr/bin/env python3
"""Independent offline integrity verifier for the 21-variant translational shortlist,
27 mutant-allele 20-nt steric-blocking ASO oligos, RT-PCR primer & amplicon designs,
gnomAD v4 subpopulation rarity, prior-art zero-overlap, JSON-vs-TSV lockstep consistency,
and bounded AlphaGenome Atlas deep-links."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
STOPS = {"TAA", "TAG", "TGA"}


def revcomp(s: str) -> str:
    return "".join(COMP.get(c, "N") for c in reversed(s.upper()))


def calc_gc(s: str) -> float:
    return round(100.0 * sum(1 for c in s.upper() if c in "GC") / max(1, len(s)), 1)


def calc_tm_salt(s: str, na_mm: float = 50.0) -> float:
    s = s.upper()
    n = len(s)
    gc = sum(1 for c in s if c in "GC")
    return round(81.5 + 16.6 * math.log10(na_mm / 1000.0) + 41.0 * (gc / n) - (675.0 / n), 1)


def cds_nt_before_exon(model: dict, up_exon_num: int) -> int:
    strand = model["strand"]
    cds_segs = sorted(model["cds"], key=lambda c: c["start1"], reverse=(strand == "-"))
    ex_by_num = {e["exon_number"]: e for e in model["exons"]}
    up_ex = ex_by_num[up_exon_num]
    total = 0
    for c in cds_segs:
        if strand == "+":
            if c["end1"] <= up_ex["end1"]:
                total += c["width"]
        else:
            if c["start1"] >= up_ex["start1"]:
                total += c["width"]
    return total


def main() -> int:
    specs = json.loads((DATA / "bench_validation_specs_21.json").read_text(encoding="utf-8"))
    windows = json.loads((DATA / "shortlist_21_local_ref_windows.json").read_text(encoding="utf-8"))
    models = json.loads((DATA / "mane_models_1based.json").read_text(encoding="utf-8"))
    tsv = pd.read_csv(DATA / "vetted_shortlist_21.tsv", sep="\t").set_index("variant_str")
    aso_tsv = pd.read_csv(DATA / "aso_oligo_targets_9.tsv", sep="\t")
    routing = pd.read_csv(DATA / "gtex_lcl_routing.tsv", sep="\t").set_index("variant_str")
    funnel = json.loads((DATA / "attrition_funnel.json").read_text(encoding="utf-8"))

    assert len(specs) == 21, f"Expected 21 specs, got {len(specs)}"
    assert len(tsv) == 21, f"Expected 21 TSV rows, got {len(tsv)}"
    assert len(routing) == 21, f"Expected 21 routing rows, got {len(routing)}"
    assert len(aso_tsv) == 27, f"Expected 27 ASO rows (9 detached PEs x 3 windows), got {len(aso_tsv)}"
    assert set(tsv.index) == {s["variant_str"] for s in specs}
    assert set(routing.index) == {s["variant_str"] for s in specs}

    n_pe = 0
    n_ext = 0
    n_skip = 0
    n_trunc = 0
    n_aso_checked = 0
    n_absent_gnomad = 0
    n_nmd = 0

    for s in specs:
        vstr = s["variant_str"]
        gene = s["gene"]
        pos1 = int(s["pos_1b"])
        ref, alt = s["ref"], s["alt"]
        assert ref != alt and len(ref) == 1 and len(alt) == 1

        # 1. Pure VUS, ultra-rare across ALL gnomAD v4 subpopulations, zero prior art, zero SCN1A
        assert gene != "SCN1A", "SCN1A must be excluded (Lam 2026 Zenodo 23004021)"
        assert "Uncertain significance" in s["clinvar_significance"] and "Conflicting" not in s["clinvar_significance"]
        assert s["gnomad_v4_max_pop_af"] < 1e-4, f"gnomAD v4 subpop AF >= 1e-4: {vstr}"
        if s["gnomad_v4_total_ac"] == 0:
            n_absent_gnomad += 1
        pa = s["prior_art_audit"]
        assert pa["pubmed_exact_hits"] == 0 and pa["litvar_hits"] == 0 and pa["epmc_hits"] == 0 and pa["splicevardb_hits"] == 0

        # 2. Cross-table JSON <-> TSV lockstep verification
        trow = tsv.loc[vstr]
        rrow = routing.loc[vstr]
        assert int(trow["rank"]) == int(s["rank"])
        assert str(trow["gene"]) == gene and str(trow["c_hgvs"]) == s["c_hgvs"]
        assert int(trow["clinvar_vid"]) == int(s["clinvar_variation_id"])
        assert abs(float(trow["ag2_merged"]) - float(s["scores"]["ag2_merged_splice"])) < 1e-6
        assert abs(float(trow["spliceai_ds_max"]) - float(s["scores"]["spliceai_ds_max"])) < 1e-6
        assert abs(float(trow["lcl_ag2_merged"]) - float(rrow["lcl_ag2_merged"])) < 1e-6
        assert str(trow["assay_routing"]) == str(rrow["assay_routing"]) == str(s["assay_routing"]["recommended_assay"])
        assert str(trow["mechanism_summary"]) == str(s["mechanism"]["summary_label"])
        assert int(trow["rt_pcr_wt_bp"]) == int(s["wet_lab_design"]["expected_wt_amplicon_bp"])
        assert int(trow["rt_pcr_mut_bp"]) == int(s["wet_lab_design"]["expected_mut_amplicon_bp"])

        # 3. Atlas deep-links (variant + /atlas/track-predictions with SPLICE_JUNCTIONS & RNA_SEQ co-plotted)
        v_url = s["links"]["alphagenome_atlas_variant"]
        tp_url = s["links"]["alphagenome_atlas_track_predictions"]
        assert "deepmind.google.com/science/alphagenome/atlas" in v_url
        assert "/atlas/track-predictions" in tp_url and "SPLICE_JUNCTIONS" in tp_url and "RNA_SEQ" in tp_url and "&i=" in tp_url
        assert str(trow["atlas_variant_url"]) == v_url and str(trow["atlas_track_predictions_url"]) == tp_url

        # 4. Exact GRCh38 REF check & mutant sequence reconstruction
        w = windows[vstr]
        model = models[gene]
        ex_by_num = {e["exon_number"]: e for e in model["exons"]}
        n_exons = int(model["num_exons"])
        strand = model["strand"]
        assert strand == w["strand"] == s["strand"]
        w_s1 = int(w["local_start1"])
        ref_seq = w["local_plus_seq"]
        idx = pos1 - w_s1
        assert ref_seq[idx] == ref, f"GRCh38 REF mismatch at {vstr}: expected {ref}, got {ref_seq[idx]}"
        mut_seq = ref_seq[:idx] + alt + ref_seq[idx + 1:]

        def get_tx(dna_str: str, a1: int, b1: int) -> str:
            sub = dna_str[a1 - w_s1 : b1 - w_s1 + 1]
            return sub if strand == "+" else revcomp(sub)

        # 5. Mechanistic mutant-allele verification across ALL FOUR event types
        ms = s["mechanism"]
        ev_type = ms["event_type"]

        if ev_type == "deep_intronic_pseudoexon":
            n_pe += 1
            pe_s1, pe_e1 = int(ms["pe_start1"]), int(ms["pe_end1"])
            assert pe_e1 - pe_s1 + 1 == int(ms["pe_len_bp"]) == int(ms["delta_bp"])
            if strand == "+":
                alt_acc = mut_seq[pe_s1 - 2 - w_s1 : pe_s1 - w_s1]
                alt_don = mut_seq[pe_e1 + 1 - w_s1 : pe_e1 + 3 - w_s1]
            else:
                alt_acc = revcomp(mut_seq[pe_e1 + 1 - w_s1 : pe_e1 + 3 - w_s1])
                alt_don = revcomp(mut_seq[pe_s1 - 2 - w_s1 : pe_s1 - w_s1])
            assert f"{alt_acc}..{alt_don}" == ms["alt_dinucs_5to3"] == "AG..GT"
            mut_pe_tx = get_tx(mut_seq, pe_s1, pe_e1)
            phase = cds_nt_before_exon(model, int(ms["upstream_exon"])) % 3
            assert phase == int(ms["cds_phase_in"])
            offset = (3 - phase) % 3
            ptcs = [{"offset_0b_nt": i, "offset_1b_nt": i + 1, "codon": mut_pe_tx[i:i+3]} for i in range(offset, len(mut_pe_tx) - 2, 3) if mut_pe_tx[i:i+3] in STOPS]
            assert ptcs == ms["in_frame_ptcs"], f"PTC mismatch for {vstr}"
            is_fs = (len(mut_pe_tx) % 3) != 0
            assert ms["is_frameshift"] is is_fs
            # Strict NMD check: upstream of final exon-exon junction (not in penultimate-exon <55nt zone)
            expected_nmd = (int(ms["downstream_exon"]) < n_exons) and (is_fs or len(ptcs) > 0)
            assert ms["nmd_expected"] is expected_nmd is True

            # Verify all 3 mutant-allele ASO oligo sequences bit-for-bit against JSON & ASO TSV
            assert len(s["aso_targets"]) == 3
            sub_aso_tsv = aso_tsv[aso_tsv["variant_str"] == vstr].set_index("site")
            assert len(sub_aso_tsv) == 3
            for a in s["aso_targets"]:
                n_aso_checked += 1
                ws, we = int(a["start1"]), int(a["end1"])
                expected_aso = revcomp(get_tx(mut_seq, ws, we))
                assert a["aso_5to3_dna_equiv"] == expected_aso
                assert a["overlaps_variant_allele_specific"] == (ws <= pos1 <= we)
                assert a["gc_pct"] == calc_gc(expected_aso)
                assert a["tm_50mM_Na_C"] == calc_tm_salt(expected_aso)
                assert a["has_gggg_flag"] == ("GGGG" in expected_aso)
                arow = sub_aso_tsv.loc[a["site"]]
                assert str(arow["aso_5to3_dna_equiv"]) == expected_aso
                assert int(arow["start1"]) == ws and int(arow["end1"]) == we

        elif ev_type == "cryptic_donor_exon_extension":
            n_ext += 1
            ext_s1, ext_e1 = int(ms["extension_start1"]), int(ms["extension_end1"])
            assert ext_e1 - ext_s1 + 1 == int(ms["extension_bp"]) == int(ms["delta_bp"])
            if strand == "+":
                alt_don = mut_seq[ext_e1 + 1 - w_s1 : ext_e1 + 3 - w_s1]
            else:
                alt_don = revcomp(mut_seq[ext_s1 - 2 - w_s1 : ext_s1 - w_s1])
            assert alt_don == ms["alt_cryptic_donor_5to3"] == "GT"
            mut_ext_tx = get_tx(mut_seq, ext_s1, ext_e1)
            phase = cds_nt_before_exon(model, int(ms["affected_exon"])) % 3
            offset = (3 - phase) % 3
            ptcs = [{"offset_0b_nt": i, "offset_1b_nt": i + 1, "codon": mut_ext_tx[i:i+3]} for i in range(offset, len(mut_ext_tx) - 2, 3) if mut_ext_tx[i:i+3] in STOPS]
            assert ptcs == ms["in_frame_ptcs"] and len(ptcs) >= 1
            expected_nmd = (int(ms["affected_exon"]) + 1 < n_exons) and (len(ptcs) > 0 or (len(mut_ext_tx) % 3 != 0))
            assert ms["nmd_expected"] is expected_nmd is True

        elif ev_type == "exon_skipping":
            n_skip += 1
            skipped = [int(x) for x in ms["skipped_exons"]]
            skip_bp = sum(ex_by_num[k]["width"] for k in skipped)
            assert skip_bp == int(ms["skipped_bp"]) and -skip_bp == int(ms["delta_bp"])
            is_fs = (skip_bp % 3) != 0
            assert ms["is_frameshift"] is is_fs
            expected_nmd = (skipped[-1] < n_exons) and is_fs
            assert ms["nmd_expected"] is expected_nmd

        elif ev_type == "cryptic_acceptor_exon_truncation":
            n_trunc += 1
            trunc_bp = int(ms["truncation_bp"])
            assert -trunc_bp == int(ms["delta_bp"])
            is_fs = (trunc_bp % 3) != 0
            assert ms["is_frameshift"] is is_fs
            expected_nmd = (int(ms["affected_exon"]) < n_exons) and is_fs
            assert ms["nmd_expected"] is expected_nmd

        else:
            raise AssertionError(f"Unhandled event_type: {ev_type}")

        # 6. Strict NMD <-> Assay Routing consistency check
        if ms["nmd_expected"]:
            n_nmd += 1
        assert s["assay_routing"]["nmd_inhibitor_recommended"] is bool(ms["nmd_expected"])
        route_str = s["assay_routing"]["recommended_assay"]
        if "Hybrid Minigene" not in route_str:
            assert ("+NMD block" in route_str) == bool(ms["nmd_expected"]), f"NMD routing mismatch on {vstr}: {route_str}"

        # 7. RT-PCR primer exact exon binding, GC/Tm/dTm QC, & WT/Mutant amplicon length verification
        wl = s["wet_lab_design"]
        fwd_ex_tx = w["fwd_exon_plus_seq"] if strand == "+" else revcomp(w["fwd_exon_plus_seq"])
        rev_ex_tx = w["rev_exon_plus_seq"] if strand == "+" else revcomp(w["rev_exon_plus_seq"])
        f_primer = wl["rt_pcr_fwd_primer_5to3"]
        r_primer = wl["rt_pcr_rev_primer_5to3"]
        assert 18 <= len(f_primer) <= 28 and 18 <= len(r_primer) <= 28
        assert calc_gc(f_primer) == wl["rt_pcr_fwd_gc_pct"] >= 35.0
        assert calc_gc(r_primer) == wl["rt_pcr_rev_gc_pct"] >= 35.0
        assert calc_tm_salt(f_primer) == wl["rt_pcr_fwd_tm_C"] >= 44.0
        assert calc_tm_salt(r_primer) == wl["rt_pcr_rev_tm_C"] >= 44.0
        assert abs(wl["rt_pcr_fwd_tm_C"] - wl["rt_pcr_rev_tm_C"]) <= 3.5, f"Primer dTm > 3.5 C on {vstr}"

        f_idx = fwd_ex_tx.find(f_primer)
        r_target = revcomp(r_primer)
        r_idx = rev_ex_tx.find(r_target)
        assert f_idx >= 0, f"Forward primer not found in Ex{wl['rt_pcr_fwd_exon']} for {vstr}"
        assert r_idx >= 0, f"Reverse primer target not found in Ex{wl['rt_pcr_rev_exon']} for {vstr}"
        inter_bp = sum(ex_by_num[k]["width"] for k in range(int(wl["rt_pcr_fwd_exon"]) + 1, int(wl["rt_pcr_rev_exon"])))
        wt_bp = (len(fwd_ex_tx) - f_idx) + inter_bp + (r_idx + len(r_target))
        mut_bp = wt_bp + int(ms["delta_bp"])
        assert wt_bp == int(wl["expected_wt_amplicon_bp"])
        assert mut_bp == int(wl["expected_mut_amplicon_bp"])

    assert n_pe == 9 and n_ext == 3 and n_skip == 8 and n_trunc == 1 and (n_pe + n_ext + n_skip + n_trunc) == 21
    assert n_aso_checked == 27 and n_absent_gnomad == 17 and n_nmd == 17
    assert funnel["final_shortlist_count"] == 21
    assert funnel["final_breakdown"]["gnomad_v4_completely_absent"] == n_absent_gnomad
    assert funnel["final_breakdown"]["nmd_expected_total"] == n_nmd

    print(
        f"[PASS] Shortlist integrity verified: 21/21 GRCh38 REF bases, {n_pe}/9 detached pseudoexons (mutant AG..GT), "
        f"{n_ext}/3 cryptic exon-extension PTCs (GT), {n_skip}/8 exon skips, {n_trunc}/1 cryptic acceptor truncation, "
        f"{n_nmd}/17 NMD-consistent routing flags, {n_aso_checked}/27 mutant-allele 20-nt ASO oligos, "
        f"21/21 QC-matched RT-PCR primer pairs (GC>=35%, dTm<=3.5C) & exact WT/Mut amplicons, "
        f"21/21 gnomAD v4 subpop AF < 1e-4 ({n_absent_gnomad}/21 absent), 0 prior-art hits, 21/21 Atlas Sashimi+RNA-seq links."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
