# 1-Page Validation Dossier: ABCA4 c.570+1818G>T Deep-Intronic 84 bp Pseudoexon VUS

**BrightBurrow Labs** · [brightburrowlabs.com](https://brightburrowlabs.com) · `research@brightburrowlabs.com`  
**Zenodo Concept DOI:** [10.5281/zenodo.25668296](https://doi.org/10.5281/zenodo.25668296) · **GitHub:** [brightburrow/alphagenome-cryptic-splice-vus](https://github.com/brightburrow/alphagenome-cryptic-splice-vus)

*Prepared for Radboudumc ABCA4 Midigene/ASO Group (Exon 5-6 midigene constructs), DBGen Ocular Genomics / UB (original ClinVar submitter), and Foundation Fighting Blindness*

> **Non-Commercial Research Use Only & Clinical Safety Notice:** AlphaGenome (`alphagenome` Python SDK v2) and AlphaGenome Atlas AVI outputs are governed by non-commercial research use terms (https://alphagenome.google/terms; GENCODE: https://www.ebi.ac.uk/about/terms-of-use; GTEx: https://gtexportal.org/home/license). All entries below are computational molecular splicing hypotheses prioritized for wet-lab RNA validation—not clinical diagnoses or therapeutic recommendations.

## Pre-Outreach Quality Gates Passed (100% of Listed Variants)
- **Empirical calibration:** Scored against MaveDB *BRCA1* SGE (`n=389`) and ClinVar ≥2-star non-canonical controls (`n=854`) across 20 genes with live tissue-matched AlphaGenome 2, splicing-attributed Atlas AVI, and local bit-exact SpliceAI (5-model) / Pangolin (12-model).
- **All-ancestry rarity:** gnomAD v4 `AF < 1e-4` across *every* ancestry subpopulation (`0` common population polymorphisms).
- **Zero prior art:** `0` exact PubMed hits, `0` LitVar 2 hits, `0` Europe PMC hits, `0` SpliceVarDB hits, pure ClinVar VUS (`0` Conflicting/P/LP/B/LB), and `0` MaveDB SGE or Lam (2026) *SCN1A* overlap.
- **Offline verification:** Every GRCh38 `REF` base, mutant splice dinucleotide (`REF → ALT`), reading frame/PTC/NMD check, QC-matched RT-PCR primer pair (`GC ≥ 35%`, `|ΔTm| ≤ 3.5 °C`), and mutant-allele 20-nt ASO sequence is verified by `./verify.sh`.

## Prioritized Variants & Bench Specifications

| # | Gene / MANE | c.HGVS & GRCh38 | ClinVar (Submitters) | gnomAD v4 | AG2 / AVI / SA / PG | LCL AG2 | Mutant-Allele Mechanism | RT-PCR Primers & Amplicon (WT→Mut) | Minigene Insert | Assay Route | AlphaGenome Atlas |
|---:|---|---|---|---|---|---:|---|---|---|---|---|
| 2 | *ABCA4* (`ENST00000370225.4`) | `c.570+1818G>T` (`chr1:94101197:C>A`) | [VCV002628055](https://www.ncbi.nlm.nih.gov/clinvar/variation/2628055/) (DBGen Ocular Genomics) | ABSENT | 3.10 / 24.5 / 0.91 / 0.72 | 0.01 | 84 bp PE (Ex5->PE->Ex6; 3 PTC; NMD) [AG..GG→AG..GT] | Ex5–Ex6: `TGTCTGACTCAGTGGTCTAC` / `AAGATGATGAAGCGCTCCAG` (`130→214 bp`) | `chr1:94100897-94101582` (686 bp) | Hybrid Minigene (pSPL3/pSAD) required | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:94101197:C%3EA&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr1:94101197:C%3EA&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr1:94101197:C%3EA:SPLICE_JUNCTIONS:junction_UBERON:0000019%20total%20RNA-seq:Unstranded:ENSG00000198691.14:94098991:94103014,chr1:94101197:C%3EA:RNA_SEQ:UBERON:0000019%20total%20RNA-seq:Unstranded:ENSG00000198691.14:0:0&i=chr1:93992833-94121148) |

## Wet-Lab Assay Feasibility (GTEx v10 & v8 Median TPM + Live LCL Concordance)

| Gene | GTEx v10 Whole Blood | GTEx v8 Whole Blood | GTEx v10 LCL | GTEx v8 LCL | Primary Wet-Lab Route |
|---|---:|---:|---:|---:|---|
| *ABCA4* | 0.01 TPM | 0.01 TPM | 0.03 TPM | 0.03 TPM | Hybrid Minigene (pSPL3/pSAD) required |

## Mutant-Allele 20-nt Steric-Blocking ASO Starting Windows (5'→3' DNA/2'-MOE Equiv.)

*Unmodified DNA–DNA salt-adjusted Tm (50 mM Na+) shown for relative QC ranking; 2'-MOE-PS/PMO chemistries raise RNA-duplex Tm substantially. Windows with `G4=True` (`GGGG`) or low GC (<35%) are flagged explicitly for microwalking.*

| # | Gene / c.HGVS | Target Site | GRCh38 Window | ASO Sequence (5'→3') | GC% | Tm (°C) | Allele-Spec. | G4 Flag |
|---:|---|---|---|---|---:|---:|---|---|
| 2 | *ABCA4* `c.570+1818G>T` | cryptic_acceptor_junction | `chr1:94101273-94101292` | `GTTTTACGAGCTGAAGAGAA` | 40.0 | 42.6 | No | Clean |
| 2 | *ABCA4* `c.570+1818G>T` | cryptic_donor_junction | `chr1:94101189-94101208` | `AGAAATTTACCCGAAATTCC` | 35.0 | 40.5 | Yes | Clean |
| 2 | *ABCA4* `c.570+1818G>T` | pseudoexon_core_ESE | `chr1:94101230-94101249` | `TTTATTACCAACTGGAAGTC` | 35.0 | 40.5 | No | Clean |

## Accompanying Visualizations

See [Figure 3A (ABCA4 c.570+1818G>T Camera-Type Eye Sashimi + RNA-seq Co-Plot)](../figures/fig3_crown_jewel_sashimi_rnaseq.png).

---
Full machine-readable JSON/TSV files and `./verify.sh` are available in the root repository ([README.md](../README.md)) and compiled manuscript ([paper/main.pdf](../paper/main.pdf)).
