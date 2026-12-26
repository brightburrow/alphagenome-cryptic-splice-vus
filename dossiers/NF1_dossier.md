# 1-Page Validation Dossier: NF1 (n=3) Never-Assayed Splicing & Pseudoexon VUS

**BrightBurrow Labs** · [brightburrowlabs.com](https://brightburrowlabs.com) · `research@brightburrowlabs.com`  
**Zenodo Concept DOI:** [10.5281/zenodo.25668296](https://doi.org/10.5281/zenodo.25668296) · **GitHub:** [brightburrow/alphagenome-cryptic-splice-vus](https://github.com/brightburrow/alphagenome-cryptic-splice-vus)

*Prepared for UAB Medical Genomics Laboratory (NF1 RNA/cDNA diagnostics) and Children's Tumor Foundation*

> **Non-Commercial Research Use Only & Clinical Safety Notice:** AlphaGenome (`alphagenome` Python SDK v2) and AlphaGenome Atlas AVI outputs are governed by non-commercial research use terms (https://alphagenome.google/terms; GENCODE: https://www.ebi.ac.uk/about/terms-of-use; GTEx: https://gtexportal.org/home/license). All entries below are computational molecular splicing hypotheses prioritized for wet-lab RNA validation—not clinical diagnoses or therapeutic recommendations.

## Pre-Outreach Quality Gates Passed (100% of Listed Variants)
- **Empirical calibration:** Scored against MaveDB *BRCA1* SGE (`n=389`) and ClinVar ≥2-star non-canonical controls (`n=854`) across 20 genes with live tissue-matched AlphaGenome 2, splicing-attributed Atlas AVI, and local bit-exact SpliceAI (5-model) / Pangolin (12-model).
- **All-ancestry rarity:** gnomAD v4 `AF < 1e-4` across *every* ancestry subpopulation (`0` common population polymorphisms).
- **Zero prior art:** `0` exact PubMed hits, `0` LitVar 2 hits, `0` Europe PMC hits, `0` SpliceVarDB hits, pure ClinVar VUS (`0` Conflicting/P/LP/B/LB), and `0` MaveDB SGE or Lam (2026) *SCN1A* overlap.
- **Offline verification:** Every GRCh38 `REF` base, mutant splice dinucleotide (`REF → ALT`), reading frame/PTC/NMD check, QC-matched RT-PCR primer pair (`GC ≥ 35%`, `|ΔTm| ≤ 3.5 °C`), and mutant-allele 20-nt ASO sequence is verified by `./verify.sh`.

## Prioritized Variants & Bench Specifications

| # | Gene / MANE | c.HGVS & GRCh38 | ClinVar (Submitters) | gnomAD v4 | AG2 / AVI / SA / PG | LCL AG2 | Mutant-Allele Mechanism | RT-PCR Primers & Amplicon (WT→Mut) | Minigene Insert | Assay Route | AlphaGenome Atlas |
|---:|---|---|---|---|---|---:|---|---|---|---|---|
| 1 | *NF1* (`ENST00000358273.9`) | `c.3198-330A>G` (`chr17:31231743:A>G`) | [VCV001728732](https://www.ncbi.nlm.nih.gov/clinvar/variation/1728732/) (Ambry Genetics, Baylor Genetics) | ABSENT | 3.58 / 24.3 / 0.99 / 0.80 | 3.75 | 116 bp PE (Ex24->PE->Ex25; FS+3 PTC; NMD) [AA..GT→AG..GT] | Ex24–Ex25: `AGAATACCTGACAGACTGGG` / `ACACCATCTCCTTCTTCAGG` (`153→269 bp`) | `chr17:31231443-31232159` (717 bp) | Patient LCL/PHA-Lymphocyte RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr17:31231743:A%3EG&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr17:31231743:A%3EG&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr17:31231743:A%3EG:SPLICE_JUNCTIONS:junction_UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000196712.20:31230925:31232072,chr17:31231743:A%3EG:RNA_SEQ:UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000196712.20:0:0,chr17:31231743:A%3EG:RNA_SEQ:UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000126861.5:0:0&i=chr17:31094926-31382116) |
| 14 | *NF1* (`ENST00000358273.9`) | `c.7738+22T>C` (`chr17:31356604:T>C`) | [VCV004855823](https://www.ncbi.nlm.nih.gov/clinvar/variation/4855823/) (3billion) | ABSENT | 2.31 / 15.3 / 0.22 / 0.25 | 2.63 | +39 bp Ex52 retention (2 PTC at +30 nt TGA; NMD) [GT→GT] | Ex52–Ex53: `GGCAAGAAATGGAATCAGGG` / `ATGTGGGTGCTGTTGTGATG` (`110→149 bp`) | `chr17:31356210-31356871` (662 bp) | Patient LCL/PHA-Lymphocyte RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr17:31356604:T%3EC&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr17:31356604:T%3EC&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr17:31356604:T%3EC:SPLICE_JUNCTIONS:junction_UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000196712.20:31356582:31356959,chr17:31356604:T%3EC:RNA_SEQ:UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000196712.20:0:0,chr17:31356604:T%3EC:RNA_SEQ:UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000126861.5:0:0&i=chr17:31094926-31382116) |
| 19 | *NF1* (`ENST00000358273.9`) | `c.1527+3A>T` (`chr17:31214588:A>T`) | [VCV004752898](https://www.ncbi.nlm.nih.gov/clinvar/variation/4752898/) (Labcorp Genetics (formerly Invitae), Labcorp) | ABSENT | 1.74 / 24.6 / 0.17 / 0.38 | 1.69 | Ex13 skip (-135 bp in-frame; N-terminal HEAT/Armadillo core, aa 465-509) | Ex12–Ex14: `TGCTGTGTATTGTCACTCGG` / `ATTCTGCTGTACTGCCTTGG` (`284→149 bp`) | `chr17:31214151-31214888` (738 bp) | Patient LCL/PHA-Lymphocyte RT-PCR or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr17:31214588:A%3ET&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr17:31214588:A%3ET&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr17:31214588:A%3ET:SPLICE_JUNCTIONS:junction_UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000196712.20:31214585:31219004,chr17:31214588:A%3ET:RNA_SEQ:UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000196712.20:0:0,chr17:31214588:A%3ET:RNA_SEQ:UBERON:0001323%20gtex%20Nerve_Tibial%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000126861.5:0:0&i=chr17:31094926-31382116) |

## Wet-Lab Assay Feasibility (GTEx v10 & v8 Median TPM + Live LCL Concordance)

| Gene | GTEx v10 Whole Blood | GTEx v8 Whole Blood | GTEx v10 LCL | GTEx v8 LCL | Primary Wet-Lab Route |
|---|---:|---:|---:|---:|---|
| *NF1* | 1.87 TPM | 1.67 TPM | 12.84 TPM | 12.15 TPM | Patient LCL/PHA-Lymphocyte RT-PCR (+NMD block) or Minigene |

## Mutant-Allele 20-nt Steric-Blocking ASO Starting Windows (5'→3' DNA/2'-MOE Equiv.)

*Unmodified DNA–DNA salt-adjusted Tm (50 mM Na+) shown for relative QC ranking; 2'-MOE-PS/PMO chemistries raise RNA-duplex Tm substantially. Windows with `G4=True` (`GGGG`) or low GC (<35%) are flagged explicitly for microwalking.*

| # | Gene / c.HGVS | Target Site | GRCh38 Window | ASO Sequence (5'→3') | GC% | Tm (°C) | Allele-Spec. | G4 Flag |
|---:|---|---|---|---|---:|---:|---|---|
| 1 | *NF1* `c.3198-330A>G` | cryptic_acceptor_junction | `chr17:31231734-31231753` | `TTGAAAATATCTGGGGGAAA` | 35.0 | 40.5 | Yes | FLAG |
| 1 | *NF1* `c.3198-330A>G` | cryptic_donor_junction | `chr17:31231850-31231869` | `TAATACTTACTTTCTACAAA` | 20.0 | 34.4 | No | Clean |
| 1 | *NF1* `c.3198-330A>G` | pseudoexon_core_ESE | `chr17:31231791-31231810` | `TACAATGGGCCCTCTGTATC` | 50.0 | 46.7 | No | Clean |

## Accompanying Visualizations

See [Figure 3B (NF1 c.3198-330A>G Tibial Nerve Sashimi + RNA-seq Co-Plot)](../figures/fig3_crown_jewel_sashimi_rnaseq.png).

---
Full machine-readable JSON/TSV files and `./verify.sh` are available in the root repository ([README.md](../README.md)) and compiled manuscript ([paper/main.pdf](../paper/main.pdf)).
