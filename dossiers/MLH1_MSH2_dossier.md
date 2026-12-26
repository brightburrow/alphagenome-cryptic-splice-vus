# 1-Page Validation Dossier: MLH1 (n=3) & MSH2 (n=1) Lynch Syndrome Splicing VUS

**BrightBurrow Labs** · [brightburrowlabs.com](https://brightburrowlabs.com) · `research@brightburrowlabs.com`  
**Zenodo Concept DOI:** [10.5281/zenodo.25668296](https://doi.org/10.5281/zenodo.25668296) · **GitHub:** [brightburrow/alphagenome-cryptic-splice-vus](https://github.com/brightburrow/alphagenome-cryptic-splice-vus)

*Prepared for ClinGen InSiGHT Hereditary Colorectal Cancer / Polyposis VCEP and Lynch RNA diagnostics labs*

> **Non-Commercial Research Use Only & Clinical Safety Notice:** AlphaGenome (`alphagenome` Python SDK v2) and AlphaGenome Atlas AVI outputs are governed by non-commercial research use terms (https://alphagenome.google/terms; GENCODE: https://www.ebi.ac.uk/about/terms-of-use; GTEx: https://gtexportal.org/home/license). All entries below are computational molecular splicing hypotheses prioritized for wet-lab RNA validation—not clinical diagnoses or therapeutic recommendations.

## Pre-Outreach Quality Gates Passed (100% of Listed Variants)
- **Empirical calibration:** Scored against MaveDB *BRCA1* SGE (`n=389`) and ClinVar ≥2-star non-canonical controls (`n=854`) across 20 genes with live tissue-matched AlphaGenome 2, splicing-attributed Atlas AVI, and local bit-exact SpliceAI (5-model) / Pangolin (12-model).
- **All-ancestry rarity:** gnomAD v4 `AF < 1e-4` across *every* ancestry subpopulation (`0` common population polymorphisms).
- **Zero prior art:** `0` exact PubMed hits, `0` LitVar 2 hits, `0` Europe PMC hits, `0` SpliceVarDB hits, pure ClinVar VUS (`0` Conflicting/P/LP/B/LB), and `0` MaveDB SGE or Lam (2026) *SCN1A* overlap.
- **Offline verification:** Every GRCh38 `REF` base, mutant splice dinucleotide (`REF → ALT`), reading frame/PTC/NMD check, QC-matched RT-PCR primer pair (`GC ≥ 35%`, `|ΔTm| ≤ 3.5 °C`), and mutant-allele 20-nt ASO sequence is verified by `./verify.sh`.

## Prioritized Variants & Bench Specifications

| # | Gene / MANE | c.HGVS & GRCh38 | ClinVar (Submitters) | gnomAD v4 | AG2 / AVI / SA / PG | LCL AG2 | Mutant-Allele Mechanism | RT-PCR Primers & Amplicon (WT→Mut) | Minigene Insert | Assay Route | AlphaGenome Atlas |
|---:|---|---|---|---|---|---:|---|---|---|---|---|
| 7 | *MLH1* (`ENST00000231790.8`) | `c.116+573G>A` (`chr3:36994236:G>A`) | [VCV004108562](https://www.ncbi.nlm.nih.gov/clinvar/variation/4108562/) (Ambry Genetics) | ABSENT | 3.29 / 25.4 / 0.96 / 0.88 | 3.35 | 109 bp PE (Ex1->PE->Ex2; FS+0 PTC; NMD) [GG..GT→AG..GT] | Ex1–Ex2: `TGGACGAGACAGTGGTGAAC` / `GGCCTCCCTCTTTAACAATC` (`135→244 bp`) | `chr3:36993936-36994646` (711 bp) | Direct Blood/LCL RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:36994236:G%3EA&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr3:36994236:G%3EA&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr3:36994236:G%3EA:SPLICE_JUNCTIONS:junction_UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000076242.18:36993663:36996618,chr3:36994236:G%3EA:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000076242.18:0:0,chr3:36994236:G%3EA:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000224858.5:0:0&i=chr3:36993225-37050896) |
| 8 | *MLH1* (`ENST00000231790.8`) | `c.1667+519A>T` (`chr3:37040813:A>T`) | [VCV004860103](https://www.ncbi.nlm.nih.gov/clinvar/variation/4860103/) (Ambry Genetics) | ABSENT | 3.01 / 24.9 / 0.84 / 0.58 | 3.28 | 64 bp PE (Ex14->PE->Ex15; FS+1 PTC; NMD) [AG..GA→AG..GT] | Ex14–Ex15: `TCCGGGAGATGTTGCATAAC` / `CGATAACCTGAGAACACCAA` (`170→234 bp`) | `chr3:37040448-37041113` (666 bp) | Direct Blood/LCL RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:37040813:A%3ET&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr3:37040813:A%3ET&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr3:37040813:A%3ET:SPLICE_JUNCTIONS:junction_UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000076242.18:37040294:37042267,chr3:37040813:A%3ET:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000076242.18:0:0,chr3:37040813:A%3ET:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000224858.5:0:0&i=chr3:36993225-37050896) |
| 10 | *MLH1* (`ENST00000231790.8`) | `c.1667+70C>G` (`chr3:37040364:C>G`) | [VCV001777583](https://www.ncbi.nlm.nih.gov/clinvar/variation/1777583/) (Ambry Genetics) | ABSENT | 3.14 / 25.2 / 1.00 / 0.86 | 3.26 | +69 bp Ex14 retention (2 PTC at +2 nt TAA; NMD) [CT→GT] | Ex14–Ex15: `TCCGGGAGATGTTGCATAAC` / `CGATAACCTGAGAACACCAA` (`170→239 bp`) | `chr3:37039936-37040614` (679 bp) | Direct Blood/LCL RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr3:37040364:C%3EG&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr3:37040364:C%3EG&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr3:37040364:C%3EG:SPLICE_JUNCTIONS:junction_UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000076242.18:37040294:37042267,chr3:37040364:C%3EG:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000076242.18:0:0,chr3:37040364:C%3EG:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000224858.5:0:0&i=chr3:36993225-37050896) |
| 13 | *MSH2* (`ENST00000233146.7`) | `c.366+3A>T` (`chr2:47408558:A>T`) | [VCV001733686](https://www.ncbi.nlm.nih.gov/clinvar/variation/1733686/) (Ambry Genetics) | ABSENT | 2.57 / 25.3 / 0.07 / 0.34 | 2.21 | Ex2 skip (-155 bp, FS; NMD) | Ex1–Ex3: `GCGACTTCTATACGGCGCAC` / `TCTGGCCATCAACTGCGGAC` (`357→202 bp`) | `chr2:47408101-47408858` (758 bp) | Patient LCL/PHA-Lymphocyte RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:47408558:A%3ET&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr2:47408558:A%3ET&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr2:47408558:A%3ET:SPLICE_JUNCTIONS:junction_UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000095002.16:47408555:47410093,chr2:47408558:A%3ET:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000095002.16:0:0,chr2:47408558:A%3ET:RNA_SEQ:UBERON:0001157%20gtex%20Colon_Transverse%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000184261.5:0:0&i=chr2:47403066-47663146) |

## Wet-Lab Assay Feasibility (GTEx v10 & v8 Median TPM + Live LCL Concordance)

| Gene | GTEx v10 Whole Blood | GTEx v8 Whole Blood | GTEx v10 LCL | GTEx v8 LCL | Primary Wet-Lab Route |
|---|---:|---:|---:|---:|---|
| *MLH1* | 6.86 TPM | 6.61 TPM | 49.45 TPM | 48.52 TPM | Direct Blood/LCL RT-PCR (+NMD block) or Minigene |
| *MSH2* | 0.56 TPM | 1.36 TPM | 13.64 TPM | 34.55 TPM | Patient LCL/PHA-Lymphocyte RT-PCR (+NMD block) or Minigene |

## Mutant-Allele 20-nt Steric-Blocking ASO Starting Windows (5'→3' DNA/2'-MOE Equiv.)

*Unmodified DNA–DNA salt-adjusted Tm (50 mM Na+) shown for relative QC ranking; 2'-MOE-PS/PMO chemistries raise RNA-duplex Tm substantially. Windows with `G4=True` (`GGGG`) or low GC (<35%) are flagged explicitly for microwalking.*

| # | Gene / c.HGVS | Target Site | GRCh38 Window | ASO Sequence (5'→3') | GC% | Tm (°C) | Allele-Spec. | G4 Flag |
|---:|---|---|---|---|---:|---:|---|---|
| 7 | *MLH1* `c.116+573G>A` | cryptic_acceptor_junction | `chr3:36994228-36994247` | `AGTGCGTCCTCTGAAATAAA` | 40.0 | 42.6 | Yes | Clean |
| 7 | *MLH1* `c.116+573G>A` | cryptic_donor_junction | `chr3:36994337-36994356` | `CTGCACTCACTTTTCCTTCC` | 50.0 | 46.7 | No | Clean |
| 7 | *MLH1* `c.116+573G>A` | pseudoexon_core_ESE | `chr3:36994282-36994301` | `CACAGTTATAAGCTTCAAAA` | 30.0 | 38.5 | No | Clean |
| 8 | *MLH1* `c.1667+519A>T` | cryptic_acceptor_junction | `chr3:37040738-37040757` | `ATTCTCAAAGCTGGGAGGAA` | 45.0 | 44.6 | No | Clean |
| 8 | *MLH1* `c.1667+519A>T` | cryptic_donor_junction | `chr3:37040802-37040821` | `GTCACCTTACCTGTGCTGAT` | 50.0 | 46.7 | Yes | Clean |
| 8 | *MLH1* `c.1667+519A>T` | pseudoexon_core_ESE | `chr3:37040769-37040788` | `TCACTTGGTGGCTGGGGTAG` | 60.0 | 50.8 | No | FLAG |

## Accompanying Visualizations

See [Figure 3D (MSH2 c.366+3A>T Live AlphaGenome 2 Sashimi + RNA-seq Co-Plot)](../figures/fig3_crown_jewel_sashimi_rnaseq.png).

---
Full machine-readable JSON/TSV files and `./verify.sh` are available in the root repository ([README.md](../README.md)) and compiled manuscript ([paper/main.pdf](../paper/main.pdf)).
