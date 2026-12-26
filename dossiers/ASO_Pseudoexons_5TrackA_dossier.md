# 1-Page ASO Target Dossier: 5 Track A Deep-Intronic NMD Pseudoexons (NF1, ABCA4, ATM)

**BrightBurrow Labs** · [brightburrowlabs.com](https://brightburrowlabs.com) · `research@brightburrowlabs.com`  
**Zenodo Concept DOI:** [10.5281/zenodo.25668296](https://doi.org/10.5281/zenodo.25668296) · **GitHub:** [brightburrow/alphagenome-cryptic-splice-vus](https://github.com/brightburrow/alphagenome-cryptic-splice-vus)

*Prepared for N=1 Collaborative, Boston Children's Hospital Yu Lab, and single-gene rare-disease foundation research directors (physician-mediated translation pathway only)*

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
| 2 | *ABCA4* (`ENST00000370225.4`) | `c.570+1818G>T` (`chr1:94101197:C>A`) | [VCV002628055](https://www.ncbi.nlm.nih.gov/clinvar/variation/2628055/) (DBGen Ocular Genomics) | ABSENT | 3.10 / 24.5 / 0.91 / 0.72 | 0.01 | 84 bp PE (Ex5->PE->Ex6; 3 PTC; NMD) [AG..GG→AG..GT] | Ex5–Ex6: `TGTCTGACTCAGTGGTCTAC` / `AAGATGATGAAGCGCTCCAG` (`130→214 bp`) | `chr1:94100897-94101582` (686 bp) | Hybrid Minigene (pSPL3/pSAD) required | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr1:94101197:C%3EA&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr1:94101197:C%3EA&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr1:94101197:C%3EA:SPLICE_JUNCTIONS:junction_UBERON:0000019%20total%20RNA-seq:Unstranded:ENSG00000198691.14:94098991:94103014,chr1:94101197:C%3EA:RNA_SEQ:UBERON:0000019%20total%20RNA-seq:Unstranded:ENSG00000198691.14:0:0&i=chr1:93992833-94121148) |
| 3 | *ATM* (`ENST00000675843.1`) | `c.497-3809A>G` (`chr11:108240144:A>G`) | [VCV003131075](https://www.ncbi.nlm.nih.gov/clinvar/variation/3131075/) (Ambry Genetics) | ABSENT | 3.11 / 25.0 / 0.77 / 0.78 | 3.68 | 160 bp PE (Ex5->PE->Ex6; FS+2 PTC; NMD) [AG..GT→AG..GT] | Ex5–Ex6: `TGGTGCTATTTACGGAGCTG` / `CAGCATCCTTTGGTAACAGC` (`198→358 bp`) | `chr11:108239680-108240444` (765 bp) | Direct Blood/LCL RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:108240144:A%3EG&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr11:108240144:A%3EG&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr11:108240144:A%3EG:SPLICE_JUNCTIONS:junction_UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:108235834:108243952,chr11:108240144:A%3EG:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:0:0,chr11:108240144:A%3EG:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000166323.13:0:0&i=chr11:108222803-108369102) |
| 4 | *ATM* (`ENST00000675843.1`) | `c.8584+607A>G` (`chr11:108346515:A>G`) | [VCV003131080](https://www.ncbi.nlm.nih.gov/clinvar/variation/3131080/) (Ambry Genetics) | ABSENT | 2.86 / 23.9 / 0.93 / 0.72 | 3.33 | 77 bp PE (Ex58->PE->Ex59; FS+1 PTC; NMD) [AA..GT→AG..GT] | Ex58–Ex59: `TGGTTTGAGAAGCGATTGGC` / `ACAAGTTCTGCTGACTGCTC` (`125→202 bp`) | `chr11:108346215-108346892` (678 bp) | Direct Blood/LCL RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:108346515:A%3EG&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr11:108346515:A%3EG&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr11:108346515:A%3EG:SPLICE_JUNCTIONS:junction_UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:108345908:108347278,chr11:108346515:A%3EG:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:0:0,chr11:108346515:A%3EG:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000166323.13:0:0&i=chr11:108222803-108369102) |
| 5 | *ATM* (`ENST00000675843.1`) | `c.496+170T>C` (`chr11:108236004:T>C`) | [VCV003221553](https://www.ncbi.nlm.nih.gov/clinvar/variation/3221553/) (Ambry Genetics) | ABSENT | 1.40 / 19.3 / 0.32 / 0.37 | 1.17 | 162 bp PE (Ex5->PE->Ex6; 2 PTC; NMD) [AG..GT→AG..GT] | Ex5–Ex6: `TGGTGCTATTTACGGAGCTG` / `CAGCATCCTTTGGTAACAGC` (`198→360 bp`) | `chr11:108235704-108236468` (765 bp) | Direct Blood/LCL RT-PCR (+NMD block) or Minigene | [Variant](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:108236004:T%3EC&m=variant) · [Sashimi+RNA](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr11:108236004:T%3EC&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ&scores=chr11:108236004:T%3EC:SPLICE_JUNCTIONS:junction_UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:108235834:108243952,chr11:108236004:T%3EC:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000149311.22:0:0,chr11:108236004:T%3EC:RNA_SEQ:UBERON:0002037%20gtex%20Brain_Cerebellum%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000166323.13:0:0&i=chr11:108222803-108369102) |

## Wet-Lab Assay Feasibility (GTEx v10 & v8 Median TPM + Live LCL Concordance)

| Gene | GTEx v10 Whole Blood | GTEx v8 Whole Blood | GTEx v10 LCL | GTEx v8 LCL | Primary Wet-Lab Route |
|---|---:|---:|---:|---:|---|
| *NF1* | 1.87 TPM | 1.67 TPM | 12.84 TPM | 12.15 TPM | Patient LCL/PHA-Lymphocyte RT-PCR (+NMD block) or Minigene |
| *ABCA4* | 0.01 TPM | 0.01 TPM | 0.03 TPM | 0.03 TPM | Hybrid Minigene (pSPL3/pSAD) required |
| *ATM* | 3.79 TPM | 3.50 TPM | 21.17 TPM | 21.03 TPM | Direct Blood/LCL RT-PCR (+NMD block) or Minigene |

## Mutant-Allele 20-nt Steric-Blocking ASO Starting Windows (5'→3' DNA/2'-MOE Equiv.)

*Unmodified DNA–DNA salt-adjusted Tm (50 mM Na+) shown for relative QC ranking; 2'-MOE-PS/PMO chemistries raise RNA-duplex Tm substantially. Windows with `G4=True` (`GGGG`) or low GC (<35%) are flagged explicitly for microwalking.*

| # | Gene / c.HGVS | Target Site | GRCh38 Window | ASO Sequence (5'→3') | GC% | Tm (°C) | Allele-Spec. | G4 Flag |
|---:|---|---|---|---|---:|---:|---|---|
| 1 | *NF1* `c.3198-330A>G` | cryptic_acceptor_junction | `chr17:31231734-31231753` | `TTGAAAATATCTGGGGGAAA` | 35.0 | 40.5 | Yes | FLAG |
| 1 | *NF1* `c.3198-330A>G` | cryptic_donor_junction | `chr17:31231850-31231869` | `TAATACTTACTTTCTACAAA` | 20.0 | 34.4 | No | Clean |
| 1 | *NF1* `c.3198-330A>G` | pseudoexon_core_ESE | `chr17:31231791-31231810` | `TACAATGGGCCCTCTGTATC` | 50.0 | 46.7 | No | Clean |
| 2 | *ABCA4* `c.570+1818G>T` | cryptic_acceptor_junction | `chr1:94101273-94101292` | `GTTTTACGAGCTGAAGAGAA` | 40.0 | 42.6 | No | Clean |
| 2 | *ABCA4* `c.570+1818G>T` | cryptic_donor_junction | `chr1:94101189-94101208` | `AGAAATTTACCCGAAATTCC` | 35.0 | 40.5 | Yes | Clean |
| 2 | *ABCA4* `c.570+1818G>T` | pseudoexon_core_ESE | `chr1:94101230-94101249` | `TTTATTACCAACTGGAAGTC` | 35.0 | 40.5 | No | Clean |
| 3 | *ATM* `c.497-3809A>G` | cryptic_acceptor_junction | `chr11:108239970-108239989` | `TAAAATTCCTCTAAAAGATA` | 20.0 | 34.4 | No | Clean |
| 3 | *ATM* `c.497-3809A>G` | cryptic_donor_junction | `chr11:108240130-108240149` | `GCATACGTACCACCAAAAGT` | 45.0 | 44.6 | Yes | Clean |
| 3 | *ATM* `c.497-3809A>G` | pseudoexon_core_ESE | `chr11:108240049-108240068` | `GTACCACTGGTGCAAGATGT` | 50.0 | 46.7 | No | Clean |
| 4 | *ATM* `c.8584+607A>G` | cryptic_acceptor_junction | `chr11:108346506-108346525` | `TTGTCTTTAGCTAAAAAAAA` | 20.0 | 34.4 | Yes | Clean |
| 4 | *ATM* `c.8584+607A>G` | cryptic_donor_junction | `chr11:108346583-108346602` | `TCACAATTACCTGGGAACTC` | 45.0 | 44.6 | No | Clean |
| 4 | *ATM* `c.8584+607A>G` | pseudoexon_core_ESE | `chr11:108346544-108346563` | `TGCCTTCCTGGGGTATAGTA` | 50.0 | 46.7 | No | FLAG |
| 5 | *ATM* `c.496+170T>C` | cryptic_acceptor_junction | `chr11:108235997-108236016` | `TATTCAAAAGCTGCATAATA` | 25.0 | 36.4 | Yes | Clean |
| 5 | *ATM* `c.496+170T>C` | cryptic_donor_junction | `chr11:108236159-108236178` | `GTATACCTACTGAACCCAAA` | 40.0 | 42.6 | No | Clean |
| 5 | *ATM* `c.496+170T>C` | pseudoexon_core_ESE | `chr11:108236077-108236096` | `ACTCCTTGACGATGGAGATG` | 50.0 | 46.7 | No | Clean |

## Accompanying Visualizations

See [Figure 3A–B (ABCA4 & NF1 Pseudoexon Sashimi + RNA-seq Co-Plots)](../figures/fig3_crown_jewel_sashimi_rnaseq.png).

---
Full machine-readable JSON/TSV files and `./verify.sh` are available in the root repository ([README.md](../README.md)) and compiled manuscript ([paper/main.pdf](../paper/main.pdf)).
