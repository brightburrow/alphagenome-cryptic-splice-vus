# Third-Party Notices, Data Provenance, and Research-Use Restrictions

## Strict Clinical & Translational Research Framing

All variant predictions, splice-junction deltas, RNA-seq coverage deltas,
RT-PCR primer regions, hybrid minigene insert coordinates, and candidate
steric-blocking antisense oligonucleotide (ASO) target windows in this
repository are **computational molecular/functional hypotheses generated
exclusively for non-commercial biomedical research and experimental laboratory
prioritization**. Nothing in this repository constitutes medical advice,
clinical variant classification, diagnostic testing, or therapeutic
recommendation. Every candidate variant requires independent wet-lab RNA
validation (minigene or patient-derived RT-PCR) and formal clinical curation
(e.g., ClinGen VCEP / ACMG-AMP guidelines) before any clinical interpretation.

## Upstream Models & Public Databases

1. **AlphaGenome (`alphagenome` Python SDK v2) & AlphaGenome Atlas (AVI)**
   - **Restriction:** **Non-commercial research use only**; outputs may not be
     used to train competing machine-learning models.
   - Terms of Use: https://alphagenome.google/terms
   - Atlas Portal: https://deepmind.google.com/science/alphagenome/atlas
   - Reference: Avsec et al., *Nature* (2026), DOI `10.1038/s41586-025-10014-0`;
     Cheng et al., *medRxiv* (2026), DOI `10.64898/2026.09.16.26363192`.
2. **GENCODE v46 / EMBL-EBI & Ensembl REST API**
   - Terms of Use: https://www.ebi.ac.uk/about/terms-of-use
   - MANE Select v1.x canonical transcripts (Morales et al., *Nature* 2022,
     DOI `10.1038/s41586-022-04558-8`).
3. **ClinVar (NCBI)**
   - Snapshot: `variant_summary.txt.gz` (`Last-Modified: Mon, 21 Dec 2026
     14:04:30 GMT`, SHA-256
     `7b4da8d74cd17ae08ea0d03d145b98116afdb540c48df309022e7392c58fe9b2`).
   - Terms: https://www.ncbi.nlm.nih.gov/home/about/policies/
4. **MaveDB (`urn:mavedb:00000097-0-2`, BRCA1 SGE)**
   - Source: Findlay et al., *Nature* (2018), DOI `10.1038/s41586-018-0461-z`.
5. **gnomAD v4 (Broad Institute)**
   - Terms (ODC Open Database License / CC0): https://gnomad.broadinstitute.org/terms
   - Reference: Chen et al., *Nature* (2024), DOI `10.1038/s41586-023-06045-0`.
6. **GTEx Portal API v2 (`gtex_v10` / GENCODE v39 and `gtex_v8` / GENCODE v26)**
   - Terms of Use: https://gtexportal.org/home/license
   - API Documentation: https://gtexportal.org/home/documentationPage#gtexApi
   - Reference: GTEx Consortium, *Science* (2020), DOI `10.1126/science.aaz1776`.
7. **UCSC Genome Browser REST API (`hg38`, `phyloP100way`, `phastCons100way`)**
   - Terms: https://genome.ucsc.edu/conditions.html
8. **SpliceAI & Pangolin Open-Source Weights (Baseline Comparisons)**
   - SpliceAI: Jaganathan et al., *Cell* (2019), DOI `10.1016/j.cell.2018.12.015`.
   - Pangolin: Zeng & Li, *Genome Biology* (2022), DOI `10.1186/s13059-022-02664-4`.
9. **Literature & Prior-Art Audit Databases**
   - NCBI PubMed / LitVar 2, Europe PMC, OpenAlex, CrossRef, Zenodo, SpliceVarDB.
