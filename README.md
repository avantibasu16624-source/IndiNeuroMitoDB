# IndiNeuroMitoDB v1.0: Curated Database of Indian Neurological Mitochondrial DNA Variants

**IndiNeuroMitoDB** is a population-contextualized, clinically curated repository of **195 strictly Indian-verified mitochondrial DNA (mtDNA) variants** associated with neurological and neuro-ophthalmic disorders—including **Leber Hereditary Optic Neuropathy (LHON)**, **MELAS**, **Leigh Syndrome**, **Madras Motor Neuron Disease (MMND)**, **mitochondrial parkinsonism**, and **spinocerebellar ataxia**.

## Why IndiNeuroMitoDB?
Global mtDNA repositories (e.g., MITOMAP, HmtDB) lack Indian regional granularity and frequently conflate benign South Asian macro-haplogroup polymorphisms (**M, R, and U** sub-lineages) with pathogenic mutations. Every variant in **IndiNeuroMitoDB v1.0** is:
1. **Mapped strictly to the rCRS (`NC_012920.1`)** in standardized HGVS nomenclature.
2. **Verified against Indian clinical cohorts** (excluding affiliation-only foreign cohorts, review noise, and nuclear cDNA misparses).
3. **Contextualized with South Asian population baselines** (`gnomAD v3.1 SAS` homoplasmic/heteroplasmic allele frequencies and Indian macro-haplogroup flags).
4. **Annotated with ClinGen Mitochondrial VCEP ACMG/AMP frequency criteria** (`BA1`, `BS1`, `PM2_Supporting`) and *in silico* predictors (`APOGEE`, `CADD`, `MitoTIP`).

## Current Release (`v1.0.0`)
* **`IndiNeuroMitoDB_v1.0_COMPLETE_NO_BLANKS.csv`**: 195 strictly Indian-verified neuro-mtDNA variants (including 48 South Indian MMND variants curated from NIMHANS/CCMB cohorts, PMID: 23419391).
* **Reproducible Curation Pipeline**: `audit_tiers.py`, `build_variant_master.py`, `integrate_mmnd_release.py`, and `finalize_complete_db.py`.

## Data Dictionary (16 Columns)

| Column | Description |
| :--- | :--- |
| `Variant_rCRS` | Standardized HGVS mitochondrial coordinate relative to rCRS (`NC_012920.1`) |
| `Locus` | Official HGNC mitochondrial gene symbol (e.g., `MT-ND4`, `MT-TK`, `MT-TL1`) |
| `Region_Type` | Functional classification (`Protein-Coding`, `tRNA`, `rRNA`, `Control Region`) |
| `Neuro_Phenotype` | Reported Indian neurological/neuro-ophthalmic condition(s) |
| `MITOMAP_Status` | Confirmed pathogenic vs. reported polymorphism / novel cohort status |
| `ClinGen_VCEP_Call` | ClinVar / ClinGen Mitochondrial VCEP clinical significance call |
| `gnomAD_SAS_Homoplasmic_AF` | South Asian (SAS) homoplasmic allele frequency in gnomAD v3.1 chrM |
| `gnomAD_SAS_Heteroplasmic_AF` | South Asian (SAS) heteroplasmic allele frequency in gnomAD v3.1 chrM |
| `Indian_Haplogroup_Flag` | PhyloTree macro-haplogroup (`M`, `R`, `U`) or sub-lineage polymorphism flag |
| `InSilico_Score` | Pathogenicity prediction (`APOGEE`/`CADD` for coding; `MitoTIP` for tRNAs) |
| `ClinGen_mtDNA_Codes` | Preliminary ClinGen ACMG/AMP population frequency codes (`BA1`, `BS1`, `PM2_Supporting`) |
| `Indian_Clinical_Note` | Cohort counts, amino acid change, haplogroup background, and clinical notes |
| `IndiGenomes_AF` | Healthy Indian population allele frequency reference field |
| `Heteroplasmy_Tissue` | Tested tissue and mutant load percentage where reported |
| `Indian_Cohort_Origin` | Regional/institutional origin within India (e.g., North India, South India, Eastern India) |
| `PMID_or_DOI` | Supporting PubMed ID(s) or DOI(s) |
