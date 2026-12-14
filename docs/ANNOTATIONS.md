# Annotation definitions

The frozen model uses ten base annotations and derives one missingness indicator for each base annotation that is not complete in the reference table. The published model uses fifteen columns: the ten below plus `alpha_missing`, `cadd_missing`, `log_af_missing`, `hom_count_missing` and `protein_pos_frac_missing`.

| Column | Definition | Source |
|---|---|---|
| `alpha` | AlphaMissense pathogenicity score, 0 to 1 | dbNSFP v4.8a via MyVariant.info |
| `cadd` | CADD PHRED score | dbNSFP v4.8a via MyVariant.info |
| `log_af` | log10 of the global allele frequency, clipped at 1e-8; missing when the allele frequency is missing | gnomAD v4.1 |
| `af_missing` | 1 when the global allele frequency is missing rather than zero | derived |
| `gnomad_absent` | 1 when the variant is absent from gnomAD | gnomAD v4.1 |
| `hom_count` | Homozygote count | gnomAD v4.1 |
| `protein_pos_frac` | Amino-acid position divided by protein length | UniProt / MANE transcript |
| `role_both` | 1 when the gene is annotated as both tumour suppressor and oncogene | CGC-style annotation, frozen at development |
| `role_tsg` | 1 when the gene is annotated as a tumour suppressor | CGC-style annotation, frozen at development |
| `role_oncogene` | 1 when the gene is annotated as an oncogene | CGC-style annotation, frozen at development |

Allele frequency is treated as missing, not zero, when gnomAD returns no record for a well-covered position; `gnomad_absent` carries the absence signal separately. This distinction matters: in the random VUS sample, variants with a missing allele frequency were escalated more often than variants with an observed frequency, and the manuscript reports that as a burden signal rather than as evidence of pathogenicity.

## Rebuilding the annotation tables

The archived tables in `data/` and `results/` are sufficient to check every reported number. Rebuilding them from scratch requires:

1. ClinVar two-star multi-submitter records, retrieved through NCBI E-utilities.
2. dbNSFP fields, retrieved per variant through MyVariant.info (`dbnsfp` section); AlphaMissense scores are stored per transcript and are averaged across transcripts when the field is returned as a list.
3. gnomAD v4.1 frequencies and homozygote counts through the gnomAD GraphQL API (dataset `gnomad_r4`).
4. ENIGMA BRCA1/BRCA2 expert-panel classifications from BRCA Exchange release 76, restricted to single-amino-acid substitutions and to the four classification bins used in the manuscript.

Each retrieval is rate limited; the archived caches in the original working repository are not redistributed here because the upstream resources are versioned and directly downloadable.