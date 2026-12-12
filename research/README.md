# Developmental redistribution of RNA dosage after maternal IG-TRE deletion at the mouse Dlk1–Dio3 domain

Robin Gounder and Samuel Schmidt · DLK1 manuscript 5 · 12 December 2026

This is a secondary analysis of published measurements. The earlier four papers are unchanged. The source experiments, transmission effects, developmental differences and viability rescue belong to the original investigators. This paper compares coding and noncoding responses on a common scale, reconstructs the adult allelic contributions, quantifies a necessary condition on population weights and evaluates two rescue designs.

## Reproduce the analysis

Use Python 3.11 with the packages in requirements.txt. Run **python -B replay.py** from this folder. This makes a clean temporary copy of the workbooks, sequence and variant inputs and Python scripts, regenerates 26 derived tables and seven figures, checks the source rows and compares the output with this edition. The original renders used Arial. A change in installed fonts can affect pixel comparisons.

For a new analysis run macro.py, extend.py, mixture.py, contrast.py, benchmark.py, pairing.py, check.py, audit.py, figures.py and verify_graphs.py in that order inside source_data. The first six update computed results, the next two check them independently by cell and the last two draw all figures and check the exported PDF coordinates against the tables. Use python -X utf8 -B for each file on Windows.

## Data provenance

Original article and source data by A. Weinberg-Shukron, F. L. Dearden, A. Moreno-Barriga, L. T. N. New, M. Müller, R. C. Rancourt, C. A. Edwards and A. C. Ferguson-Smith. [Regulatory mechanisms of maternal imprinting at the murine Dlk1–Dio3 domain](https://doi.org/10.1038/s41467-026-77129-4), Nature Communications 17, 9353 (2026). Source workbook 41467_2026_77129_MOESM4_ESM.xlsx.

Earlier genetic comparison by A. Weinberg-Shukron, R. Ben-Yair, N. Takahashi, M. Dunjić, A. Shtrikman, C. A. Edwards, A. C. Ferguson-Smith and Y. Stelzer. [Balanced gene dosage control rather than parental origin underpins genomic imprinting](https://doi.org/10.1038/s41467-022-32144-z), Nature Communications 13, 4391 (2022). Source workbook 41467_2022_32144_MOESM4_ESM.xlsx.

The two original workbooks are supplied unchanged with attribution under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The tabular analyses, illustrations and interpretation in this package are new. No original figures are reproduced. The original investigators have not been asked to endorse this interpretation.

The Dlk1 primer check uses Supplementary Table 4 of the 2026 article, the local mm10 chromosome 12 interval [109452800, 109463800) in fetal_clone_reference.fa and a local subset of the Mouse Genomes Project REL-1505 SNP panel in fetal_postnatal_cast_variants.tsv. The variant table stores zero-based coordinates and the original European Bioinformatics Institute catalog URL. The manuscript and assay_map.tsv use one-based inclusive coordinates. These reference files also underpin the DLK1 transcript analyses. They are separate from the two CC BY workbooks. A local match cannot establish genome-wide specificity or amplification efficiency.

## Data guide

| Article | Inputs in source_data |
| --- | --- |
| Figure 1 and Table 1 | eight_panels.tsv, panel_estimates.tsv, contrasts.tsv, contributions.tsv, sensitivity.tsv, effects.tsv |
| Figure 2 and Figure S1 | eight_panels.tsv, panel_estimates.tsv, animal_values.tsv, effects.tsv |
| Figure 3 | parent_rows.tsv, parent_comparison.tsv, assay_map.tsv, pairing.tsv |
| Figure 4 | mixture.tsv, witness.tsv, curves.tsv, stress.tsv |
| Figure 5 | rescue_animals.tsv, rescue.tsv, earlier_values.tsv, earlier_estimates.tsv |
| Figure S2 | growth_source.tsv, growth.tsv, triples.tsv |
| Row and assay checks | matching_bounds.tsv, adult_audit.tsv, denominator.tsv, cross_stage.tsv |

EB and AB mean embryonic and adult brain. EL and AL denote liver at the corresponding stages. The suffix p specifies paternal transmission. All other panels in eight_panels.tsv use maternal transmission. NC is the geometric mean of Gtl2, Rian and Mirg. R is the paper's Q, the ratio of Dlk1 to NC. Expression is relative to the source assays. The expression and allelic columns in animal_values.tsv are not molecule counts. The pat and mat fields use percentages. The paternal and maternal signals are scaled products. Positive values of the contribution difference favor the coding term. Direct and split refer to total or allele-separated Dlk1 in the mixture calculation.

The geometric panel intervals in the article use panel_estimates.tsv and contrasts.tsv. The parental estimates use effects.tsv and cross_stage.tsv. Separate scripts use different deterministic bootstrap seeds, which can produce small Monte Carlo differences in overlapping summaries. The point estimates agree. The 27 TSV files in source_data comprise one variant input and 26 computed tables. In parent_rows.tsv, mat_ fields are fractions, M_ fields use RNA signal and maternal and paternal give the two ratios with a maternal noncoding denominator. In pairing.tsv standard errors are in log2 units and the outer limits are folds. The primary growth comparison uses the first 15 of 17 rows in growth_source.tsv. The final two rows enter only the replication of the ranking convention of the original workbook.

## Figure review

Figure 1b and Figure 5a express each ratio relative to the geometric mean of the corresponding wild-type samples. Summary marks sit beside individual measurements. Figure 2b preserves both coordinates in the two scatterplots with age-specific log ranges. A callout identifies the two overlapping observations. Figure 3c uses the denominator adjustment in parent_comparison.tsv. Figure 4 distinguishes the paired estimates even when the bounds coincide. Figure 5b gives the exact rounded values on a diverging scale and Figure 5c adds the available E15.5 intervals. Supplementary Figure S1 gives both sample sizes per comparison. Supplementary Figure S2 uses common bins and a common frequency scale.

The verifier uses the dimensions of the supplied vector drawings. Run it after figures.py. If changing a figure's physical dimensions or axis limits, update the corresponding expected transformation in verify_graphs.py. Each point count describes a display, so numbers across plots cannot be added to count unique animals.
