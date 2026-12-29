# bhagesh-h/methylarray: Output

## Introduction

This document describes the output produced by the pipeline. The MultiQC report and the HTML analysis report summarise the results at the end of the run.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

With `--preprocessing parallel`, every method has its own folder (`minfi/`, `sesame/`, `enmix/`, `combined/`) with the directories below; `preprocessing/`, `meqtl/`, `references/`, `pipeline_info/` and the QC of the preprocessing and of ewastools (`qc/`) stay at the top level, and `comparison/` holds the [comparison of the methods](#comparison-of-the-preprocessing-methods).

## Pipeline overview

- [Preprocessing](#preprocessing): one HDF5-backed SummarizedExperiment with the preprocessed arrays
- [Preprocessing QC](#preprocessing-qc): per-array QC statistics of the preprocessing method, with the sample metadata
- [Sample QC](#sample-qc): control metrics, sex check, SNP genotypes and one status per array
- [Probe filtering](#probe-filtering): filtered data for analysis, one row per CpG and one row per probe, with the probe attrition
- [Cell composition](#cell-composition): blood cell-type fractions per array
- [Methylation QTLs](#methylation-qtls): CpGs with a cis-meQTL from a supplied meQTL table, with `--meqtl`
- [Epigenetic clocks](#epigenetic-clocks): clock estimates, age acceleration clock coverage and genotype-robust clocks per array
- [Exploratory analysis](#exploratory-analysis): control-probe PCs, PCA of the methylation data and its associations with technical and biological variables
- [Association models](#association-models): epigenome-wide association results per model of `--models`
- [Differentially methylated regions](#differentially-methylated-regions): DMRcate, dmrff and consensus regions per model
- [Gene set enrichment](#gene-set-enrichment): GO, KEGG and MSigDB enrichment, and KnowYourCG genomic context enrichment, of the significant CpGs per model
- [DNA methylation scores](#dna-methylation-scores): smoking, alcohol, BMI and IL-6 scores per array
- [Clocks, scores and cell fractions](#clocks-scores-and-cell-fractions): their agreement, their relation to the cell fractions, the batches and the phenotypes, and quartile groups of acceleration
- [GEO submission files](#geo-submission-files): processed matrix, signal intensities and a sample table, when `--export_geo` is set
- [Comparison of the preprocessing methods](#comparison-of-the-preprocessing-methods): where the results of the methods agree, with `--preprocessing parallel`
- [Reference resources](#reference-resources): the sesameData cache and the probe annotation, when `--save_reference` is set
- [Analysis report](#analysis-report): one HTML report of the run
- [MultiQC](#multiqc): report with the QC and result summaries and software versions
- [Pipeline information](#pipeline-information): execution reports and parameters

### Preprocessing

- `preprocessing/<method>/<method>_se/`, where `<method>` is the value of `--preprocessing` (`minfi` by default)
  - `assays.h5`: the assays, stored on disk.
  - `se.rds`: the SummarizedExperiment that refers to `assays.h5` by a relative path.

With `--preprocessing combined`, `preprocessing/sesame/` also holds the SeSAMe result whose masks were applied, and `qc/sesame/` its QC table.

Load the directory in R, wherever it has been copied to:

```r
se <- HDF5Array::loadHDF5SummarizedExperiment("preprocessing/minfi/minfi_se")
```

Rows are probes (EPIC v2 probe IDs such as `cg00000029_TC21`; `rowData(se)$cpg_id` holds the CpG name without the suffix) and columns are arrays, sorted by sample name. Arrays marked `exclude` in the samplesheet are not included. Assays:

| Assay            | Content                                                                                                                                                                                                                       |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `beta`           | Beta values after preprocessing; values failing detection or the bead count (and the SeSAMe quality mask for `sesame` and `combined`) are `NA`                                                                                |
| `beta_unmasked`  | The same beta values without masking, for methods that need complete data                                                                                                                                                     |
| `detp`           | Detection p-values: from the non-specific signal for `minfi` and `enmix` (`--minfi_detection`), SeSAMe pOOBAH for `sesame` and `combined`                                                                                     |
| `meth`, `unmeth` | Methylated and unmethylated intensities: after `prepSesame` for `sesame`, after Noob for every `--minfi_norm`, after ENmix background and RELIC correction (before quantile normalisation and RCP) for `enmix` and `combined` |

`colData(se)` holds the samplesheet metadata and the QC statistics described below. `metadata(se)` records the platform, the preprocessing method, its settings and the software versions.

### Preprocessing QC

- `qc/<method>/<method>_qc.tsv`: one row per array with the samplesheet metadata (`sample`, Sentrix ID, position, row and column, plate, well, batch, reported sex and age, replicate group) followed by:
  - `platform`: the array platform
  - for `sesame`: `prep`, the `prepSesame` code used; for `minfi`, `enmix` and `combined`: `method` and `normalisation`
  - `predicted_sex`: sex predicted by SeSAMe `inferSex`, or with the minfi `getSex` rule
  - `num_masked`, `frac_masked`: probes set to `NA` in `beta`
  - for `sesame`: the SeSAMe QC statistics from `sesameQC_calcStats` on the raw signal: detection (`frac_dt`, by probe type), intensity (`mean_intensity`, in-band and out-of-band means), channel and dye bias (`RGratio`, `RGdistort`, Infinium I channel switches) and the beta distribution (`mean_beta`, `frac_meth`, `frac_unmeth`, `frac_na`)
  - for `minfi`, `enmix` and `combined`: `x_med` and `y_med` (median chrX and chrY copy number used for the sex call), `median_log2_meth` and `median_log2_unmeth` (minfi `getQC`), `frac_detected`, `num_low_beads`, `bisulfite_intensity` and `enmix_low_quality` (ENmix `QCinfo` flag, reported only)

### Sample QC

- `qc/sample_qc.tsv`: one row per samplesheet row, including excluded arrays:
  - `status`: `PASS`, `FLAG`, `FAIL`, `REPLICATE` or `EXCLUDED`
  - `reasons`: why an array was flagged or failed, separated by `;`
  - `frac_detected`: fraction of probes with a detection p-value at or below `--detection_pval`
  - `reported_sex`, `predicted_sex_<method>` (from the preprocessing), `predicted_sex_ewastools` and `sex_check` (`match`, `mismatch`, `inconsistent` when the predictions disagree, `not_reported`, `not_predicted`)
  - `sex_x`, `sex_y`: normalised X and Y chromosome intensities
  - `snp_outlier`: ewastools SNP outlier score
  - `relatives`: arrays called identical or first-degree relatives from the SNP genotypes (see `ewastools_relatedness.tsv.gz`); reported only, the status is set by the identity conflicts
  - `inferred_donor`: donor number from the SNP genotypes; technical replicates share a number
  - `replicate_group`, `failed_controls`
  - `genotype_result` (with `--genotypes`): the comparison with the external genotypes, see `ewastools_genotype_concordance.tsv`
  - `ctrl_*` (with ewastools): the 21 Illumina BeadArray Controls Reporter metrics, also tested against the principal components
- `qc/sample_qc_retained.txt`: the arrays with status `PASS` or `FLAG`, one per line. Later steps use these arrays.
- `qc/ewastools/` (not with `--skip_ewastools`)
  - `ewastools_qc.tsv`: per array, the 21 Illumina BeadArray Controls Reporter metrics (`ctrl_*`), the metrics below Illumina's thresholds (`failed_controls`), X and Y intensities, the ewastools sex prediction, the SNP outlier score, the number of SNP probes, the inferred donor, whether the array is part of an identity conflict, and its related arrays (`relatives`, for example `B (identical); C (first-degree)`).
  - `ewastools_controls.tsv.gz`: raw intensities of every control probe in both channels: one row per probe and channel (`channel`, `group`, `name`), one column per array. The non-negative controls are the input of the control-probe PCs (see [Exploratory analysis](#exploratory-analysis)).
  - `ewastools_snp_summary.tsv`: per array, from the SNP probes: the sex used (reported, or predicted where none is reported), the SNP outlier score, the share of heterozygous calls at the autosomal SNPs and at the SNPs that behave as X-chromosome SNPs (men almost never heterozygous), the highest share of identical autosomal genotypes with any other array (near 1: the same person), the number of autosomal and X-like SNPs, and the number of SNPs left out because almost every donor reads as heterozygous (`snps_left_out`). No genotypes are written.
  - `ewastools_snp_histograms.tsv`: counts of the autosomal SNP probe betas and of the pairwise genotype agreement, in bins of 0.02, for the report.
  - `ewastools_relatedness.tsv.gz`: every pair of arrays below the SNP outlier threshold, from the autosomal SNP genotypes without the SNPs left out (see [docs/usage.md](usage.md#snp-probes-that-do-not-genotype)): the SNPs called in both (`snps`), the mean and variance of identity by state (alleles shared per SNP, 0 to 2; the omicsPrint plot), the log10 likelihood ratios against unrelated for identical (`lod_identical`) and first-degree pairs (`lod_first_degree`, the better of parent-offspring and full siblings), the `relation` (`identical`, `first-degree`, `unrelated`, or `too few SNPs` below 20) and whether the samplesheet expects the same donor (`expected_same_donor`, same `replicate_group`). A pair is related when its likelihood ratio exceeds 60 times the number of pairs, which keeps the chance of any false call at or below 5%.
  - `ewastools_relatedness_summary.tsv`: the arrays and SNPs used, the number of pairs, the log10 threshold, the expected log10 likelihood ratio of a true first-degree pair (below the threshold, most relatives are missed: with the 60 or so SNP probes of the array this is the usual case, while identical pairs are always detected), and the counts of identical pairs, identical pairs from different expected donors, first-degree pairs and replicate pairs that are not identical.
  - `ewastools_genotype_concordance.tsv` (with `--genotypes`): per array, the `expected` individual, the SNPs called in both (`snps`), the share of identical genotypes (`agreement`), the log10 likelihood ratio of the same person against an unrelated one (`lod`), the individual that matches (`best_match`, with its `best_agreement` and `best_lod`) and the `result` (see [docs/usage.md](usage.md#external-genotypes)).
  - `ewastools_snp_conflicts.tsv`: pairs of arrays whose genotypes contradict the samplesheet: arrays from the same `replicate_group` with different genotypes, or arrays from different donors with the same genotypes. Each pair has its genotype agreement (0 to 1); pairs in the same `group` form one connected conflict.

How the status is set:

| Status      | Reason                                                                                                                                                                                                                                                                                                                             |
| ----------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `FAIL`      | IDAT files that cannot be read, or a red and a green file from different arrays (the other columns are empty); more than `--max_undetected_fraction` of probes undetected; every sex prediction contradicts the reported sex; SNP outlier score above `--snp_outlier_threshold`; bisulfite conversion failed in both probe designs |
| `FLAG`      | control metrics below Illumina's thresholds; sex predictions disagree with each other; X and Y intensities between the male and female clusters; genotype conflict between the arrays or with `--genotypes`                                                                                                                        |
| `PASS`      | none of the above                                                                                                                                                                                                                                                                                                                  |
| `REPLICATE` | another array of the same `replicate_group` is analysed instead (`--replicate_handling one_per_donor`)                                                                                                                                                                                                                             |
| `EXCLUDED`  | `exclude` set in the samplesheet; the array was not processed                                                                                                                                                                                                                                                                      |

### Probe filtering

- `probe_filter/`
  - `<method>_filtered_se/`: the arrays with QC status `PASS` or `FLAG` and the probes that passed every filter, as an HDF5-backed SummarizedExperiment. With the default `--replicate_probe_strategy mean`, rows are CpGs (`cg########`, the mean of the replicate probes; `rowData` column `n_probes`); with `legacy` the same over the EPIC v1 probes, with `best` one probe per CpG, with `none` rows are probe IDs. Assays: `beta` (failed values `NA`), `mvalue` (log2 of beta / (1 - beta), with beta clipped to [1e-4, 1 - 1e-4]) and `beta_unmasked`. `rowData` has the position, design, gene and CpG island context and the EPIC v1 and 450K IDs.
  - `<method>_filtered_attrition.tsv`: probes removed at each step (`removed`), probes left (`remaining`), and probes carrying each reason in any order (`n_with_reason`). The `report_only_*` rows count flagged probes that were kept.
  - `<method>_filtered_snp_like.tsv`: autosomal CpGs whose betas fall into three groups like the genotypes of a SNP, tested with at least 50 arrays: arrays at low, middle and high methylation (`n_low`, `n_middle`, `n_high`), the gaps between the groups, the frequency of the methylated allele if the groups are genotypes, and the p-value for Hardy-Weinberg proportions (`hwe_p`; a very small value speaks against a SNP, and CpGs with P < 1e-6 are at the end of the table). `<method>_filtered_snp_like_histogram.tsv` has the number of arrays per beta bin for the six with the most common variant.
  - `<method>_filtered_exclusions.tsv.gz`: every removed probe with the step that removed it (`first_reason`), all reasons that apply, and its undetected and masked fractions.

The filters, in order: rs, nv and control probes; non-CG probes; probes without an hg38 position; chrX and chrY (kept with `--keep_sex_chr`); detection failure in more than `--probe_fail_fraction` of arrays; other masked values (bead count, quality mask) in more than `--bead_fail_fraction` of arrays; the SNP mask of `--snp_mask`; the Zhou general mask; cross-hybridisation (`--crosshyb_filter`). Manifest position mismatches (Peters et al. 2024 `MismatchPos`), poor titration (Zhou) and, when their lists are given, Illumina's flagged and mapping-inaccuracy probes are report-only: counted in the `report_only_*` rows of the attrition table, never removed. CpGs that look like a SNP are report-only too, unless `--remove_snp_like` removes them.

### Cell composition

Only with `--tissue blood` (default).

- `cell_composition/cell_fractions.tsv`: one row per array that passed QC:
  - `lineage_B`, `lineage_CD4T`, `lineage_CD8T`, `lineage_NK`, `lineage_Mono`, `lineage_Gran`: the six lineages summed from the 12-type estimate (Gran: neutrophils, eosinophils, basophils)
  - `mdnlr`: the methylation-derived neutrophil-to-lymphocyte ratio (Koestler et al. 2017), granulocytes over B, CD4 T, CD8 T and NK cells, a marker of systemic inflammation
  - `cent12_*`: EpiDISH RPC fractions for the 12 types of `cent12CT` (naive and memory B, CD4 T and CD8 T cells, regulatory T cells, NK cells, monocytes, neutrophils, eosinophils, basophils)
  - `dhs7_*`: fractions for the 7 types of `centDHSbloodDMC`, for comparison with earlier studies (left out when its coverage is below `--min_reference_coverage`)
  - `sum_cent12`, `sum_dhs7`: sum of the fractions of each reference
  - `idol_*` (not with `--skip_idol`): fractions of the six IDOL cell types (CD8T, CD4T, NK, Bcell, Mono, Neu), Houseman constrained projection
- `cell_composition/cell_fractions_reference_coverage.tsv`: for each reference, the number of reference CpGs, the ones left out by reason (`sex_chromosome`: left out on purpose, also when the data keep chrX and chrY, because X inactivation can mimic a cell-type signal; `not_on_array`: not measured by EPIC v2; `removed_by_filter`: removed by the probe filter), the CpGs found and how many of them only through their EPIC v1 or 450K ID, the coverage of the autosomal reference CpGs, the missing values set to the CpG median, and the status (`ok`, or `warn` below 98%; the run stops when `cent12CT` is below `--min_reference_coverage`; the other references are then skipped with the status `fail: skipped`).
- `cell_composition/cell_fractions_idol_agreement.tsv`: each cent12CT lineage against the matching IDOL cell type: Spearman rho and mean difference (lineage minus IDOL). Granulocytes include eosinophils and basophils, IDOL neutrophils do not.

Reference-free components (with `--tissue other`, or `--refactor`):

- `cell_composition/refactor_components.tsv`: the ReFACTor components per array, used by models with `@refactor`. Only the `sample` column with fewer than ten arrays.
- `cell_composition/refactor_associations.tsv`: each component against age, batch, plate, predicted sex and the cell lineages (linear regression: R-squared, adjusted R-squared and P). The rows with component `all` give the share of a numeric variable that all components explain together.
- `cell_composition/refactor_sites.tsv`: the CpGs the components come from, with the share of their variance that the first components of the whole data explain.
- `cell_composition/refactor_summary.tsv`: the arrays, CpGs and components, the effects removed before, and the share of variance on the components.

### Methylation QTLs

- `meqtl/meqtl_cpgs.tsv` (with `--meqtl`): the EPIC v2 CpGs with a cis-meQTL in the supplied table: the name in the table, the number of SNPs, and the strongest SNP with its P and effect.
- `meqtl/meqtl_cpgs_summary.tsv`: rows read, cis rows, rows below `--meqtl_p`, CpGs in the table and CpGs matched on the array.

### Epigenetic clocks

Not with `--skip_clocks`.

- `clocks/clocks.tsv`: one row per array that passed QC, with the reported age (`age`) and one column per clock of `--clocks`. With at least six reported ages, `eaa_<clock>` holds the age acceleration (residual of the clock on age) of the clocks that estimate age, and, with at least 12 such arrays, `ieaa_<clock>` the cell-adjusted age acceleration (also adjusted for the `cent12CT` lineages other than granulocytes; not the cell types of Horvath's IEAA).
- `clocks/clocks_coverage.tsv`: for each clock, its CpGs, how many are in the data after the probe filter (`present`), how many have a common SNP (minor allele frequency 1% or more) at the CpG or extension base (`snp_cpgs`), how many are present only under their EPIC v1 or 450K ID (`present_by_legacy_id`), the share present (`share_present`), the share of the absolute published weights on these CpGs (`share_weight`; empty for clocks without weights per CpG), whether the share present is below `--min_clock_coverage` (`low_coverage`), the values that failed detection and were set to the CpG mean (`filled_values`), and notes.
- `clocks/clocks_robust.tsv` (with `--meqtl`): the same columns as `clocks.tsv`, from the clocks computed with the CpGs that have a common SNP or a cis-meQTL held at their mean over the arrays (genotype-robust clocks). Compare their accelerations with those of `clocks.tsv`, not their ages. `clocks_coverage.tsv` then also gives the clock CpGs held per clock (`robust_removed`).
- `clocks/clocks_weights.tsv`: for each clock that is a weighted sum of CpGs (not the principal-component clocks or epiTOC2), every CpG with its gene, published weight, SD of its beta value in these arrays, standardised weight (weight times SD, in the clock's units per SD of methylation; sorted by its size) whether it has a common SNP, and, with `--meqtl`, whether it has a cis-meQTL (`meqtl`).

### Exploratory analysis

- `exploration/pca_ctrl_pcs.tsv`: the control-probe principal components kept (`--n_ctrl_pcs`) per array, used as covariates by models with `@ctrlpcs`. Only the `sample` column without ewastools.
- `exploration/ancestry_pcs.tsv` (not with `--skip_ancestry`): the genetic ancestry components kept (`--n_ancestry_pcs`) per array, used as covariates by models with `@ancestry`. Only the `sample` column when fewer than 10 arrays passed QC.
- `exploration/ancestry_pcs_variance.tsv`: share of variance per ancestry component (up to 10), the cumulative share, and whether the component is a covariate.
- `exploration/ancestry_pcs_summary.tsv`: the arrays, SNP CpGs and rs probes used, and the covariates the SNP CpGs were residualised for.
- `exploration/ancestry_pcs_associations.tsv`: each ancestry component against the DNA plate, BeadChip, Sentrix row, sex, age, the cell lineages and, when the phenotype table has one, an `ancestry`, `ethnicity` or `race` column (linear regression: R-squared and P). Technical variables should explain little.
- `exploration/pca_ctrl_pca_variance.tsv`: share of the control-probe variance per component, the cumulative share, and whether predicted sex was removed from the control probes before the PCA (`sex_removed`; when both sexes have at least two arrays).
- `exploration/pca_scores.tsv`: the tested principal components (`--n_pcs`) of the most variable CpGs per array.
- `exploration/pca_variance.tsv`: share of variance per component, the cumulative share, and whether the component was tested.
- `exploration/pca_outliers.tsv`: per array the robust Mahalanobis distance on PC1 and PC2 (each centred on its median and scaled by its MAD) and `pca_outlier` (`TRUE` above the chi-square 0.999 quantile with 2 degrees of freedom). Report only: flagged arrays stay in the analysis. Needs at least 5 arrays.
- `exploration/variance_partition.tsv.gz` (not with `--skip_variance_partition`): for each of the `--variance_partition_cpgs` most variable CpGs, the percentage of its variance explained by each variable and the residual.
- `exploration/variance_partition_summary.tsv`: per variable, its effect type (random or fixed), the median, mean and 90th percentile of the percentage over the CpGs, the CpGs above 10%, the arrays and CpGs used, and the model formula; a `note` says why it did not run (fewer than 10 arrays with complete variables).
- `exploration/pca_associations.tsv`: one row per variable and component: the variable group (`technical`, `control metrics`, `biological`, `phenotype`), the test (linear regression for numeric variables, Kruskal-Wallis for categorical ones), the number of arrays, R-squared, adjusted R-squared (corrected for the number of levels of a categorical variable) and the p-value. Technical variables: plate, batch, Sentrix ID and row, detected fraction, control-probe PCs. Control metrics: the Illumina BeadArray Controls Reporter metrics of ewastools (`control: <metric>`), as ChAMP's `champ.SVD` does with the internal controls. Biological variables: predicted sex, reported age and the cell lineages; every phenotype column is tested too.

The MultiQC report shows the associations as a heatmap of -log10 P, the variance per component, and PC1 against PC2 coloured by predicted sex.

### Association models

Only with `--models`.

- `ewas/ewas_summary_meqtl.tsv` (with `--meqtl`): per model and contrast, the tested CpGs and the CpGs at FDR < 0.05 with a cis-meQTL, their shares, the odds ratio and Fisher's exact P. Hits with a cis-meQTL are candidates for genetic confounding.
- `ewas/ewas_summary_comparison.tsv`: every pair of tested model contrasts: hits of each at FDR < 0.05, shared hits, the share of the first contrast's hits found by the second, the share of shared hits with the same direction, Fisher's odds ratio and P of the overlap against chance, and the Pearson correlation of the t statistics over all CpGs and over the hits of either.
- `ewas/ewas_summary_cells.tsv` (not with `--skip_cell_ewas`): one row per model and blood cell lineage: CpGs at FDR < 0.05 within the lineage, with higher and lower methylation, genomic lambda, the median fraction of the lineage, its `status` (`ok`, or `unreliable` with the reason: median fraction below 5% or lambda above 1.3) and the top CpG.
- `ewas/ewas_summary.tsv`: one row per model and contrast: status (`tested`, or why not), complete cases, CpGs tested, genomic lambda before and after bacon, bacon inflation and bias, CpGs at FDR < 0.05, at `--p_epigenome_wide` and at `--p_suggestive` (raw, and after bacon), `correction` (the statistics that define the hits, `--ewas_correction`), the hits at FDR < 0.05 with higher and with lower methylation (`hits_higher`, `hits_lower`) and the top CpG by these statistics, and `design_flags`, the design checks of the model that were flagged (see `ewas_<model>_design_check.tsv`). With more than one tested model or contrast: `meff`, the effective number of independent tests across them (Galwey 2009, from the correlation of their t statistics over the CpGs), `p_study_wide` (`--p_epigenome_wide` / Meff) and `hits_study_wide`, the CpGs below it.
- `ewas/<model>/`
  - `ewas_<model>_stats.tsv.gz`: every CpG: `cpg_id`, position and gene context, `contrast`, `logfc_m` and `se_m` (coefficient and standard error on the M-value scale, per unit of the transformed trait or for the level against the reference), `delta_beta` (the same coefficient on beta values), moderated `t`, `p_value`, `fdr` (Benjamini-Hochberg), `p_bacon` and `fdr_bacon` (after bacon correction of bias and inflation), `mean_beta` and `n`. CpGs with too few values for the model are not in the table (see [docs/usage.md](usage.md#association-models)).
  - `ewas_<model>_top.tsv`: the 1,000 CpGs with the smallest P per contrast (after bacon, unless `--ewas_correction none`).
  - `ewas_<model>_cells.tsv.gz`: the cell-type-specific association of every CpG (not with `--skip_cell_ewas`; header only when the model has a categorical trait with more than two levels or no cell fractions). The CellDMC design of EpiDISH (Zheng et al. 2018) models beta values on the six blood cell lineages, the trait times each lineage and the other covariates of the model, without an intercept; one row per CpG and lineage with `estimate` (change in beta within the lineage per unit of the trait, or between the groups), `se`, `t`, `p_value` (ordinary t-test, as CellDMC), `fdr` (Benjamini-Hochberg within the lineage) and `lineage_status`. Lineages with a median fraction below 5% or a genomic lambda above 1.3 are `unreliable`: with small fractions the interaction estimate is unstable and can give thousands of hits even for traits without a hit in the main model. Treat their hits as artefacts.
  - `ewas_<model>_design_check.tsv`: association of the trait with plate and Sentrix row (`confounded` below P = 0.01), the variance inflation factor of each design column (`collinear` above 10), and every numeric covariate against the trait (Spearman rho for a continuous trait, R-squared otherwise); methylation-derived covariates (cell fractions, control-probe and ancestry PCs, DNA methylation scores, PCs) are flagged `follows the trait` below P = 0.001, because adjusting for an axis that the trait drives can absorb its association.
  - `ewas_<model>_characteristics.tsv`: the arrays of the model described by trait group (binary or categorical trait) or overall (continuous trait): the number of arrays, mean (SD) of numeric covariates and n (%) of categorical ones, with a Kruskal-Wallis or Fisher's exact P between the groups. Aggregates only: counts from 1 to 4 are shown as `<5`.
  - `ewas_<model>_missing.tsv`: the arrays per combination of missing model variables (`missing`, separated by semicolons; empty for arrays with every value), after the subset and before complete cases are taken.
  - `ewas_<model>_top_values.tsv`: the 10th, 25th, 50th, 75th and 90th percentile of the beta values of the 8 CpGs with the smallest P, per trait group (a continuous trait is cut into up to five groups of equal size). Groups with fewer than 10 arrays are left out.
  - `ewas_<model>_sensitivity.tsv` and `ewas_<model>_sensitivity_cpgs.tsv.gz` (model key `sensitivity`): per contrast and fit, the hits of the model, of the other fit and of both, the share kept, the share with the same direction, the median ratio of the effects and the correlation of t; and the t statistics of both for every hit and every 100th other CpG.
  - `ewas_<model>_strata.tsv` (model key `stratify_by`): arrays, lambda and hits of every stratum and of the meta-analysis. `ewas_<model>_strata_top.tsv` has the estimates of the top 12 CpGs in every stratum.
  - `ewas_<model>_meta.tsv.gz`: the meta-analysis of every CpG: number of strata, `effect` and `se` on M-values, `delta_beta`, P and FDR, Cochran's `q` with `heterogeneity_p`, `i_squared` (0 to 1), `direction` (one sign per stratum, `?` when missing) and `fdr_main`, the FDR of the main model.
  - `strata/ewas_<model>_<stratum>.tsv.gz`: effect, standard error, P and number of arrays of every CpG in one stratum, for a meta-analysis with other studies; empty for CpGs with too few values in the stratum.
  - `ewas_<model>_dose.tsv` (model key `dose`): the hits against the measure outside the reference group: change per standard deviation, P and FDR over the hits, and whether the direction is the one of the trait.
  - `lookup_<model>_sets.tsv`: the hits among the CpGs of every clock, score and set of `--cpg_sets`, for all hits and for those with higher and lower methylation: counts, share of the hits, odds ratio with its confidence interval, P and FDR.
  - `lookup_<model>_external.tsv` and `lookup_<model>_external_cpgs.tsv.gz` (with `--external_ewas`): direction, correlation and replication per external study, and the CpGs in both studies.
  - `lookup_<model>_eqtm.tsv` and `lookup_<model>_eqtm_summary.tsv` (with `--eqtm`): the hits with an expression pair and the expression expected with the trait, and their number against all tested CpGs.
  - `lookup_<model>_eqtm_genes.tsv` (with `--eqtm`): for every gene of the table, its tested CpGs and how many are hits.
  - `lookup_<model>_celltypes.tsv` (with `--cell_type_reference`): the hits that differ by more than 0.2 between two purified cell types, for all hits and by direction. `share_expected` is the share among all tested CpGs with the same mean methylation (steps of 0.1); the odds ratio and P compare the hits with those CpGs. `main_cell_type` is the type that most often lies apart from the others.
  - `lookup_<model>_celltypes_levels.tsv` and `lookup_<model>_celltypes_cpgs.tsv` (with `--cell_type_reference`): quantiles of the methylation in every cell type, for all tested CpGs and for the hits, and the values of every hit.
  - `ewas_<model>_resolved.json`: the model with its covariate tokens expanded, the number of complete cases, every array left out with its reason, and the bias and inflation that bacon estimated per contrast.
  - `ewas_<model>_summary.json`: the per-model values of `ewas_summary.tsv`, and `sparse_cpgs`, the CpGs left out because they have too few values.

### Differentially methylated regions

Only with `--models`, and not with `--skip_dmr`. Every model gets a folder; for a model that was not tested or has `skip_dmr: true` the tables are empty and the summary says why.

- `dmr/<model>/`
  - `dmr_<model>_dmrcate.tsv`: DMRcate regions per contrast: position, number of CpGs, minimum smoothed FDR, Stouffer, harmonic mean FDR and Fisher P, maximum and mean delta-beta, and the genes of the CpGs in the region.
  - `dmr_<model>_dmrff.tsv`: dmrff regions per contrast at Bonferroni-adjusted P < 0.05 with at least `--dmr_min_cpgs` CpGs: position, number of CpGs, combined estimate (M-value scale), SE, z, P, adjusted P and genes.
  - `dmr_<model>_consensus.tsv` and `.bed`: regions found by both methods that overlap and change in the same direction. Regions found by one method only are in the method tables and have lower confidence.
  - `dmr_<model>_summary.json`: the number of CpGs, CpGs at FDR < 0.05 and regions per method and contrast, or why the analysis did not run.

### Gene set enrichment

Only with `--models`, and not with `--skip_enrichment`. Every model gets a folder; for a model that was not tested or has `skip_enrichment: true` the table is empty and the summary says why.

- `enrichment/<model>/enrichment_<model>.tsv`: one row per collection, contrast and gene set: `collection` (`GO`, `KEGG`, or the GMT file name such as `h.all.v2025.1.Hs`), `set` (GO or KEGG identifier, or gene set name), `term`, `ontology` (GO only: BP, CC, MF), `n` (genes in the set), `de` (genes with a significant CpG, weighted for CpGs in several genes), `p_value` and `fdr`, sorted by P.
- `enrichment/<model>/kycg_<model>.tsv` (not with `--skip_kycg`): KnowYourCG genomic context enrichment, one row per contrast, query (`all`, `higher`, `lower` methylation), knowledgebase (`database`) and feature (`set`): `log2_or` (log2 odds ratio; `Inf` or `-Inf` when every or no query probe is in the set), `p_value`, `fdr` (within the knowledgebase), `overlap` (query probes in the set), `query_probes`, `set_probes`.
- `enrichment/<model>/kycg_<model>_summary.json`: significant and tested CpGs per contrast and whether each query ran.
- `enrichment/<model>/enrichment_<model>_summary.json`: significant and tested CpGs per contrast, whether enrichment ran, why a collection did not run (for example KEGG without network access), and `kegg`: the KEGG release or last update, the date it was retrieved and the number of pathways.
- `enrichment/<model>/egenes_<model>.tsv` and `egenes_<model>_summary.json` (with `--eqtm`): enrichment of the genes whose expression goes with a hit, with the same columns as `enrichment_<model>.tsv`, against the genes of the table with a tested CpG. P-values below 1e-10 are given as 1e-10, the limit of the numerical method. The summary has the number of genes and of names without an Entrez ID.

### DNA methylation scores

The first three files not with `--skip_dnam_scores`, the others only with `--cpg_signatures`.

- `dnam_scores/dnam_scores.tsv`: one row per array that passed QC, one column `dnam_<score>` per score of `--dnam_scores`: the weighted sum of the beta values of the score's CpGs present on the array. Higher values mean more smoking, alcohol, BMI or IL-6 as predicted from methylation; the scale is that of the published weights, so compare scores within a study.
- `dnam_scores/dnam_scores_weights.tsv`: for each score, every CpG present with its weight, the SD of its beta value and the standardised weight.
- `dnam_scores/dnam_scores_coverage.tsv`: per score, its CpGs, how many are in the data (and how many only under their EPIC v1 or 450K ID), the share present, the values that failed detection and were set to the CpG mean, and the reference.
- `dnam_scores/cpg_signatures.tsv`: one row per array that passed QC, one column `sig_<signature>` per signature with a CpG in the data.
- `dnam_scores/cpg_signatures_summary.tsv`: per signature, its CpGs, how many are in the data and pass the probe filter, and the test whether they vary together, for `version` `all` (as measured) and `cells held`: `coherence` (mean correlation of the pairs), mean and 95% range of the matched random sets, `p_value`, and `share_above_null`, the share of arrays above the 99th percentile of the random sets (0.01 by chance).
- `dnam_scores/cpg_signatures_cpgs.tsv`: every CpG of a signature in the data with its weight or direction, mean beta value and `r_with_others`, its correlation with the mean of the other CpGs of the signature.

### Clocks, scores and cell fractions

Not with both `--skip_clocks` and `--skip_dnam_scores`. Only aggregates are written, never values of single arrays. Acceleration is a clock's residual on reported age; with cells held, it is also adjusted for the cell lineages other than granulocytes. Phenotype columns with more than two numeric values are continuous, columns with two values binary (reference `no`, `0`, `false` or the first in sort order); other columns and columns with fewer than 20 values are left out. P-values are adjusted with Benjamini-Hochberg (`q`).

- `biomarkers/biomarkers_agreement.tsv`: Spearman correlation of every pair of accelerations and scores.
- `biomarkers/biomarkers_cells_measures.tsv`: Spearman correlation of each EpiDISH cell lineage with each acceleration and score.
- `biomarkers/biomarkers_cells_phenotypes.tsv`: each cell lineage against age, sex and every phenotype, with age and sex held: the estimate in SD of the fraction per SD of a continuous trait, or with a binary one. `mdNLR` is the logarithm of the neutrophil-to-lymphocyte ratio.
- `biomarkers/biomarkers_batch.tsv`: each acceleration and score against the DNA plate, the BeadChip and the Sentrix row (adjusted R-squared and F-test).
- `biomarkers/biomarkers_phenotypes.tsv`: each acceleration (without reported ages only DunedinPACE) and score against every phenotype, plain, with cells held, with the ancestry components held (`ancestry held`), with the covariates of `--clock_covariates` held (`covariates held`: difference in SD from a linear model, or partial Spearman correlation) and, when some analysed arrays have a borderline SNP outlier score, without them (`low contamination`): Spearman correlation for a continuous phenotype, difference in SD between the groups of a binary one (t-test).
- `biomarkers/biomarkers_sex.tsv` (with at least 20 men and 20 women by reported sex): the tests of the clocks and scores (`set` is `measure`; with the covariates held when there are any) and of the cell fractions (`cell`) in all arrays, in men, in women, and the difference, men minus women (`stratum`). Measures are scaled in all arrays, so the estimates of the sexes have the same unit. The difference compares the two separate models: Welch's t for estimates in SD, Fisher's z for rank correlations. `q` is computed within each stratum, for the measures also within each trait.
- `biomarkers/biomarkers_sex_groups.tsv`: the 10th, 25th, 50th, 75th and 90th percentile of every measure (in SD, not adjusted) by sex and group of the phenotype, the thirds of a continuous one. Groups of fewer than 10 arrays are left out.
- `biomarkers/biomarkers_outcomes.tsv` (with `--phenotype_types`): each typed phenotype as the outcome of every acceleration, score and cell value, with age and the covariates of the clock tests held (sex too for the cells). `estimate` is a ratio per SD of the measure with its 95% confidence interval; `model` and `effect` name the regression and the kind of ratio; `events` counts the arrays with the event or above zero; `p_assumption` is the test of proportional hazards. `q` is computed within each phenotype and model, the cells apart. Tests with fewer than 20 arrays or fewer than 10 events, and models that do not converge, are left out.
- `biomarkers/biomarkers_survival.tsv`: Kaplan-Meier curves by third of the four measures with the smallest P per follow-up phenotype, at 50 regular times while at least five arrays are at risk.
- `biomarkers/biomarkers_mediation.tsv` (with `--mediation`): for every model and stratum the effect through the mediator (ACME), the direct effect (ADE), the total and the share mediated, with percentile bootstrap intervals. Continuous variables are in SD; effects on an outcome with two values are differences in probability. `q` is computed over the models within each stratum and effect. `note` says why a model was not fitted.
- `biomarkers/biomarkers_genotypes.tsv` (with `--snp_associations`): the effect per methylated allele of every SNP probe on every acceleration and score (`estimate`, in SD), with sex, age and ancestry components held; `carriers` counts the arrays with the rarer allele, `q` is computed over all tests, and `detectable` is the smallest effect found with a power of 80%. `biomarkers_genotypes_summary.tsv` has the numbers of SNPs and tests and the covariates held. The genotypes themselves are not written to the output folder.
- `biomarkers/biomarkers_ancestry.tsv` (with the ancestry components): Spearman correlation of each acceleration and score with each genetic ancestry component; the phenotype associations with the components held are the `ancestry held` version of `biomarkers_phenotypes.tsv`.
- `biomarkers/biomarkers_robust.tsv` (with `--meqtl`): Spearman correlation of each clock acceleration with the one of the genotype-robust clock; the phenotype associations with the robust accelerations are the `genotype-robust` version of `biomarkers_phenotypes.tsv`.
- `biomarkers/biomarkers_missing.tsv` (with `--phenotypes`): the arrays per combination of missing phenotypes (`missing`, separated by semicolons; empty for arrays with every phenotype).
- `biomarkers/biomarkers_contamination.tsv` (with ewastools): Spearman correlation of the ewastools SNP outlier score with each acceleration and score on the analysed arrays, with the robust cutoff (median plus three MADs of the score) and the number of arrays above it. Contamination with another person's DNA pulls beta values towards the middle and can bias clocks; these arrays pass QC (their score is below `--snp_outlier_threshold`), so the `low contamination` version of the phenotype table shows whether they change the results.
- `biomarkers/biomarkers_quartiles.tsv`: for each acceleration, the bottom quarter (decelerated), middle half (normal) and top quarter (accelerated): the median of every characteristic (percentage for binary ones), its mean z per group, and a trend test across the ordered groups with the covariates of `--clock_covariates` held (a linear model of the group number on a binary characteristic, a partial Spearman correlation for a continuous one; Kendall's tau without covariates).

### GEO submission files

Only with `--export_geo`. For the arrays that passed sample QC, following the GEO rules for methylation arrays.

- `geo/geo_processed_matrix.tsv.gz`: `ID_REF`, then per array the normalised beta value of the preprocessing route (without detection masking) and `<array> Detection Pval`.
- `geo/geo_signal_intensities.tsv.gz`: `ID_REF`, then per array `<array> Unmethylated signal` and `<array> Methylated signal` (unnormalised, read from the IDAT files with minfi `preprocessRaw`) and `<array> Detection Pval`.
- `geo/geo_samples.tsv`: array name, red and green IDAT file names, Sentrix fields and the processing description, as a start for the GEO metadata sheet. No phenotype columns.

Columns are named after the samplesheet sample names. Rename them before submission if they identify participants, and submit the IDAT files themselves as raw data.

### Comparison of the preprocessing methods

With `--preprocessing parallel`. All tables use the arrays that every method analyses. Beta values are compared at the CpGs that every method keeps, and in an array at those measured with every method.

- `comparison/report/methods_comparison.html`: the comparison as an HTML report, with its figures in `comparison/report/figures/`.
- `comparison/multiqc/multiqc_report.html`: the overview, the agreement of the pairs and one table per model.
- `comparison/methods_overview.tsv`: per method the arrays, the arrays that fail with this method alone, probes and CpGs kept, and the agreement of the replicate arrays: root mean square difference (`replicate_rmse`), Spearman correlation and intraclass correlation (`icc_median`, `icc_share_above_0.75`, from five or more people with replicates).
- `comparison/methods_pairs.tsv`: per pair of methods the median agreement of an array and of a CpG, also of the CpGs with an SD of at least 0.05, the share of CpGs that differ by more than 0.05 on average, and the arrays with the same QC status.
- `comparison/methods_arrays.tsv`: per array and pair the Spearman correlation, the root mean square difference and the mean difference.
- `comparison/methods_cpgs.tsv.gz`: per CpG the mean, the SD, the lowest correlation over the arrays between any two methods and the largest mean absolute difference. Use it to check whether a CpG depends on the preprocessing.
- `comparison/methods_cpg_variability.tsv`: the agreement of the CpGs by their SD. A CpG that hardly varies has a low correlation even when the methods agree.
- `comparison/methods_cpg_sets.tsv` and `methods_probes.tsv`: CpGs by the methods that keep them, and the probes removed per filter step.
- `comparison/methods_replicates.tsv`: per method the agreement of every pair of replicate arrays, at the same probes.
- `comparison/methods_qc.tsv`: per array the QC status, the detected fraction and the predicted sex from each method.
- `comparison/methods_measures.tsv` and `methods_values.tsv`: per cell fraction, clock, acceleration and score the paired difference between two methods with the limits of agreement (Bland and Altman 1986), the correlations and a paired t-test with Bonferroni correction, and the values behind them.
- `comparison/ewas/`, per model of `--models`:
  - `methods_ewas_<model>_methods.tsv`: CpGs tested, lambda and hits per method.
  - `methods_ewas_<model>_pairs.tsv`: correlation of the effects and of the t-statistics, hits of either and both methods, hits with the same direction and P < 0.05 in the other method, and the overlap of the 100 CpGs with the smallest P.
  - `methods_ewas_<model>_hits.tsv.gz`: every CpG that is a hit with any method, with its effect and P-value from all of them.

Agreement is not accuracy: the methods read the same intensities. The replicates show precision only.

### Reference resources

- `references/` (only with `--save_reference`)
  - `probe_annotation.tsv.gz`: one row per probe with the Peters et al. 2024 manifest columns and the Zhou mask flags used by the probe filter. Pass it to `--probe_annotation` to skip building it.
  - `probe_annotation_summary.tsv`, `probe_annotation_resources.tsv`: probes per flag, and the source files with their MD5 checksums.
  - `sesame_cache/` (`sesame` and `combined` routes): ExperimentHub cache with the sesameData resources for the platform. Pass it to `--sesame_cache` to run without network access.
  - `kycg_cache/` and `kycg_resources.tsv` (with models, not with `--skip_kycg`): the KnowYourCG knowledgebases in an ExperimentHub cache, and their ExperimentHub IDs and MD5 checksums. Pass the folder to `--kycg_cache` for runs without network access.
  - `cell_type_reference.tsv.gz` and `cell_type_reference_samples.tsv` (with models and `--cell_type_reference`): mean beta value per CpG and purified cell type, and the samples per type. Pass the first file to `--cell_type_reference` in later runs.
  - `sesame_resources.tsv` (`sesame` and `combined` routes): title, ExperimentHub ID, cached file and MD5 checksum of each resource.

### Analysis report

Not with `--skip_report`.

- `report/methylarray_report.html`: a self-contained HTML report (Quarto) of the run. It shows aggregates and plots, not individual phenotype values; parts of steps that did not run are left out.
  - Summary: the main results, each with a link to its section, and the main settings of the run.
  - Samples: QC status with the flagged and failed arrays, sex check, SNP genotypes, relatedness and genetic ancestry.
  - Probes: the probes removed per filter step, and an UpSet plot of the reasons they share.
  - Cell composition: the lineage fractions and their comparison with the IDOL reference.
  - Clocks and scores: agreement with the reported age, age acceleration, methylation scores, the CpGs measured, the largest weights, the CpGs that clocks share and those with a SNP, a removed probe or an association, and with `--meqtl` the genetic influence.
  - Clocks, cells and phenotypes: agreement of the clocks and scores, cell fractions, batches, phenotypes, quartile groups of acceleration, missing phenotypes, ancestry and contamination.
  - Sources of variation: principal components with what they follow, and the variance partition.
  - Association models: overview, design checks and comparison of the models, then one section per model with its arrays, associations (Manhattan plots, volcano and QQ plot, the CpGs with the smallest P per direction), genomic context of the hits, cell types, regions, gene sets and KnowYourCG features.
  - Methods: the analysis steps with references, software versions and limitations.
- The contents on the left open for the part being read. The search box above them marks every match and opens the table or tab that holds it. Tables are closed until their name is clicked, or all at once with the buttons below the search box. Figures that belong together are tabs, are vector graphics (or 300 dpi images when they hold many points) and are numbered.
- `report/figures/`: every figure of the report as a 300 dpi PNG and a vector PDF, named by its number and description (for example `figure_34_<model>_cpgs_with_higher_and_lower_methylation.pdf`), for use in papers and slides.

### MultiQC

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

The general statistics table shows, for every array, the QC status, the sex check, the SNP outlier score (with ewastools), and from the preprocessing route the percentage of detected and masked probes and the predicted sex, with the median log2 methylated intensity (minfi-based routes) or the mean intensity and red/green ratio (`sesame`). The Sample QC status table lists the reasons for every `FLAG` and `FAIL`, and the Sex check plot shows the X and Y intensities coloured by reported sex. Further sections follow the pipeline order: the SNP genotype table, the related and replicate pairs (SNP relatedness), the genetic ancestry components, probe attrition, cell composition and its agreement with IDOL, the meQTL table (with `--meqtl`), clock coverage and the clock values over the arrays (violin plot), score coverage and values, the agreement of the accelerations and scores and their relation to the cell fractions, the phenotypes, the ancestry components, the SNP outlier score and the technical batches, the PCA associations, variance and PC1 against PC2 (with the PCA outliers named), the variance partition, the association summary (with the hits that have a cis-meQTL and the flagged design checks), the cell-type-specific hits per model and lineage, the regions per DMR method, and one table of the top gene sets and KnowYourCG sets per model. The report also lists the software versions of every step and a methods description with references. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

- `pipeline_info/`
  - Nextflow reports: `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`, `execution_trace_<timestamp>.txt` and `pipeline_dag_<timestamp>.html`.
  - Pipeline reports: `pipeline_report.html` and `pipeline_report.txt`, only when `--email` or `--email_on_fail` is set.
  - Software versions of every task: `methylarray_software_mqc_versions.yml`.
  - Parameters of the run: `params_<timestamp>.json`.

The Nextflow reports help to troubleshoot a run and record the launch command, run times and resource usage of every task.
