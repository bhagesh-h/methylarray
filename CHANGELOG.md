# bhagesh-h/methylarray: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.1.4 - [unreleased]

### `Fixed`

- `EWAS_LIMMA` stopped with "prior.weights contain NA values" when some CpGs have values in only a few arrays, for example with `--probe_filters none` or another filter without the detection step. These CpGs are now left out of the model, and `ewas_<model>_summary.json` counts them (`sparse_cpgs`).
- `stratify_by` gave an estimate for CpGs with values in only a few arrays of a group. These CpGs now have no estimate in that group, and the meta-analysis does not use it.

## v1.1.3 - [2026-12-28]

### `Added`

- The usage guide shows how to record the data lineage of a run: which task, code and input files made an output file.

### `Fixed`

- `-profile conda` and `mamba` stopped at the start when there is no program called `conda`, for example with micromamba only. The check of the conda channels now gives a warning, as intended.
- `VARIANCE_PARTITION` stopped with "Some predictor variables are on very different scales" when the cell fractions vary little between the arrays, which happens in small studies.
- `VARIANCE_PARTITION` fits the model of each CpG from several starting values and keeps the fit with the highest likelihood. Before, a few CpGs could get the share of the wrong variable when there are few arrays or when two variables go together, such as sex and plate.

## v1.1.2 - [2026-12-28]

### `Added`

- `--preprocessing parallel`: `minfi`, `sesame`, `enmix` and `combined` side by side (`--parallel_methods` selects two or more). Every method gets a folder with the full analysis and its reports. `comparison/` holds the agreement of the methods: beta values per array and per CpG, CpGs kept, replicate arrays (root mean square difference, intraclass correlation), sample QC, cell fractions, clocks, scores and the association models, with a report of its own. An array that fails sample QC with one method is left out for all, so every method analyses the same arrays.
- `--genotypes`: the SNP probes of every array compared with the genotypes of the individuals in a VCF file, to find swapped samples (`qc/ewastools/ewastools_genotype_concordance.tsv`, MultiQC). The samplesheet column `genotype_id` names the individual of an array. An array that does not match its individual gets the QC status `FLAG`, with the individual it matches instead. `--snp_annotation_source` is the annotation of the SNP probes.
- Associations in men and in women, and a test of the difference between them, for the clocks, scores and cell fractions against the phenotypes: `biomarkers/biomarkers_sex.tsv`, with report heatmaps. `biomarkers/biomarkers_sex_groups.tsv` holds the quantiles by sex and phenotype group for the box plots of the largest differences.
- `--phenotype_types`: phenotypes tested as outcomes with a model that fits them: `count` (negative binomial), `ordinal` (proportional odds), `conditional` (above zero, and the amount above zero), `survival` (Cox, with survival curves) and `binary` (logistic). Tables `biomarkers/biomarkers_outcomes.tsv` and `biomarkers_survival.tsv`.
- `--mediation` and `--mediation_sims`: causal mediation models named by the user, in all arrays or by sex, with bootstrap intervals (Tingley et al. 2014). Table `biomarkers/biomarkers_mediation.tsv`.
- The methylation-derived neutrophil-to-lymphocyte ratio (Koestler et al. 2017): column `mdnlr` of `cell_fractions.tsv`, tested with the cell lineages (`mdNLR`). The adjusted P-values of the lineages count it as one more test.
- `--clock_covariates`: test the clocks and scores against the phenotypes with covariates held, such as sex, smoking and pack-years. The default is `@sex`. `biomarkers/biomarkers_phenotypes.tsv` gets the version `covariates held`, which the main phenotype figure of the report and MultiQC now show.
- `--min_clock_coverage` (default 0.8): clocks with a smaller share of their CpGs in the data are marked in `clocks_coverage.tsv`, MultiQC and the report. The table also gives the share of the absolute weights on the CpGs present.
- `--minfi_detection` (`nonspecific` or `negative`): the background of the detection p-values of the `minfi` and `enmix` routes.
- `--ewas_correction` (`bacon` or `none`): the statistics that define the hits of the association models.
- `--replicate_handling` (`one_per_donor` or `all`): how the arrays of one `replicate_group` enter the analysis.
- `--replicate_probe_strategy legacy`: a CpG with replicate probes is the mean of those that are the same probe as on EPIC v1, when it has one, for clocks and references made with EPIC v1. The probe annotation has the new column `epicv1_probe`.
- Reference-free components of the cell composition with the ReFACTor algorithm (Rahmani et al. 2016), for `--tissue other` and with `--refactor` for blood: `cell_composition/refactor_components.tsv`, the model token `@refactor`, `--refactor_components` (default 6) and a table of what the components follow. Before, models of tissues without a reference had no covariate for the cell composition.
- `--snp_associations`: the genotypes of the SNP probes against the clocks and scores, with sex, age and ancestry components held (`biomarkers/biomarkers_genotypes.tsv`, exploratory, with the smallest effect that the tests can detect).
- Documentation pages with every parameter (`docs/parameters.md`) and the software versions of every module, written from the code by a commit hook, and pages on licences and releases. The usage guide shows how to make a samplesheet from a folder of IDAT files or an Illumina sample sheet.
- CpGs whose betas look like the genotypes of a SNP that no mask holds, found with the rule of MethylToSNP (LaBarre et al. 2019) from 50 arrays on: `probe_filter/<method>_filtered_snp_like.tsv`, the attrition row `report_only_snp_like`, the column `snp_like` of the association results and a report section. `--remove_snp_like` removes them.
- A documentation page with benchmarks on 72 public arrays: known age CpGs, clocks, cell fractions, the preprocessing methods, replicate strategies and probe filters side by side, and the effects that a study can detect.
- A documentation page with the design decisions and the publications behind them, `dev/compare_runs.py` to compare the tables of two runs, tests of every subworkflow, and a commit hook that checks the workflow diagram against the modules.
- A warning at the start of a run names the options that have no effect in it, such as `--minfi_norm` with `--preprocessing sesame`, or `--cpg_sets` without `--models`.
- The enrichment summary and the report record the KEGG release or last update, the date it was retrieved and the number of pathways.
- Arrays with IDAT files that are damaged, incomplete or from two different arrays get the QC status `FAIL` with the reason, and the run goes on with the others. Before, one such file stopped the run.
- The report says when a model holds the DNA methylation smoking score (`@smoking`), and how many CpGs of the score are hits.
- The hits of every association model are compared with the CpGs of the clocks and scores (`EWAS_LOOKUP`), and optionally with CpG sets (`--cpg_sets`), an external association study (`--external_ewas`, `--external_ewas_p`) and gene expression pairs (`--eqtm`, `--eqtm_p`).
- Model keys `sensitivity` (fits without cell fractions or with twelve cell types), `stratify_by` (one fit per stratum and a meta-analysis) and `dose` (the hits against a measure outside the reference group).
- `--cpg_signatures`: published CpG lists with weights or directions as one score per array (`dnam_scores/cpg_signatures.tsv`), tested against the phenotypes like the other scores. The mean correlation of the CpGs of a signature is compared with that of random CpG sets with the same mean methylation, also with the cell fractions held.
- `--cell_type_reference`: the methylation of the association hits in purified cell types, from a GEO series matrix or a table, and whether more hits differ between cell types than expected from their mean methylation.
- With `--eqtm`: gene set enrichment of the genes whose expression goes with a hit, corrected for the number of CpGs per gene (`enrichment/<model>/egenes_<model>.tsv`).
- The report shows the methylation of the top CpGs by trait group and the transcription factor binding sites of the hits by direction. The tables of top CpGs have the effect and standard error on M-values, and with `--meqtl` whether a CpG has a cis-meQTL.

### `Changed`

- Detection p-values of the `minfi` and `enmix` routes use the non-specific signal as background (Heiss and Just 2019). The negative controls used before call most chrY probes detected in women. More values are set to missing and more probes are removed. `--minfi_detection negative` gives the earlier values, and `-profile qi` uses it.
- The hits of the association models are the CpGs after the bacon correction of bias and inflation in every step: summary, model comparison, report, regions (also the estimates and standard errors) and enrichment. Before, all of these used the uncorrected P-values. `--ewas_correction none` gives the earlier results, and `-profile qi` uses it.
- One array per declared `replicate_group` is analysed; the others get the QC status `REPLICATE`. Before, every array counted as an independent observation. `--replicate_handling all` keeps them.
- Cell-adjusted age acceleration (`ieaa_` columns) holds the `cent12CT` lineages other than granulocytes, like the `cells held` tests and `@cells`. Before, it held six fractions of the `centDHSbloodDMC` reference, so the two cell-adjusted versions of a clock differed.
- An array fails sample QC when bisulfite conversion failed: more signal from the unconverted than from the converted controls in both probe designs. Before, it was only flagged. The reasons also say when several arrays of one BeadChip miss a conversion control.
- Replicate probes that Peters et al. 2024 call inferior, or that titrate poorly, are left out of the mean of a CpG when it has a better replicate (`--replicate_probe_strategy mean`). They are the step `poor_replicate` of the attrition table. About 2,100 CpGs change.
- Normalisation of chrX and chrY within each sex: the ENmix quantile step (`--enmix_quantile`) now does it, and Funnorm and quantile normalisation use the sex predicted by the pipeline instead of minfi's own call, which has a different cut-off in Funnorm.
- The trend test of the quartile groups of acceleration holds the covariates of `--clock_covariates`.
- Without reported ages, the clocks that estimate age, telomere length or cell divisions are left out of the phenotype, cell and batch tests: their raw values follow age. DunedinPACE and the DNA methylation scores are kept.
- The test data are on the branch `test-datasets` instead of the pipeline branches. The `test` and `test_full` profiles and the module tests read them from there (`--pipelines_testdata_base_path`).
- SNP probes that do not genotype are left out of the relatedness, the genotype agreement and the comparison with `--genotypes`: more heterozygotes among the donors than Hardy-Weinberg allows (P < 1e-6, the limit of MethylGenotyper), or more than 90% of ten or more donors. `ewastools_snp_summary.tsv` counts them (`snps_left_out`).

### `Fixed`

- Tasks no longer use more cores than they are given: matrix algebra (OpenBLAS) and data.table started one thread per core of the machine in every task.
- `--preprocessing enmix` and `combined` could stop with `creation of server socket failed` when two chunks of arrays reached ENmix at the same moment: every worker process now has a port of its own.
- Genetic ancestry components with `--preprocessing sesame` and `combined`: a run with ten or more arrays stopped with `No CpG probe with a common SNP passed the call-rate filter`, because the quality mask of SeSAMe removes exactly these CpGs. Their values from before the mask are now used where the probe was detected.
- A run no longer stops when the filtered data have too few CpGs of `centDHSbloodDMC`, a cell reference that is only for comparison: it is left out, as IDOL already was. This could stop `--preprocessing parallel` and `sesame` on EPIC v2 data with the default filters. `cent12CT`, the reference behind the lineages, still has to reach `--min_reference_coverage`.

## v1.1.1 - [2026-11-26]

### `Changed`

- Epigenetic clocks are computed after the probe filter, as in studies that apply the sample and probe rules of Qi et al. 2025 before computing clocks, for every preprocessing route and profile. Clock CpGs removed by the filter take the reference means of dnaMethyAge, like CpGs that EPIC v2 does not measure. `--probe_filters none` keeps them. Clock values and accelerations change slightly (`clocks.tsv`, `clocks_coverage.tsv`, `clocks_weights.tsv` and the biomarker tables built on them).
- HTML report: the volcano plot labels, in each direction, the 10 CpGs at FDR < 0.05 with the smallest P, in a column beside the points so that the labels do not overlap. The figure of the largest clock weights has a legend for the sign of the weight.

### `Fixed`

- HTML report: the relatedness figure shows the colour of every inferred relation in its legend, also of relations without pairs (before, only the relations present had a colour key).

## v1.1.0 - [2026-11-25]

### `Added`

- `-profile qi`: the sample QC and probe rules of Qi et al. 2025, with the EPIC v2 counterparts of their EPIC v1 probe lists.
- `--exclude_probes`: a list of probes or CpGs to remove, counted as its own step of the probe attrition.
- `--illumina_filter`: remove the probes of the Illumina lists (`--illumina_flagged_probes`, `--illumina_mapping_inaccuracy`) instead of only counting them.
- `--ewas_outlier_iqr`: set extreme M-values of a CpG to missing before the association tests (off by default).
- HTML report: UpSet plots of the reasons probes are removed for, the CpGs that clocks and scores share, the clock CpGs with a SNP, a cis-meQTL, a removed probe or an association, the missing phenotypes and model variables, and the hits that model contrasts share.
- `biomarkers_missing.tsv` and `ewas_<model>_missing.tsv`: the arrays per combination of missing phenotypes and of missing model variables.
- `--probe_filters`: apply only the named probe filter steps (or none); the others are counted as report-only.
- `--replicate_probe_strategy best`: keep one probe per CpG, with the others as their own step of the probe attrition.
- `--ewas_cells idol`: the IDOL cell fractions as the cell covariates of the association models.

### `Changed`

- Workflow diagram: the probe filter is a station of its own, with the probe lists as its input.
- HTML report: nine numbered parts with a contents list that opens for the part being read, a summary with links, one section per association model, tabs for figures that belong together, buttons to open or close all tables, and clocks under the names they are known by. Explanations are shorter, and the phenotype heatmaps have one row per phenotype.

### `Fixed`

- Cell fractions: reference CpGs on chrX and chrY are left out also when the data keep them (`--keep_sex_chr`, or `--probe_filters` without `sex_chromosome`). Before, they changed the 7-type and 12-type fractions and with them the intrinsic age acceleration.
- `--replicate_probe_strategy none`: cell fractions, gene sets, KnowYourCG, meQTL counts and regions now accept one row per probe.
- Association summary: a run in which no model has enough arrays no longer stops, and the model comparison is in a fixed order.
- HTML report: a phenotype table with many columns no longer stops the report. The quartile-group figure is split into parts, the phenotype heatmaps widen with the number of phenotypes, and no figure grows above the 50 inch limit of ggsave.

## v1.0.2 - [2026-11-24]

Fixes the bacon-corrected P values of the association models; no other result changes.

### `Fixed`

- EWAS: the bacon-corrected P value of a CpG with a very large positive t statistic (P below about 1e-16) was far too small, because the z value was computed through a probability that rounds to 1. It is now computed on the log scale, the same for both signs. Other bacon-corrected values can shift slightly, because the bacon sampler reacts to changes in the last decimals of its input.

## v1.0.1 - [2026-11-22]

Report readability release: no change to any result.

### `Added`

- Zenodo archive of each release, with DOI [10.5281/zenodo.24399752](https://doi.org/10.5281/zenodo.24399752) for all versions (1.1.1: [10.5281/zenodo.24663496](https://doi.org/10.5281/zenodo.24663496); 1.1.0: [10.5281/zenodo.24544917](https://doi.org/10.5281/zenodo.24544917); 1.0.2: [10.5281/zenodo.24516701](https://doi.org/10.5281/zenodo.24516701); 1.0.1: [10.5281/zenodo.24458958](https://doi.org/10.5281/zenodo.24458958); 1.0.0: [10.5281/zenodo.24399753](https://doi.org/10.5281/zenodo.24399753)); README badge and `CITATION.cff`.
- Zenodo DOI in the reports: the pipeline manifest carries the concept DOI, so the methods text of the MultiQC and the HTML report cites it, and the HTML report names it with the pipeline version.
- HTML report: a search box above the contents that highlights every match, steps through them and opens the tables that hold one.
- HTML report: a template of a gene and its CpG island (island, shore, shelf, open sea; TSS1500, TSS200, 5' and 3' UTR, first and other exons, introns, intergenic) before the first genomic context figure, to read those figures by.

### `Changed`

- HTML report: the contents are on the left and the report uses the rest of the page width.
- HTML report: every table is a numbered toggle with its name in bold, closed until clicked; this includes the software versions.
- HTML report: figures are embedded as vector graphics (SVG), or as the 300 dpi PNG when they hold more than 5,000 points, so they stay sharp when zoomed; they were 110 dpi images before.
- HTML report: the quartile-group figure has the trend stars in their own column inside each panel and the colour legend below the panels; the PCA association heatmap has vertical PC labels and grows with the number of variables; the methylation level figure of the hits is horizontal so its group labels do not overlap.
- Methods text (MultiQC and HTML report): one point per analysis step instead of one paragraph, the command line with one option per line and wrapped, and the references in a short APA style (first author and "et al." for three or more authors, DOI as a link).

## v1.0.0 - [2026-11-16]

Initial release of bhagesh-h/methylarray, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Samplesheet validation for IDAT input: matching red and green files, unique IDATs, Sentrix ID and position from the file names, manual exclusions with a reason.
- Optional phenotype table (`--phenotypes`) and model definitions (`--models`), checked against the samplesheet and each other before any task starts.
- SeSAMe preprocessing (`--preprocessing sesame`): sesameData cache (`SESAME_CACHE`, reusable offline with `--sesame_cache`), per-array `prepSesame` (`SESAME_PREPROCESS`, default `QCDPB`) and one HDF5-backed SummarizedExperiment with the sample QC statistics (`SESAME_BUILDSE`), plus a MultiQC general statistics table.
- minfi, ENmix and combined preprocessing (`--preprocessing minfi|enmix|combined`, #10): one `MINFI_PREPROCESS` module with Noob, Funnorm, quantile or SWAN normalisation (`--minfi_norm`), ENmix oob background with RELIC and RCP (optional `--enmix_quantile`), and the SeSAMe masks for the combined route. All routes write the same SummarizedExperiment and never drop arrays or probes.
- Sample QC (#12): ewastools control metrics against Illumina's thresholds, X/Y intensities and sex prediction, SNP genotypes with contamination scores and identity checks against `replicate_group` (`EWASTOOLS_QC`), and one status per array (`PASS`, `FLAG`, `FAIL`, `EXCLUDED`) with its reasons (`SAMPLEQC_SUMMARY`), in `qc/sample_qc.tsv`, `qc/sample_qc_retained.txt` and the MultiQC report. New parameters `--max_undetected_fraction`, `--snp_outlier_threshold`, `--skip_ewastools` and `--ewastools_source`.
- Probe annotation and filtering (#14): one EPIC v2 probe annotation table from the Peters et al. 2024 extended manifest and the Zhou lab InfiniumAnnotation mask (`PROBES_ANNOTATE`), and a probe filter on the arrays that passed sample QC (`PROBES_FILTER`): probe type, non-CG, no position, sex chromosomes, detection and bead-count failure fractions, SNP mask by population, Zhou general mask and cross-hybridisation, each counted in an attrition table and listed per probe. Manifest position mismatches and poor titration are reported, never removed. Replicate probes are collapsed to CpGs by mean; an uncollapsed matrix keeps the cross-hybridising probes for DMR remapping. M-values from clipped betas.
- Blood cell-type composition (#16): EpiDISH RPC with the 12-type `cent12CT` reference (six aggregated lineages) and the 7-type `centDHSbloodDMC` reference on the filtered CpG-level data (`EPIDISH_RPC`), reference CpGs matched through EPIC v1 and 450K IDs, coverage checked (`--min_reference_coverage`), MultiQC stacked bar plot. `--tissue other` skips it.
- Epigenetic clocks (#18): dnaMethyAge clocks (Horvath, Hannum, PhenoAge, skin and blood, Zhang, DNAmTL, mortality score, PC clocks, DNAmIC, epiTOC2) and DunedinPACE on the detection-masked CpG-level betas (`CLOCKS_COMPUTE`), clock CpGs matched through EPIC v1 and 450K IDs, coverage per clock, age acceleration and intrinsic age acceleration. Both packages are installed from pinned source packages (`--dnamethyage_source`, `--dunedinpace_source`).
- Exploratory analysis (#20): control-probe PCs from the ewastools control intensities (Lehne et al. 2015, `--n_ctrl_pcs`) and a PCA of the most variable CpGs (`--n_variable_cpgs`, `--n_pcs`, random matrix theory by default) with the association of each component with technical, biological and phenotype variables (`EXPLORATION_PCA`); MultiQC heatmap, scree plot and PC1/PC2 scatter. `EWASTOOLS_QC` also writes the control-probe intensities.
- Epigenome-wide association (#22): one limma model per entry of `--models` on the filtered CpG-level M-values (`EWAS_LIMMA`): covariate tokens (`@cells`, `@ctrlpcs`, `@technical`, `@sex`), subset, trait transforms, complete cases with reasons, design check (trait against plate and Sentrix row, VIF), `eBayes(trend, robust)`, `duplicateCorrelation` for blocks, delta-beta, genomic lambda and bacon, FDR, `--p_epigenome_wide` and `--p_suggestive` thresholds; one summary table across models (`EWAS_SUMMARY`).
- Differentially methylated regions (#24): DMRcate kernel smoothing on the EWAS statistics (no run-time annotation downloads) and dmrff (pinned source package) per tested model, and their consensus (overlap, same direction) with BED output (`DMR_CALL`); `--skip_dmr`, `--dmr_lambda`, `--dmr_c`, `--dmr_min_cpgs`, `--dmrff_source`.
- Gene set enrichment (#26): missMethyl `gometh` (GO; KEGG downloaded at run time, recorded as not run when unavailable) and `gsameth` on GMT collections (default MSigDB 2025.1 Hallmark and Reactome, staged files) for the CpGs at FDR < 0.05 of every tested model, against all tested CpGs, with the probe annotation passed as `anno` (`ENRICHMENT_MISSMETHYL`).
- DNA methylation scores (#28): smoking, alcohol and BMI (McCartney et al. 2018) and IL-6 (Stevenson et al. 2021) as weighted sums over the published CpG sets stored in `assets/dnam_scores` (CC BY 4.0, sources listed), on the detection-masked CpG-level betas with legacy-ID matching and coverage per score (`DNAM_SCORES`); `dnam_smoking` is now the `@smoking` model covariate. `--dnam_scores`, `--skip_dnam_scores`.
- HTML analysis report (#30): `REPORT_QUARTO` renders `report/methylarray_report.html` with Quarto from the result tables, software versions, methods text and parameters (`assets/report/methylarray_report.qmd`); `--skip_report`. MultiQC sections follow the pipeline order.
- GEO submission files (#32, `--export_geo`): processed matrix (normalised beta values with detection p-values), unnormalised methylated and unmethylated signal from the IDAT files, and a sample table with the IDAT file names, for the arrays that passed sample QC (`EXPORT_GEO`).
- Study-wide threshold across models (#32): `EWAS_SUMMARY` reports the effective number of independent tests over the tested models and contrasts (Meff, Galwey 2009, from the correlation of their t statistics), `p_study_wide` and its hits; shown in the report.
- PCA outlier flags (#32): `EXPLORATION_PCA` writes `pca_outliers.tsv`, a robust Mahalanobis distance on PC1 and PC2 with a flag above the chi-square 0.999 quantile. Report only; shown in MultiQC and the report.
- Clock, score and cell associations (`BIOMARKERS_ASSOCIATE`): agreement of the accelerations and scores, cell fractions against them and against age, sex and the phenotypes, accelerations against the DNA plate and BeadChip, every acceleration and score against every phenotype (plain and with cells held), and quartile groups of acceleration with trend tests; aggregates only (`biomarkers/`), with MultiQC heatmaps.
- Standardised weights of every weighted-sum clock and DNA methylation score (`clocks_weights.tsv`, `dnam_scores_weights.tsv`) and the number of clock CpGs with a common SNP.
- SNP genotype summaries from the ewastools SNP probes (`ewastools_snp_summary.tsv`, `ewastools_snp_histograms.tsv`): heterozygosity at autosomal and X-like SNPs, highest pairwise genotype agreement; MultiQC table.
- SNP relatedness (`EWASTOOLS_QC`): identity by state and likelihood ratios for identical and first-degree pairs of arrays from the SNP genotypes (`ewastools_relatedness.tsv.gz`, `ewastools_relatedness_summary.tsv`), the related arrays of each array in `sample_qc.tsv` (`relatives`), a MultiQC table of the related and replicate pairs and the identity-by-state plot in the report. Report only; the expected strength of evidence for a true first-degree pair is reported, since the SNP probes of the array detect identical pairs reliably but most relatives only with more SNPs.
- Contamination sensitivity (`BIOMARKERS_ASSOCIATE`): the ewastools SNP outlier score against every acceleration and score (`biomarkers_contamination.tsv`, MultiQC table), and the phenotype associations again without the analysed arrays above a robust cutoff (median plus three MADs), as the `low contamination` version in `biomarkers_phenotypes.tsv`; report plot of the score against the main clocks.
- Genetic ancestry components (`ANCESTRY_PCS`, after the EpiAnceR+ approach): PCA of the CpG probes with a common SNP, residualised for the control-probe PCs, cell fractions, sex and age, together with the rs-probe genotypes; `exploration/ancestry_pcs*.tsv`, the `@ancestry` model covariate token, `--n_ancestry_pcs` and `--skip_ancestry`, MultiQC scatter and scree plots. `BIOMARKERS_ASSOCIATE` relates every acceleration and score to the components (`biomarkers_ancestry.tsv`, MultiQC heatmap) and repeats the phenotype associations with them held (`ancestry held`).
- Genomic context enrichment (`KYCG_CACHE`, `ENRICHMENT_KYCG`): KnowYourCG on the CpGs at FDR < 0.05 of every tested model (all, higher and lower methylation) against all tested CpGs, in the EPIC v2 knowledgebases (chromatin states, TFBS, histone marks, CTCF, A/B compartments, imprinting DMRs, gene features) staged from ExperimentHub once per run; `enrichment/<model>/kycg_<model>.tsv`, MultiQC table and report dot plots; `--kycg_databases`, `--kycg_cache`, `--skip_kycg`.
- Methylation QTLs (`--meqtl`, `--meqtl_p`; `MEQTL_PREPARE`): a user-supplied meQTL table (for example GoDMC) gives the CpGs with a cis-meQTL, matched to EPIC v2 through the legacy IDs. The clock weights get a `meqtl` column, every clock is computed again with the CpGs that have a common SNP or a cis-meQTL held at their mean (`clocks_robust.tsv`, genotype-robust clocks) and the phenotype associations are repeated with them (`genotype-robust`, `biomarkers_robust.tsv`), and `EWAS_SUMMARY` reports the hits with a cis-meQTL per model (`ewas_summary_meqtl.tsv`). Report section on the genetic influence on the clocks.
- Variance partition (`VARIANCE_PARTITION`): variancePartition linear mixed models on the `--variance_partition_cpgs` most variable CpGs, with plate, BeadChip, Sentrix row, batch and sex as random effects and age and five cell lineages as fixed effects; `exploration/variance_partition*.tsv`, MultiQC bar graph and report violin plot; `--skip_variance_partition`.
- The Illumina control metrics of ewastools are in `sample_qc.tsv` (`ctrl_*`) and are tested against the principal components (group `control metrics` of `pca_associations.tsv`, the MultiQC heatmap and the report, where the heatmap is split by variable group).
- Illumina probe lists (`--illumina_flagged_probes`, `--illumina_mapping_inaccuracy`): user-supplied copies of Illumina's EPIC v2 flagged and mapping-inaccuracy probe files (not redistributable) are annotated in `probe_annotation.tsv.gz` and counted as report-only rows of the attrition table, never removed.
- IDOL cross-check of the cell fractions (`EPIDISH_RPC`, `--idol_reference`, `--skip_idol`): the six cell types of the FlowSorted.Blood.EPIC IDOL reference with Houseman's constrained projection (EpiDISH `CP`), as `idol_*` columns of `cell_fractions.tsv`, their agreement with the cent12CT lineages (`cell_fractions_idol_agreement.tsv`) and a report plot.
- PCA: the most variable CpGs are ranked by the variance of their beta values (the PCA itself stays on M-values), because ranking by M-value variance favours CpGs near 0 or 1; `pca_associations.tsv` adds the adjusted R-squared, which the report heatmap now shows, so that variables with many levels such as the BeadChip are not overstated.
- Report: SNP genotypes, clock and score weights, agreement and cell, batch, phenotype and quartile-group plots, R-squared heatmap of the principal components with their variance shares, and gene set enrichment dot plots; MultiQC tables of the top gene sets per model.
- Developer guide (`docs/developer.md`) and `dev/nfdev container`, which builds a module's images from its `environment.yml` with Wave.
- Every result reaches both reports. MultiQC adds the regions per DMR method, the meQTL table, the clock and score values (violin plots), the IDOL agreement, the batch tests of the accelerations and scores, and in the association summary the hits with a cis-meQTL and the flagged design checks. The HTML report adds the flagged design checks, the regions per DMR method, the age clocks against reported age, the distributions of the accelerations and scores, and PC1 against PC2.
- Cell-type-specific association for every model with a binary or continuous trait and blood cell fractions (`--skip_cell_ewas` to skip): the CellDMC design of EpiDISH, fitted for all CpGs at once with limma, in `ewas/<model>/ewas_<model>_cells.tsv.gz`, with hits per lineage in `ewas/ewas_summary_cells.tsv` and MultiQC.
- HTML report: a directional Manhattan plot (Uddin et al. 2022: -log10 P drawn upwards for higher and downwards for lower methylation, CpGs at FDR < 0.05 coloured) and tables of the top 20 CpGs with higher and with lower methylation, for every model and contrast and for every blood cell lineage of the cell-type-specific association.
- HTML report figures are publication-ready: one theme, labelled axes and legends, no titles on the images; each figure has a numbered caption with its description, and every figure is also saved as a 300 dpi PNG and a vector PDF in `report/figures/`.
- Interpretation of association results, after Uddin et al. (2022) and Kirmani et al. (2025): hits split by direction with a binomial test of the balance (`hits_higher`, `hits_lower`), volcano plots, the CpG island context and gene features of the hits by direction (Fisher's odds ratios), the methylation level of the hits, the characteristics of each model's arrays by trait group (`ewas_<model>_characteristics.tsv`, aggregates only), the overlap and t-statistic correlation of every pair of model contrasts (`ewas/ewas_summary_comparison.tsv` and MultiQC), and a design check that flags methylation-derived covariates that follow the trait.
- The task directories of a run and its cache of downloaded remote inputs are deleted once it has finished successfully (Nextflow `cleanup`); `--skip_cleanup` keeps them for `-resume`. The pipeline stops at the start when cleanup would break symlinked results (`--publish_dir_mode symlink` or `rellink`).
- Documentation website ([bhagesh-h.github.io/methylarray](https://bhagesh-h.github.io/methylarray/)), built with MkDocs Material from the README, `docs/`, `CITATIONS.md` and `CHANGELOG.md` (`mkdocs.yml`, `dev/docs/build_site.py`). Pull requests build it with broken-link checks; GitHub Pages publishes it only from `main`. Preview it locally with `dev/nfdev docs serve`.

### `Changed`

- Faster runs: `MINFI_PREPROCESS` processes its chunks on parallel worker processes (as many as the task's CPUs and memory allow); the per-module CPU and memory requests follow measured use, so the single-threaded steps (cell composition, PCA, probe annotation, association models, enrichment) request 2 CPUs and 12 GB and several models run side by side; with a `block`, the `duplicateCorrelation` consensus correlation is estimated on 50,000 random CpGs instead of every CpG.

- `MINFI_PREPROCESS` reads and corrects the arrays in chunks (hidden `--minfi_chunk_size`, default 40) and writes each chunk to HDF5 at once, which lowers its memory use. Results are unchanged: Noob, detection p-values, ENmix oob/RELIC/RCP and SWAN work array by array; Funnorm, quantile normalisation and the ENmix quantile step run on all arrays in a second pass, and the ENmix low-quality flag is computed over all arrays.
- minfi (Noob) is the default preprocessing route (`--preprocessing minfi`); SeSAMe stays available with `--preprocessing sesame`.
- CI tests run with Docker only, in up to 10 shards with a 30 minute limit per job; conda and Singularity jobs took longer and are checked locally with `dev/nfdev`. The pipeline download test runs only when started by hand. Stalled remote file reads fail after five minutes, and a shard whose image or file download broke off runs once more. CI downloads the public GEO test IDATs once per run (cached between runs) and the test jobs read local copies, because NCBI refuses part of the requests when many jobs fetch the same files.
- Task images are built from each module's `environment.yml`: by Wave in Seqera Containers (`community.wave.seqera.io`), with separate Docker and Singularity images, or, where Wave could not build them (the minfi and enrichment environments exceed its build time limit; the exploration, EWAS, DMR and report images were built locally while Wave was rate-limited), as Docker Hub images referenced by digest. `EXPORT_GEO` reuses the minfi image.

### `Fixed`

- Numeric Sentrix IDs, plates and batches in the samplesheet are accepted (#3).
- The test profiles stage the GEO test IDATs four at a time to avoid HTTP 503 responses (#7).
- MultiQC heatmaps with a single row or column (for example sex as the only phenotype, without a phenotype table or ages) are written with list categories, so MultiQC accepts them.
- The pipeline download test uses Apptainer 1.4.5, which converts task images whose OCI manifest holds a Docker-typed layer (Apptainer 1.3 refuses them).
- HTML report: wide tables (cell reference coverage, consensus DMRs) no longer run under the table of contents, which stays in the right margin; tables scroll sideways within the text column. Small P-values print in scientific notation instead of as 0.
- Control-probe PCs no longer carry sex. Some normalisation controls differ between women and men, which could give a PC that followed predicted sex. Models with both `@sex` and `@ctrlpcs` then had collinear covariates. Predicted sex is now removed from every control probe before the PCA; `pca_ctrl_pca_variance.tsv` records it in `sex_removed`.
- Cell-type-specific association: lineages with a median fraction below 5% or a genomic lambda above 1.3 are marked unreliable (`lineage_status`, `status`). With a small fraction, the interaction estimate of a lineage is unstable and can give thousands of false hits, even for traits without a hit in the main model. The HTML report lists them without plots or top tables. The limits are the `EWAS_LIMMA` options `--min_cell_fraction` and `--max_cell_lambda` (`ext.args`).

### `Dependencies`

- Nextflow 26.04.2 or later (#4).
- minfi 1.56.0, ENmix 1.46.2, IlluminaHumanMethylationEPICv2manifest 1.0.0 and IlluminaHumanMethylationEPICv2anno.20a1.hg38 1.0.0.
- ewastools 1.8.2 (GitHub commit d7d0a32, installed from source by the QC task), illuminaio 0.52.0 and data.table 1.18.6.1.
- SeSAMe 1.28.1, sesameData 1.28.0, ExperimentHub 3.0.0, SummarizedExperiment 1.40.0 and HDF5Array 1.38.0 on R 4.5.3, with the reference (netlib) BLAS.
- EpiDISH 2.26.0, isva 1.10, limma 3.68.5, bacon 1.38.0, DMRcate 3.6.0, missMethyl 1.44.0 with GO.db 3.22.0 and org.Hs.eg.db 3.22.0, Quarto 1.11.9 and MultiQC 1.35.
- knowYourCG 1.6.3 (AGPL-3.0) with ExperimentHub 3.0.0 and sesameData 1.28.0, image `bhagesh/methylarray-kycg`.
- variancePartition 1.40.2 with lme4, image `bhagesh/methylarray-variancepartition`.
- From pinned source packages: dnaMethyAge 0.2.0, DunedinPACE 0.99.0 and dmrff 1.1.2; MSigDB release 2025.1 GMT files.

### `Deprecated`
