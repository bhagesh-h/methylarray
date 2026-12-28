# bhagesh-h/methylarray: Parameters

This page is written from [nextflow_schema.json](../nextflow_schema.json) by `dev/docs/build_reference.py`; do not edit it. [usage.md](usage.md) explains the main options in context. The same texts are printed by `nextflow run bhagesh-h/methylarray --help` and, for one parameter, by `--help <parameter>`.

Parameters are given on the command line with two hyphens, or in a YAML or JSON file with `-params-file`. A parameter without a default is off or empty. Hidden parameters are for administrators and special cases.

## Input/output options

Define where the pipeline should find input data and save output data.

### `--input`

Path to the samplesheet (CSV, TSV, YAML or JSON) with one row per array: sample name, red and green IDAT files and optional technical metadata.

Create a samplesheet with one row per array before running the pipeline. Required columns: `sample`, `idat_red` and `idat_grn`. Optional columns: `sentrix_id`, `sentrix_position`, `plate`, `well`, `batch`, `reported_sex`, `reported_age`, `replicate_group`, `exclude` and `exclude_reason`. See the usage documentation for details.

Type: file path; required.

### `--phenotypes`

Path to a phenotype table (CSV or TSV) with one row per sample: a `sample` column and any analysis variables.

Optional. The `sample` column must match the samplesheet. Every other column is a trait or covariate that models can name. Column names may not reuse samplesheet columns or the derived covariate names (`predicted_sex`, `dnam_smoking`, `cc_*`, `ctrlpc*`). Missing values are written as `NA` or left empty. Phenotype values are never written to the logs.

Type: file path.

### `--models`

Path to a YAML file with the association models to run.

Optional. Each model gives a `name`, the `trait`, its `trait_type` (`continuous`, `binary` or `categorical`) and optionally a `transform`, `reference` level, `contrasts`, `covariates`, a random-effect `block`, a `subset`, `min_n`, `skip_dmr` and `skip_enrichment`. Covariates are column names or the tokens `@cells`, `@ctrlpcs`, `@ancestry`, `@technical`, `@sex` and `@smoking`. See the usage documentation.

Type: file path.

### `--outdir`

The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.

Type: directory path; required.

### `--email`

Email address for completion summary.

Set this parameter to your e-mail address to get a summary e-mail with details of the run sent to you when the workflow exits. If set in your user config file (`~/.nextflow/config`) then you don't need to specify this on the command line for every run.

Type: string.

### `--multiqc_title`

MultiQC report title. Printed as page header, used for filename if not otherwise specified.

Type: string.

## Array and preprocessing options

Array platform, preprocessing method and its settings.

### `--platform`

Array platform of the IDAT files.

The platform of every array is detected from its IDAT files, and the run stops if it differs from this value. Infinium MethylationEPIC v2.0 (`EPICv2`) is supported.

Type: string; one of `EPICv2`; default `EPICv2`.

### `--preprocessing`

Preprocessing method.

`minfi` (default): minfi import, detection p-values and Noob (or `--minfi_norm`). `sesame`: SeSAMe per-array preprocessing (`prepSesame`), so the result for one array does not depend on the other arrays. `enmix`: minfi import, ENmix out-of-band background with RELIC dye-bias correction and RCP probe-type correction. `combined`: the `enmix` route with the SeSAMe quality and pOOBAH masks applied last. `parallel`: the methods of `--parallel_methods` side by side, each with the full analysis, and a comparison of their results.

Type: string; one of `sesame`, `minfi`, `enmix`, `combined`, `parallel`; default `minfi`.

### `--parallel_methods`

Preprocessing methods that `--preprocessing parallel` runs side by side.

Two or more of `minfi`, `sesame`, `enmix` and `combined`, separated by commas. The tables compare the methods in this order.

Type: string; default `minfi,sesame,enmix,combined`.

### `--sesame_prep`

SeSAMe preprocessing code passed to `prepSesame`.

Each letter is one step, applied in order. The default `QCDPB` applies the probe quality mask (Q), infers the colour channel of Infinium I probes (C), corrects non-linear dye bias (D), masks probes that fail pOOBAH detection (P) and applies noob background correction (B). See `sesame::prepSesameList()` for all codes.

Type: string; default `QCDPB`.

### `--minfi_norm`

Normalisation of the `minfi` route.

`noob`: background and dye-bias correction per array. `funnorm`: functional normalisation with control-probe principal components (Noob background first). `quantile`: stratified quantile normalisation. `swan`: subset-quantile within-array normalisation on the Noob intensities. The `meth` and `unmeth` assays always hold the Noob-corrected intensities.

Type: string; one of `noob`, `funnorm`, `quantile`, `swan`; default `noob`.

### `--enmix_quantile`

Add ENmix between-array quantile normalisation (`norm.quantile`) to the `enmix` and `combined` routes, before RCP.

Type: boolean; default `false`.

### `--min_beads`

Minimum number of beads; values measured by fewer beads are masked.

Type: integer; at least 1; default `3`.

### `--minfi_chunk_size`

Minimum number of arrays read and corrected together by the minfi-based routes (`minfi`, `enmix`, `combined`).

Lower values use less memory. Noob, SWAN, detection p-values and the ENmix background, RELIC and RCP steps work array by array, so the result does not depend on the chunk size. Funnorm, quantile normalisation and the ENmix quantile step still read all arrays at once.

Type: integer; at least 2; default `40`; hidden.

### `--detection_pval`

Detection p-value threshold; values above it are masked.

The detection p-value comes from minfi `detectionP` for the `minfi` route, ENmix `QCinfo` for `enmix` and SeSAMe pOOBAH for `sesame` and `combined`. Masked values are `NA` in the `beta` assay and kept in `beta_unmasked`.

Type: number; above 0, at most 1; default `0.05`.

### `--minfi_detection`

Background of the detection p-values of the minfi and enmix routes.

`nonspecific`: the signal of the opposite state at fully methylated and unmethylated probes (Heiss and Just 2019). `negative`: the negative controls (minfi `detectionP`, ENmix `QCinfo` for `enmix`), which underestimate the background and call most chrY probes detected in women. The sesame and combined routes use SeSAMe's pOOBAH.

Type: string; one of `nonspecific`, `negative`; default `nonspecific`.

### `--sesame_cache`

Directory with the sesameData resources from an earlier run (`references/sesame_cache` when `--save_reference` was set).

Used by the `sesame` and `combined` routes. Without this option they download the resources from ExperimentHub at the start of each run. With it, SeSAMe preprocessing runs without network access.

Type: directory path.

### `--save_reference`

Save the reference resources to `<outdir>/references/`: the probe annotation table (reuse with `--probe_annotation`) and, for the `sesame` and `combined` routes, the sesameData cache (reuse with `--sesame_cache`).

Type: boolean; default `false`.

## Sample QC options

Thresholds for the per-array quality control.

### `--skip_ewastools`

Skip the ewastools QC (control metrics, X/Y sex check, SNP genotypes).

ewastools computes the Illumina BeadArray Controls Reporter metrics, normalised X and Y intensities and SNP probe genotypes for the contamination and identity checks.

Type: boolean; default `false`.

### `--ewastools_source`

Source package of ewastools (URL or local path).

ewastools is not on conda or CRAN, so the QC step installs it from this source tarball. The default is version 1.8.2 at a fixed GitHub commit. For runs without network access, download the file once and give its local path.

Type: string; default `https://github.com/hhhh5/ewastools/archive/d7d0a3295177b2528248966012f635be881f78ab.tar.gz`.

### `--max_undetected_fraction`

Arrays with a larger fraction of undetected probes fail QC.

A probe is undetected when its detection p-value (`--minfi_detection` for `minfi` and `enmix`, SeSAMe pOOBAH for `sesame` and `combined`) is above `--detection_pval`.

Type: number; at least 0, at most 1; default `0.1`.

### `--snp_outlier_threshold`

Arrays with an ewastools SNP outlier score above this value fail QC as possibly contaminated.

The score is the average log odds that the SNP probe beta values belong to none of the three genotype clusters. The ewastools authors recommend -4. Only arrays below the threshold enter the identity check.

Type: number; default `-4`.

### `--replicate_handling`

Arrays of one `replicate_group` in the analysis: one, or all of them.

Two arrays of one person are not two independent observations: counted as such they make P-values too small. `one_per_donor` keeps the array of each `replicate_group` with status PASS and the most detected probes, and gives the others the status REPLICATE. `all` keeps every array, for models with `block: replicate_group`.

Type: string; one of `one_per_donor`, `all`; default `one_per_donor`.

### `--genotypes`

VCF file with the genotypes of the individuals, to find swapped samples.

The SNP probes of every array are compared with every individual of the file. An array that does not match its own individual (samplesheet column `genotype_id`, otherwise the individual named like its `replicate_group` or `sample`) gets the status FLAG. The SNPs are found by rs number or hg38 position. Only the SNPs of the array are needed, so cut a genome-wide file down to them first (see the usage documentation).

Type: file path.

### `--snp_annotation_source`

Annotation of the SNP probes (URL or local path), read with `--genotypes`.

Position, alleles and unmethylated allele of the SNP probes of EPIC v2 from the Zhou lab InfiniumAnnotation, at a fixed GitHub commit. For runs without network access, download the file once and give its local path.

Type: string; default `https://raw.githubusercontent.com/zhou-lab/InfiniumAnnotationV1/175566c157b8cb902ba6d9d7525547fca41adbe5/Anno/EPICv2/EPICv2.hg38.snp.tsv.gz`.

## Probe filtering options

Probe annotation sources and the probe exclusions applied before analysis.

### `--probe_annotation`

Saved probe annotation table (`probe_annotation.tsv.gz` from `--save_reference`), used instead of building it.

Building the table reads the Peters et al. 2024 manifest and the Zhou lab mask. Save it once with `--save_reference` and pass it here to skip that step.

Type: file path.

### `--probe_manifest_source`

Peters et al. 2024 extended EPIC v2 manifest (`.Rda` file of the Bioconductor EPICv2manifest resource AH116484; URL or path).

Provides positions, replicate probes and the best replicate, cross-hybridisation flags, manifest position mismatches (`MismatchPos`, report-only) and the EPIC v1 and 450K IDs. The file is about 300 MB. For runs without network access, download it once or reuse a saved table with `--probe_annotation`.

Type: string; default `https://annotationhub.bioconductor.org/fetch/123230`.

### `--probe_mask_source`

Zhou lab InfiniumAnnotation EPIC v2 mask table (URL or path).

Provides the general mask (removed by the probe filter), SNP masks by population, and the mapping, non-unique and poor-titration flags. Poor titration is report-only. The default is the hg38 mask at a fixed commit.

Type: string; default `https://raw.githubusercontent.com/zhou-lab/InfiniumAnnotationV1/175566c157b8cb902ba6d9d7525547fca41adbe5/Anno/EPICv2/EPICv2.hg38.mask.tsv.gz`.

### `--probe_fail_fraction`

Probes with a detection p-value above `--detection_pval` in more than this fraction of arrays are removed.

Type: number; at least 0, at most 1; default `0.1`.

### `--bead_fail_fraction`

Probes masked for another reason (bead count, quality mask) in more than this fraction of arrays are removed.

Type: number; at least 0, at most 1; default `0.05`.

### `--crosshyb_filter`

Cross-hybridising probes to remove.

`wgbs`: probes with WGBS evidence of preferential off-target binding (Peters et al. 2024, `CH_WGBS_evidence`, about 11,900 probes). `blat`: every probe with a predicted off-target BLAT hit (`CH_BLAT`, about 30,600 probes). `none`: keep them. The uncollapsed output (`probe_filter/*_uncollapsed_se`) keeps these probes for DMR callers that remap them to their off-target locus; the pipeline's own steps use the CpG-level data.

Type: string; one of `wgbs`, `blat`, `none`; default `wgbs`.

### `--snp_mask`

SNP mask to remove: probes with a SNP in the probe body, at the CpG or at the extension base.

Zhou lab masks from the 1000 Genomes allele frequencies. `common_1pt` and `common_5pt`: SNPs with a global minor allele frequency of at least 1% or 5%. `afr`, `amr`, `eas`, `eur`, `sas`: SNPs with a frequency of at least 1% in that population; choose the population of the study.

Type: string; one of `common_1pt`, `common_5pt`, `afr`, `amr`, `eas`, `eur`, `sas`, `none`; default `common_1pt`.

### `--illumina_flagged_probes`

Optional list of the probes Illumina flagged for EPIC v2 (Illumina's FlaggedProbes file, or one probe ID per line).

Illumina lists about 49,000 EPIC v2 probes that did not meet its performance expectations, on the EPIC v2 product files page of its support site. The file may not be redistributed, so the pipeline does not include it. With it, the probe annotation gets an `illumina_flagged` column and the attrition table counts the flagged probes among those kept; the probes are not removed. Applies when the annotation is built, not with `--probe_annotation`.

Type: file path.

### `--illumina_mapping_inaccuracy`

Optional list of the EPIC v2 probes with mapping inaccuracies (Illumina's file of about 190 probes, or one probe ID per line).

Annotated as `illumina_mapping_inaccuracy` and counted in the attrition table, not removed, like `--illumina_flagged_probes`.

Type: file path.

### `--illumina_filter`

Remove the probes of `--illumina_flagged_probes` and `--illumina_mapping_inaccuracy`.

By default these probes are annotated and counted, not removed. With this option they are removed, each list as its own step of the attrition table. Without the lists nothing is removed for them.

Type: boolean; default `false`.

### `--remove_snp_like`

Remove CpGs whose betas fall into three groups like the genotypes of a SNP.

The rule of MethylToSNP (LaBarre et al. 2019), tested on autosomal probes with at least 50 arrays. By default these CpGs are listed, counted and marked in the association results, not removed.

Type: boolean; default `false`.

### `--exclude_probes`

Optional list of probes or CpGs to remove (URL or path).

A text, CSV or TSV file (also gzipped) with probe IDs (`cg00000029_TC21`) or CpG names (`cg00000029`) in the first column; a header and quotes are ignored. A CpG name removes every replicate probe of the CpG. Counted as `exclusion_list` in the attrition table.

Type: file path.

### `--keep_sex_chr`

Keep probes on chrX and chrY (removed by default for autosomal analyses).

Type: boolean; default `false`.

### `--replicate_probe_strategy`

How replicate probes of one CpG are combined in the analysis matrix.

`mean`: the mean beta value of the replicate probes, so each CpG appears once with its `cg########` ID; replicates that Peters et al. 2024 call inferior or that titrate poorly are left out when the CpG has a better one (step `poor_replicate` of the attrition table). `best`: one probe per CpG, the others are removed as a step of the attrition table: the replicate that Peters et al. 2024 call superior, best in precision or best in sensitivity, then the one detected in most arrays. `legacy`: as `mean`, but only over the replicates that are the same probe as on EPIC v1 (Illumina manifest) when the CpG has one, for clocks and references made with EPIC v1 (step `not_epicv1_probe`). `none`: keep every probe, one row per probe ID; cell fractions use the mean per CpG, regions one probe per position. The uncollapsed output always has one row per probe.

Type: string; one of `mean`, `best`, `legacy`, `none`; default `mean`.

### `--probe_filters`

Probe filter steps to apply: `all`, `none` or a comma-separated list.

Steps: `non_cg`, `no_position`, `sex_chromosome`, `detection`, `bead_or_quality_mask`, `snp`, `zhou_general_mask`, `cross_hybridisation`. Probes of the other steps are kept and counted as report-only in the attrition table. Genotyping (rs), somatic variant (nv) and control probes are always removed. For example, `--probe_filters sex_chromosome` removes only chrX and chrY. Single values that fail detection or the bead count stay `NA`.

Type: string; default `all`.

## Cell composition options

Cell-type deconvolution.

### `--tissue`

Tissue of the samples.

`blood`: estimate leukocyte fractions with EpiDISH (12-type reference cent12CT, and the 7-type centDHSbloodDMC for comparison). `other`: skip reference-based deconvolution and compute reference-free components (ReFACTor) instead.

Type: string; one of `blood`, `other`; default `blood`.

### `--refactor`

Compute the reference-free components of the cell composition for blood too.

With `--tissue other` they are always computed. Models use them with the covariate token `@refactor`. For blood, the cell fractions (`@cells`) are the better choice: they have a cell-type name and a reference.

Type: boolean; default `false`.

### `--refactor_components`

Reference-free components of the cell composition (ReFACTor).

The number of cell types to assume; 6 is the value of Rahmani et al. 2016 for blood. At most one component per ten arrays is computed.

Type: integer; at least 1, at most 20; default `6`.

### `--min_reference_coverage`

Stop if a smaller share of the CpGs of the main cell reference (cent12CT) is in the filtered data.

The references for comparison (centDHSbloodDMC, IDOL) are left out below this limit. Coverage below 98% is reported as a warning in `cell_composition/cell_fractions_reference_coverage.tsv`.

Type: number; at least 0, at most 1; default `0.9`.

### `--skip_idol`

Skip the IDOL cross-check of the cell fractions.

Type: boolean; default `false`.

### `--idol_reference`

IDOL reference table (FlowSorted.Blood.EPIC IDOLOptimizedCpGs.compTable, URL or local path).

The 450 IDOL-optimised CpGs with the mean methylation of six sorted blood cell types (Salas et al. 2018), staged from the FlowSorted.Blood.EPIC repository at a fixed commit (GPL-3, not bundled). The fractions are estimated with Houseman's constrained projection and compared with the cent12CT lineages. Download the file once and give the local path for runs without network access.

Type: string; default `https://raw.githubusercontent.com/immunomethylomics/FlowSorted.Blood.EPIC/b837178f81082ba386a13d5669d08dd8d3df6222/data/IDOLOptimizedCpGs.compTable.rda`.

## Epigenetic clock and DNA methylation score options

Epigenetic clocks (dnaMethyAge, DunedinPACE) and DNA methylation scores.

### `--skip_clocks`

Skip the epigenetic clocks.

Type: boolean; default `false`.

### `--clocks`

Comma-separated clocks to compute: dnaMethyAge clock names and DunedinPACE.

dnaMethyAge clocks: HorvathS2013 (pan-tissue age), HannumG2013 (blood age), LevineM2018 (PhenoAge), HorvathS2018 (skin and blood age), ZhangQ2019, LuA2019 (telomere length), ZhangY2017 (mortality risk score), PCGrimAge, PCPhenoAge, PCHorvathS2013, PCHannumG2013 and PCHorvathS2018 (principal-component clocks; PCGrimAge needs reported age and sex), FuentealbaM2025 (intrinsic capacity), epiTOC2 (mitotic clock); see `dnaMethyAge::availableClock()`. DunedinPACE: pace of ageing. GrimAge, GrimAge2 and FitAge need licensed coefficients and are not available. BernabeuE2023c (cAge) can be added but fails in dnaMethyAge 0.2.0 when an array's estimate is below 20 years; it then gives NA with the error in the coverage notes.

Type: string; default `HorvathS2013,HannumG2013,LevineM2018,HorvathS2018,ZhangQ2019,LuA2019,ZhangY2017,PCGrimAge,PCPhenoAge,PCHorvathS2013,PCHannumG2013,PCHorvathS2018,FuentealbaM2025,epiTOC2,DunedinPACE`.

### `--dunedinpace_min_probes`

DunedinPACE returns NA when a smaller share of its CpGs is in the data.

Type: number; at least 0, at most 1; default `0.8`.

### `--min_clock_coverage`

Clocks with a smaller share of their CpGs in the data are marked as low coverage.

The clock is computed and tested as usual, and marked in the coverage table, MultiQC and the report. Missing CpGs take a reference mean that is the same for every array: the level of the clock shifts and differences between people shrink. The PC clocks share one set of CpGs, so they have the same coverage.

Type: number; at least 0, at most 1; default `0.8`.

### `--dnamethyage_source`

dnaMethyAge source package (URL or local path), installed by the clock task.

dnaMethyAge is not on conda or CRAN. The default is version 0.2.0 at a fixed GitHub commit. Download it once and give the local path for runs without network access.

Type: string; default `https://github.com/yiluyucheng/dnaMethyAge/archive/0d40c9bb02c7d9a4d91ce01d150a9c0b12edf1f4.tar.gz`.

### `--dunedinpace_source`

DunedinPACE source package (URL or local path), installed by the clock task.

DunedinPACE is not on conda or CRAN. The default is version 0.99.0 at a fixed GitHub commit. Download it once and give the local path for runs without network access.

Type: string; default `https://github.com/danbelsky/DunedinPACE/archive/4b569983543e51d1022aecec9a25e694bb3a336a.tar.gz`.

### `--meqtl`

Optional table of CpG methylation QTLs (CSV or TSV, may be gzipped), for example from GoDMC.

Needs a `cpg` column (450K, EPIC v1 or EPIC v2 CpG names); `cistrans` (TRUE for cis) and `pval` are used when present. With it, the clock weights and the EWAS hits are annotated with cis-meQTL status, and every clock is computed again without the CpGs that have a common SNP or a cis-meQTL (genotype-robust clocks). The pipeline does not ship meQTL data: see the usage documentation for how to prepare the GoDMC table.

Type: file path.

### `--meqtl_p`

Keep meQTL associations with a P below this value (when the table has a `pval` column).

The default is the cis threshold of GoDMC (Min et al. 2021).

Type: number; above 0, at most 1; default `1e-08`.

### `--clock_covariates`

Comma-separated covariates to hold when the clocks and scores are tested against the phenotypes.

Samplesheet or phenotype columns (e.g. `smoking,pack_years`) and the tokens `@sex` (reported sex), `@cells` (blood cell lineages), `@smoking` (DNA methylation smoking score) and `@ancestry` (genetic ancestry components). Gives the version `covariates held` of `biomarkers/biomarkers_phenotypes.tsv`, the trend test of the quartile groups and the main phenotype figure of the report. Age is always held for accelerations. A list replaces the default, so name `@sex` in it to keep sex held.

Type: string; default `@sex`.

### `--phenotype_types`

Comma-separated phenotype columns with their type, to be tested as outcomes with a model that fits the type.

For example `cigarettes:count,stage:ordinal,plaque:conditional,followup/event:survival`. `binary`: logistic regression; `count`: negative binomial; `ordinal`: proportional odds, for levels written as numbers; `conditional`: many zeros, tested as above zero or not and as the amount above zero; `survival`: Cox regression, written as time column, slash, event column. The estimates are ratios per SD of each clock acceleration, score and cell value, with age and the covariates of `--clock_covariates` held.

Type: string.

### `--mediation`

Optional table (CSV or TSV) of mediation models to test: exposure, mediator, outcome and optionally sex.

One row per model. Names are phenotype columns, clocks, DNA methylation scores (e.g. `dnam_smoking`) or cell values (`B`, `CD4T`, `CD8T`, `NK`, `Mono`, `Gran`, `mdNLR`). `sex` is `all` (default), `men`, `women` or `each`. Mediation assumes an order in time and no unmeasured common causes, which cross-sectional data cannot show.

Type: file path.

### `--mediation_sims`

Bootstrap samples of each mediation model.

Type: integer; at least 100; default `5000`.

### `--snp_associations`

Test the genotypes of the SNP probes of the array against the clocks and scores (exploratory).

An additive effect of 0, 1 or 2 alleles on age acceleration and the DNA methylation scores, with sex, age and the genetic ancestry components held, for SNPs with at least 10 carriers of the rarer allele. The array has about 60 of these SNPs, chosen to tell people apart, so a few hundred arrays find only large effects.

Type: boolean; default `false`.

### `--skip_dnam_scores`

Skip the DNA methylation scores (smoking, alcohol, BMI, IL-6).

Models that use `@smoking` need the smoking score.

Type: boolean; default `false`.

### `--dnam_scores`

Comma-separated DNA methylation scores: weighted sums of published CpG sets.

`smoking`, `alcohol` and `bmi`: McCartney et al. (2018; 233, 450 and 1,109 CpGs). `il6`: Stevenson et al. (2021; 35 CpGs). The weights are in `assets/dnam_scores` with their sources. Scores are written as `dnam_<score>`; `dnam_smoking` is the `@smoking` model covariate.

Type: string; default `smoking,alcohol,bmi,il6`.

### `--cpg_signatures`

Optional table of published CpG signatures, computed as one score per array.

Needs the columns `signature`, `cpg` (450K, EPIC v1 or EPIC v2 names) and `weight` or `direction` (+1 or -1). With weights the score is the weighted sum of the beta values, with directions the mean of the standardised beta values. The scores `sig_<signature>` are tested against the phenotypes like the other scores. The CpGs of each signature are also tested for varying together more than random CpGs with the same mean methylation.

Type: file path.

## Exploratory analysis options

Principal component analyses of the methylation data and the control probes.

### `--n_variable_cpgs`

Number of most variable CpGs (by M-value variance) used for the PCA.

Type: integer; at least 1000; default `50000`.

### `--n_pcs`

Principal components tested for associations: a number, or `auto`.

`auto` uses the random matrix theory estimate of `isva::EstDimRMT` (Teschendorff et al. 2011), as ChAMP does; at most 20 and at most the number of arrays minus one.

Type: string; default `auto`.

### `--n_ctrl_pcs`

Control-probe principal components kept as covariates: a number, or `auto`.

The control-probe PCs (Lehne et al. 2015) come from the log2, standardised intensities of the non-negative control probes in both channels, read by ewastools. `auto` keeps the smallest number that explains at least 90% of their variance, at most 20. Without ewastools (`--skip_ewastools`) there are no control-probe PCs.

Type: string; default `auto`.

### `--skip_variance_partition`

Skip the variance partition of the most variable CpGs.

Type: boolean; default `false`.

### `--variance_partition_cpgs`

Number of most variable CpGs (M-values) for the variance partition.

variancePartition fits one linear mixed model per CpG, with plate, BeadChip, Sentrix row, batch and sex as random effects and age and five cell lineages as fixed effects; the run time grows with the number of CpGs and arrays.

Type: integer; at least 100; default `20000`.

### `--skip_ancestry`

Skip the genetic ancestry components.

Without them, models cannot use `@ancestry` and the biomarker tables have no ancestry columns or 'ancestry held' version.

Type: boolean; default `false`.

### `--n_ancestry_pcs`

Genetic ancestry components kept as covariates (`@ancestry`).

The components come from the CpG probes with a common SNP and the rs probes, after the EpiAnceR+ approach (Höffler et al. 2025): the CpG beta values are residualised for the control-probe PCs, cell fractions, sex and age before the PCA, so that the components reflect genotypes. Computed when at least 10 arrays pass QC.

Type: integer; at least 1, at most 10; default `4`.

## Association options

Significance thresholds of the epigenome-wide association models.

### `--p_epigenome_wide`

Epigenome-wide significance threshold for EPIC arrays.

9e-8 was derived for the EPIC array by Mansell et al. (2019). Hits at FDR < 0.05 are reported as well.

Type: number; above 0, at most 1; default `9e-08`.

### `--p_suggestive`

Suggestive significance threshold.

Type: number; above 0, at most 1; default `1e-05`.

### `--ewas_cells`

Cell fractions of `@cells` in the association models and of the cell-type-specific association.

`cent12ct`: the lineages of the 12-cell-type reference (EpiDISH). `idol`: the six IDOL cell types (Houseman projection; not with `--skip_idol`), with neutrophils in the place of granulocytes.

Type: string; one of `cent12ct`, `idol`; default `cent12ct`.

### `--ewas_outlier_iqr`

Set M-values further than this many interquartile ranges from the quartiles of their CpG to missing before testing (0: off).

Tukey fences over the arrays of the model; 3 removes extreme values only. The number of values and CpGs is in the model's summary JSON.

Type: number; at least 0; default `0`.

### `--ewas_correction`

Statistics that define the hits of the association models: corrected for bias and inflation with bacon, or uncorrected.

Used in the same way by the summary, the report, the regions and the enrichment. The table of every CpG has both versions. The cell-type-specific tests are not corrected.

Type: string; one of `bacon`, `none`; default `bacon`.

### `--external_ewas`

Optional table of an external association study, to compare with the association models (CSV or TSV, may be gzipped).

Needs a `cpg` column (450K, EPIC v1 or EPIC v2 names) and `effect` or `z`; `p` and `label` (several studies in one table) are used when present. Gives the share of hits with the same direction, the correlation of z and the replication of the external hits.

Type: file path.

### `--external_ewas_p`

CpGs of the external study with a P below this value are its hits, which the models are tested to replicate.

Set it to 1 when the table lists only published hits. Without a P or z column, every CpG of the table is a hit.

Type: number; above 0, at most 1; default `9e-08`.

### `--cpg_sets`

Optional CpG sets to test the association hits for overlap with, for example the CpGs of published traits.

A GMT file (set, description, CpGs) or a table with the columns `set` and `cpg`. The CpGs of the clocks and of the DNA methylation scores are always tested.

Type: file path.

### `--eqtm`

Optional table of CpGs whose methylation goes with the expression of a gene (eQTM; CSV or TSV, may be gzipped).

Needs the columns `cpg` and `gene`; `effect` (of methylation on expression), `p` and `cistrans` (cis pairs are kept) are used when present. The pipeline ships no such table.

Type: file path.

### `--eqtm_p`

Keep pairs of `--eqtm` with a P below this value (when the table has a `p` column).

Type: number; above 0, at most 1; default `1e-05`.

### `--cell_type_reference`

Optional methylation of purified cell types, to see whether the association hits differ between cell types.

A GEO series matrix with beta values and the sample characteristic `cell type`, or a table with a `cpg` column and one column of mean beta values per cell type. For blood: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE110nnn/GSE110554/matrix/GSE110554_series_matrix.txt.gz (208 MB; 37 sorted samples of six cell types, Salas et al. 2018). `--save_reference` keeps the table of means (`references/cell_type_reference.tsv.gz`) for later runs.

Type: file path.

### `--skip_cell_ewas`

Skip the cell-type-specific association of every model.

By default, each model with a binary or continuous trait and blood cell fractions is also fitted with the CellDMC design of EpiDISH (Zheng et al. 2018): beta values on the six lineages, the trait times each lineage and the other covariates of the model. Each interaction tests whether the trait changes methylation within one lineage. Results: `ewas/<model>/ewas_<model>_cells.tsv.gz`.

Type: boolean; default `false`.

## Region options

Differentially methylated regions with DMRcate and dmrff.

### `--skip_dmr`

Skip the region analysis for every model (single models: `skip_dmr: true` in the models file).

Type: boolean; default `false`.

### `--dmr_lambda`

DMRcate kernel bandwidth in base pairs (lambda).

The DMRcate default; Peters et al. (2015) recommend lambda = 1000 with C = 2.

Type: integer; at least 1; default `1000`.

### `--dmr_c`

DMRcate scaling factor of the kernel bandwidth (C).

Type: number; at least 0.2; default `2`.

### `--dmr_min_cpgs`

Minimum number of CpGs in a region (DMRcate and dmrff).

Type: integer; at least 2; default `2`.

### `--dmrff_source`

dmrff source package (URL or local path), installed by the region task.

dmrff is not on conda or CRAN. The default is version 1.1.2 at a fixed GitHub commit. Download it once and give the local path for runs without network access.

Type: string; default `https://github.com/perishky/dmrff/archive/8e0469e5238c4c2de84746af143a733600537be4.tar.gz`.

## Enrichment options

Gene set enrichment (missMethyl) and genomic context enrichment (KnowYourCG) of the significant CpGs.

### `--skip_enrichment`

Skip gene set enrichment for every model (single models: `skip_enrichment: true` in the models file).

Type: boolean; default `false`.

### `--enrichment_min_hits`

Run enrichment for a contrast only with at least this many CpGs at FDR < 0.05.

Type: integer; at least 1; default `10`.

### `--enrichment_collections`

missMethyl gometh collections: `GO`, `KEGG`, both, or `none`.

GO uses the org.Hs.eg.db and GO.db packages in the container. KEGG pathways are downloaded from the KEGG REST service at run time; without network access the KEGG test is recorded as not run and the other collections still run.

Type: string; default `GO,KEGG`.

### `--skip_kycg`

Skip the KnowYourCG genomic context enrichment.

Type: boolean; default `false`.

### `--kycg_databases`

Comma-separated KnowYourCG knowledgebases of the platform.

EPIC v2: ChromHMM (chromatin states), TFBS (transcription factor binding sites, about 170 MB), HM (histone marks), CTCFbind, ABCompartment, ImprintingDMR and MetagenePC (gene features). They are downloaded from ExperimentHub once per run, or staged from `--kycg_cache`.

Type: string; default `ChromHMM,TFBS,HM,CTCFbind,ABCompartment,ImprintingDMR,MetagenePC`.

### `--kycg_cache`

KnowYourCG cache directory from an earlier run (`references/kycg_cache` with `--save_reference`), for runs without network access.

Type: directory path.

### `--gene_set_gmts`

Comma-separated GMT files of gene sets with Entrez gene IDs (URLs or local paths), tested with gsameth. Empty to skip.

The default is MSigDB release 2025.1: the Hallmark collection and the Reactome pathways. Other MSigDB collections or custom GMT files with Entrez IDs work the same way. Download the files once and give local paths for runs without network access.

Type: string; default `https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.entrez.gmt,https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/c2.cp.reactome.v2025.1.Hs.entrez.gmt`.

## Report and export options

HTML analysis report and GEO submission files.

### `--skip_report`

Skip the HTML analysis report (`report/methylarray_report.html`).

Type: boolean; default `false`.

### `--export_geo`

Write GEO submission files for the arrays that passed sample QC (`geo/`).

A processed matrix (normalised beta values without detection masking, with detection p-values), a matrix of the unnormalised methylated and unmethylated signal intensities read from the IDAT files, and a sample table with the IDAT file names. Columns are named after the samplesheet sample names: rename them before submission if they identify participants.

Type: boolean; default `false`.

## Institutional config options

Parameters used to describe centralised config profiles. These should not be edited.

### `--custom_config_version`

Git commit id for Institutional configs.

Type: string; default `master`; hidden.

### `--custom_config_base`

Base directory for Institutional configs.

If you're running offline, Nextflow will not be able to fetch the institutional config files from the internet. If you don't need them, then this is not a problem. If you do need them, you should download the files from the repo and tell Nextflow where to find them with this parameter.

Type: string; default `https://raw.githubusercontent.com/nf-core/configs/master`; hidden.

### `--config_profile_name`

Institutional config name.

Type: string; hidden.

### `--config_profile_description`

Institutional config description.

Type: string; hidden.

### `--config_profile_contact`

Institutional config contact information.

Type: string; hidden.

### `--config_profile_url`

Institutional config URL link.

Type: string; hidden.

## Generic options

Less common options for the pipeline, typically set in a config file.

### `--version`

Display version and exit.

Type: boolean; default `false`; hidden.

### `--publish_dir_mode`

Method used to save pipeline results to output directory.

The Nextflow `publishDir` option specifies which intermediate files should be saved to the output directory. This option tells the pipeline what method should be used to move these files. See [Nextflow docs](https://www.nextflow.io/docs/latest/process.html#publishdir) for details.

Type: string; one of `symlink`, `rellink`, `link`, `copy`, `copyNoFollow`, `move`; default `copy`; hidden.

### `--skip_cleanup`

Keep the work directory after a successful run.

By default, the task directories of a run and its cache of downloaded remote inputs (`work/stage-<session>`) are deleted once every task has succeeded and the results are published (Nextflow `cleanup`), which frees most of the disk space a run uses. A cleaned run cannot be continued with `-resume`: use `--skip_cleanup` while you still expect to change parameters and resume. Failed runs keep their work directory for troubleshooting and `-resume`; remove old ones with `nextflow clean`. Cleanup needs real copies of the results, so it cannot be combined with `--publish_dir_mode symlink` or `rellink`.

Type: boolean; default `false`.

### `--email_on_fail`

Email address for completion summary, only when pipeline fails.

An email address to send a summary email to when the pipeline is completed - ONLY sent if the pipeline does not exit successfully.

Type: string; hidden.

### `--plaintext_email`

Send plain-text email instead of HTML.

Type: boolean; default `false`; hidden.

### `--max_multiqc_email_size`

File size limit when attaching MultiQC reports to summary emails.

Type: string; default `25.MB`; hidden.

### `--monochrome_logs`

Do not use coloured log outputs.

Type: boolean; default `false`; hidden.

### `--multiqc_config`

Custom config file to supply to MultiQC.

Type: file path; hidden.

### `--multiqc_logo`

Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file

Type: string; hidden.

### `--multiqc_methods_description`

Custom MultiQC YAML file with an HTML methods description, used instead of `assets/methods_description_template.yml`.

Type: string.

### `--validate_params`

Boolean whether to validate parameters against the schema at runtime

Type: boolean; default `true`; hidden.

### `--pipelines_testdata_base_path`

Base URL or local path to location of pipeline test dataset files

Type: string; default `https://raw.githubusercontent.com/bhagesh-h/methylarray/test-datasets/`; hidden.

### `--trace_report_suffix`

Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss.

Type: string; hidden.

### `--help`

Display the help message.

Type: boolean or string.

### `--help_full`

Display the full detailed help message.

Type: boolean; default `false`.

### `--show_hidden`

Display hidden parameters in the help message (only works when --help or --help_full are provided).

Type: boolean; default `false`.
