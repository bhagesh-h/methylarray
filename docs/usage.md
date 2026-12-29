# bhagesh-h/methylarray: Usage

This page explains the inputs and the main options of each step. Every parameter, with its default and help text, is listed in [parameters.md](parameters.md) and by `nextflow run bhagesh-h/methylarray --help` (add `--show_hidden` for the hidden ones).

## Introduction

The pipeline takes up to three input files:

| Parameter      | Required | Content                                                          |
| -------------- | -------- | ---------------------------------------------------------------- |
| `--input`      | yes      | Samplesheet: one row per array with its red and green IDAT files |
| `--phenotypes` | no       | Phenotype table: one row per sample with traits and covariates   |
| `--models`     | no       | Model definitions: the association models to run, in YAML        |

All three are validated against JSON schemas before any task starts, and checked against each other: every sample, column and model name must resolve, otherwise the run stops with a message that lists every problem.

## Samplesheet input

```bash
--input '[path to samplesheet file]'
```

The samplesheet is a CSV, TSV, YAML or JSON file with one row per array. The IDAT files can be local paths or URLs, and may be gzipped.

```csv title="samplesheet.csv"
sample,idat_red,idat_grn,plate,reported_sex,reported_age
S001,/data/idat/207059430159/207059430159_R01C01_Red.idat,/data/idat/207059430159/207059430159_R01C01_Grn.idat,P01,F,52
S002,/data/idat/207059430159/207059430159_R02C01_Red.idat,/data/idat/207059430159/207059430159_R02C01_Grn.idat,P01,M,47
```

| Column             | Required    | Description                                                                                                      |
| ------------------ | ----------- | ---------------------------------------------------------------------------------------------------------------- |
| `sample`           | yes         | Unique sample name. Letters, digits, `.`, `_` and `-` only                                                       |
| `idat_red`         | yes         | Red channel IDAT, ending in `_Red.idat` or `_Red.idat.gz`                                                        |
| `idat_grn`         | yes         | Green channel IDAT with the same prefix as the red file                                                          |
| `sentrix_id`       | no          | Chip barcode (10 to 14 digits). Taken from the file name when omitted; an error if it contradicts the file name  |
| `sentrix_position` | no          | Array position such as `R01C01`. Taken from the file name when omitted; an error if it contradicts the file name |
| `plate`            | no          | Processing plate, used as a technical covariate                                                                  |
| `well`             | no          | Plate well, such as `A1` or `H12`                                                                                |
| `batch`            | no          | Any further processing batch                                                                                     |
| `reported_sex`     | no          | `M` or `F`. Compared with the sex predicted from the array                                                       |
| `reported_age`     | no          | Age in years                                                                                                     |
| `replicate_group`  | no          | Arrays of one person share a value; one of them is analysed (see [Sample QC](#sample-qc))                        |
| `genotype_id`      | no          | Name of the person in the VCF file of `--genotypes` (see [External genotypes](#external-genotypes))              |
| `exclude`          | no          | `true` to exclude an array before analysis                                                                       |
| `exclude_reason`   | conditional | Required when `exclude` is `true`; recorded in `qc/sample_qc.tsv`                                                |

Each IDAT file may appear in only one row. The pipeline derives `sentrix_row` (such as `R01`) and `sentrix_col` (such as `C01`) from the array position.

An [example samplesheet](../assets/samplesheet.csv) is provided with the pipeline.

### From a folder of IDAT files

This writes a row for every red file that has a green file, with the barcode and position as the sample name. Replace the names with your own, for example from the sample list of the laboratory.

```bash
echo "sample,idat_red,idat_grn" > samplesheet.csv
find /data/idat -name '*_Red.idat*' | sort | while read -r red; do
    green="${red/_Red.idat/_Grn.idat}"
    [ -e "$green" ] || { echo "no green file for $red" >&2; continue; }
    name="$(basename "$red")"
    echo "${name%%_Red.idat*},$red,$green" >> samplesheet.csv
done
```

### From an Illumina SampleSheet.csv

The sample sheet of the array scanner has the columns `Sample_Name`, `Sentrix_ID` and `Sentrix_Position` below a line `[Data]`, and often `Sample_Plate` and `Sample_Well`. With the IDAT files in one folder per BeadChip:

```bash
awk -F, -v dir=/data/idat -v OFS=, '
    { gsub(/\r/, "") }
    /^\[Data\]/ { data = NR; next }
    data && NR == data + 1 { for (i = 1; i <= NF; i++) column[$i] = i; print "sample,idat_red,idat_grn,plate"; next }
    data && NF > 1 {
        array = $column["Sentrix_ID"] "_" $column["Sentrix_Position"]
        prefix = dir "/" $column["Sentrix_ID"] "/" array
        print $column["Sample_Name"], prefix "_Red.idat", prefix "_Grn.idat", ("Sample_Plate" in column ? $column["Sample_Plate"] : "")
    }' SampleSheet.csv > samplesheet.csv
```

Look at the file before the run: a spreadsheet program may have turned `Sentrix_ID` into a number such as `2.07E+11`. Sample names may only have letters, digits, `.`, `_` and `-`, and every array needs its own name.

## Phenotype table

```bash
--phenotypes '[path to phenotype table]'
```

A CSV or TSV file with a `sample` column that matches the samplesheet and any number of further columns. Each further column is a trait or covariate that models can name. Missing values are written as `NA` or left empty.

```tsv title="phenotypes.tsv"
sample	age	bmi	smoker
S001	52	24.1	no
S002	47	NA	yes
```

- Column names may not reuse samplesheet column names (for example `plate` or `reported_sex`) or the derived covariate names listed below.
- Samples in the phenotype table that are not in the samplesheet are ignored with a warning.
- Samples without a phenotype row are still processed, and are left out of the models that use phenotype columns.
- Only column names and sample counts are written to the logs, never phenotype values.

## Model definitions

```bash
--models '[path to models file]'
```

A YAML list with one entry per association model. Each model tests one trait against DNA methylation at every CpG, adjusted for its covariates.

```yaml title="models.yml"
- name: bmi
  trait: bmi
  trait_type: continuous
  transform: log
  covariates: [age, "@sex", "@cells", "@technical", "@ctrlpcs"]
- name: smoking
  trait: smoker
  trait_type: binary
  reference: "no"
  covariates: [age, "@sex", "@cells", sentrix_row, "@ctrlpcs"]
  block: plate
```

| Field             | Required    | Description                                                                                                                                    |
| ----------------- | ----------- | ---------------------------------------------------------------------------------------------------------------------------------------------- |
| `name`            | yes         | Unique model name; lower-case letters, digits and `_`. Used in output file names                                                               |
| `trait`           | yes         | Column tested for association                                                                                                                  |
| `trait_type`      | yes         | `continuous`, `binary` or `categorical`                                                                                                        |
| `transform`       | no          | Transformation of a continuous trait: `none` (default), `log`, `log2`, `log10`, `log1p`, `rint` (rank-based inverse normal) or `zscore`        |
| `reference`       | conditional | Reference level, required for binary and categorical traits                                                                                    |
| `contrasts`       | no          | Categorical traits only: a list of comparisons written `levelA-levelB`                                                                         |
| `covariates`      | no          | Columns or tokens to adjust for                                                                                                                |
| `block`           | no          | Column modelled as a random effect (limma `duplicateCorrelation`), for example `plate`                                                         |
| `subset`          | no          | Restrict the model to some samples: `{column: sex, equals: F}` or `{column: group, in: [a, b]}`                                                |
| `min_n`           | no          | Minimum number of complete cases (default 50, at least 10)                                                                                     |
| `sensitivity`     | no          | Fits with other cell covariates to compare with the model: a list of `no_cells` (without the cell fractions) and `cells12` (twelve cell types) |
| `stratify_by`     | no          | Column whose groups are also fitted one by one and combined by meta-analysis, for example `predicted_sex` or a study centre                    |
| `dose`            | no          | Binary and categorical traits only: a numeric column that the hits are tested against outside the reference group, for example `pack_years`    |
| `skip_dmr`        | no          | `true` to skip region analysis for this model                                                                                                  |
| `skip_enrichment` | no          | `true` to skip enrichment for this model                                                                                                       |
| `description`     | no          | Free text shown in the report                                                                                                                  |

Columns can come from the samplesheet, the phenotype table or the covariates the pipeline derives from the methylation data:

| Name or token    | Meaning                                                                                               |
| ---------------- | ----------------------------------------------------------------------------------------------------- |
| `predicted_sex`  | Sex predicted by the preprocessing route                                                              |
| `dnam_smoking`   | DNA methylation smoking score (McCartney et al. 2018)                                                 |
| `cc_<lineage>`   | Estimated fraction of one cell lineage: `cc_B`, `cc_CD4T`, `cc_CD8T`, `cc_NK`, `cc_Mono` or `cc_Gran` |
| `ctrlpc<k>`      | Principal component `k` of the control-probe intensities                                              |
| `refactor_<k>`   | Reference-free component `k` of the cell composition                                                  |
| `ancestry_pc<k>` | Genetic ancestry component `k` from the SNP probes                                                    |
| `@cells`         | `cc_CD4T`, `cc_CD8T`, `cc_B`, `cc_NK` and `cc_Mono` (granulocytes are the reference)                  |
| `@refactor`      | The reference-free components of the cell composition (`--refactor_components`)                       |
| `@ctrlpcs`       | The kept control-probe principal components (`--n_ctrl_pcs`)                                          |
| `@ancestry`      | The genetic ancestry components (`--n_ancestry_pcs`)                                                  |
| `@technical`     | `plate` and `sentrix_row`                                                                             |
| `@sex`           | `predicted_sex`                                                                                       |
| `@smoking`       | `dnam_smoking`                                                                                        |

A model stops the run before any task starts when it names a column found in none of these sources, lists its trait among its covariates (directly or through a token), or uses its `block` column as a covariate as well. Without `--models` the pipeline runs preprocessing, QC, probe filtering, cell composition, clocks, DNA methylation scores and the exploratory analysis, and no association models.

## Preprocessing

Select the method with `--preprocessing`, or run several with `--preprocessing parallel` ([below](#several-methods-side-by-side)). Every method writes the same SummarizedExperiment (see [docs/output.md](output.md)), so later steps do not depend on the choice.

| Method            | Steps                                                                                                                                                      | Masking                                                    |
| ----------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------- |
| `minfi` (default) | minfi import, `preprocessNoob` or `--minfi_norm funnorm`, `quantile` or `swan`                                                                             | Detection p-value from the non-specific signal, bead count |
| `sesame`          | SeSAMe `prepSesame` per array (`--sesame_prep`, default `QCDPB`)                                                                                           | SeSAMe quality mask, pOOBAH detection, bead count          |
| `enmix`           | minfi import, ENmix out-of-band background with RELIC dye-bias correction, optional quantile normalisation (`--enmix_quantile`), RCP probe-type correction | Detection p-value from the non-specific signal, bead count |
| `combined`        | the `enmix` steps, with the SeSAMe result computed on the same arrays                                                                                      | SeSAMe quality mask and pOOBAH detection, bead count       |

The detection p-value asks whether a signal is above the background. The usual background, the negative control probes, is too low: with it, most chrY probes are called detected in women, who have no Y chromosome. The `minfi` and `enmix` routes therefore take the background from the non-specific signal, the methylated signal at fully unmethylated probes and the unmethylated signal at fully methylated ones (Heiss and Just 2019). `--minfi_detection negative` gives minfi's `detectionP` (`QCinfo` for `enmix`). SeSAMe's pOOBAH, used by the `sesame` and `combined` routes, is stricter than both: it sets several times more values to missing.

SeSAMe processes each array on its own, so its results do not change when arrays are added to or removed from a run. The minfi-based methods (`minfi`, `enmix`, `combined`) read and correct the arrays in chunks of equal size, each with at least `--minfi_chunk_size` arrays (hidden, default 40; a smaller run is one chunk), on parallel worker processes when the task has several CPUs, which limits memory use and run time; Noob, SWAN, detection p-values and the ENmix background, RELIC and RCP steps work array by array, so the chunk size does not change the result. Funnorm, quantile normalisation and the ENmix quantile step need all arrays together and run in a second pass. Women and men differ on chrX and chrY, so all three normalise these chromosomes within each predicted sex (Funnorm does so for chrX only with more than ten arrays of each sex); this matters with `--keep_sex_chr`. minfi detection p-values mask far fewer values than SeSAMe, which also removes probes with known design problems; the `combined` method keeps the ENmix correction and applies the SeSAMe masks.

| Parameter            | Default       | Meaning                                                                                                               |
| -------------------- | ------------- | --------------------------------------------------------------------------------------------------------------------- |
| `--platform`         | `EPICv2`      | Array platform. The platform of every array is detected from its IDATs and must match                                 |
| `--sesame_prep`      | `QCDPB`       | `prepSesame` steps in order: quality mask, channel inference, non-linear dye bias, pOOBAH detection, noob             |
| `--minfi_norm`       | `noob`        | Normalisation of the `minfi` method: `noob`, `funnorm`, `quantile` or `swan`                                          |
| `--enmix_quantile`   | `false`       | Add ENmix quantile normalisation to the `enmix` and `combined` methods                                                |
| `--detection_pval`   | `0.05`        | Detection p-value threshold; values above it are set to `NA`                                                          |
| `--minfi_detection`  | `nonspecific` | Background of the detection p-values (`minfi`, `enmix`): `nonspecific` or `negative`                                  |
| `--min_beads`        | `3`           | Values measured by fewer beads are set to `NA`                                                                        |
| `--minfi_chunk_size` | `40`          | Hidden. Minimum number of arrays read and corrected together by the minfi-based methods; lower values use less memory |

The masked beta values are used for association testing, clocks and DNA methylation scores (association testing and clocks after the probe filter). The unmasked beta values are kept as a separate assay for steps that need complete data, such as cell-type deconvolution. No array or probe is removed during preprocessing; ENmix quality flags are reported in the QC table (`enmix_low_quality`) instead of being applied.

### Several methods side by side

`--preprocessing parallel` runs `minfi`, `sesame`, `enmix` and `combined` on the same arrays, each with the full analysis, and compares the results. `--parallel_methods` selects two or more of them:

```bash
nextflow run bhagesh-h/methylarray \
    -profile docker \
    --input samplesheet.csv \
    --phenotypes phenotypes.tsv \
    --models models.yml \
    --preprocessing parallel \
    --parallel_methods minfi,sesame \
    --outdir results
```

- Every method has its own folder in the output directory (`minfi/`, `sesame/` and so on) with the files that a run with this method alone writes, and `comparison/` has the tables and the report of the comparison ([docs/output.md](output.md#comparison-of-the-preprocessing-methods)).
- Sample QC is decided once: an array gets the worst status from any method, so it is left out for all methods when it fails with one. The column `status_method` of `sample_qc.tsv` has the status from the method alone. Of the arrays of one `replicate_group`, all methods keep the same one. The probe filter runs per method, since the methods set different values to missing.
- The preprocessing, the array QC with ewastools and the reference files run once. The analysis runs once per method, so the run time and the disk space of these steps grow with the number of methods.
- A limit that stops a run with one method also stops the parallel run. SeSAMe sets more values to missing than the other methods, so too many CpGs of the main cell reference can be missing, most likely with few arrays (`--min_reference_coverage`). Change the limit or leave the method out of `--parallel_methods`, and continue with `-resume`.
- The methods read the same intensities. Agreement between them shows that a result does not depend on the preprocessing; it does not replicate the result. Replicate arrays (`replicate_group`) show which method measures more precisely.
- Choose the method of the main analysis before looking at the association results, and report the others as a sensitivity analysis.

### Offline runs

Besides the containers, a run downloads these resources:

| Resource                                                      | Used by                        | For offline runs                                                                               |
| ------------------------------------------------------------- | ------------------------------ | ---------------------------------------------------------------------------------------------- |
| sesameData resources from ExperimentHub (about 45 MB)         | `sesame` and `combined` routes | `--save_reference` once, then `--sesame_cache <outdir>/references/sesame_cache`                |
| Peters et al. 2024 EPIC v2 manifest (about 300 MB), Zhou mask | probe annotation               | `--save_reference` once, then `--probe_annotation <outdir>/references/probe_annotation.tsv.gz` |
| ewastools source package                                      | sample QC                      | download once, pass the local path to `--ewastools_source`                                     |
| Zhou lab annotation of the SNP probes                         | sample QC with `--genotypes`   | download once, pass the local path to `--snp_annotation_source`                                |
| dnaMethyAge and DunedinPACE source packages                   | clocks                         | download once, pass the local paths to `--dnamethyage_source` and `--dunedinpace_source`       |
| dmrff source package                                          | regions                        | download once, pass the local path to `--dmrff_source`                                         |
| MSigDB GMT files                                              | enrichment                     | download once, pass the local paths to `--gene_set_gmts`                                       |
| KEGG pathways                                                 | enrichment                     | not cached: without network access KEGG is recorded as not run                                 |

The `minfi` and `enmix` routes use the manifest and annotation packages in their container and need no download. For example:

```bash
# once, with network access
nextflow run bhagesh-h/methylarray -profile docker --input samplesheet.csv --outdir results --save_reference

# later, offline (the source packages and GMT files downloaded to /refs beforehand)
nextflow run bhagesh-h/methylarray -profile docker --input samplesheet.csv --outdir results2 \
    --probe_annotation results/references/probe_annotation.tsv.gz \
    --ewastools_source /refs/ewastools.tar.gz \
    --dnamethyage_source /refs/dnaMethyAge.tar.gz \
    --dunedinpace_source /refs/DunedinPACE.tar.gz
```

Set `NXF_OFFLINE=true` so that Nextflow does not try to load the institutional configs from GitHub.

### Remote IDAT files

IDAT paths may be HTTPS URLs, for example GEO supplementary files. Some servers, including NCBI GEO, refuse many parallel downloads. If staging fails with HTTP 503, limit the number of parallel transfers in a custom config passed with `-c`:

```groovy
threadPool.FileTransfer.maxThreads = 4
filePorter.maxRetries = 10
```

Nextflow prints an "Unrecognized config option" warning for these two settings, but applies them.

## Sample QC

After preprocessing, every array gets a QC status (`PASS`, `FLAG`, `FAIL`, `REPLICATE` or `EXCLUDED`) with the reasons, in `qc/sample_qc.tsv`. No array is removed without a recorded reason. The checks:

- **IDAT files**: before the preprocessing, every pair of IDAT files is read once. An array fails when a file is damaged or incomplete, or when the red and the green file come from different arrays. The run goes on with the other arrays and warns in the log. A samplesheet path that does not exist, or an array of another platform, still stops the run.
- **Detection**: the fraction of probes with a detection p-value above `--detection_pval`. More than `--max_undetected_fraction` (default 10%) fails the array.
- **Sex**: the sex predicted by the preprocessing method and by ewastools from the normalised X and Y intensities, against `reported_sex`. If every prediction contradicts the reported sex, the array fails, since this usually means a sample swap. If the predictions disagree, or the ewastools X and Y intensities fall outside both the male and the female cluster (possible sex chromosome aneuploidy or contamination), the array is flagged. The ewastools prediction needs at least one reported female and one reported male.
- **Control probes**: the 21 Illumina BeadArray Controls Reporter metrics (bisulfite conversion, extension, hybridisation, staining, specificity, target removal, non-polymorphic) against Illumina's thresholds. Arrays below a threshold are flagged, not failed: the thresholds are guidance for troubleshooting the assay, and arrays with good data can miss a background ratio. The exception is failed bisulfite conversion, which raises methylation values everywhere: an array fails when the unconverted controls give more signal than the converted ones in both probe designs (Bisulfite Conversion I, green or red, and II; the ratios to the background do not count). When two or more arrays of one BeadChip miss a conversion control, the reason says so, because this points to the chip or its conversion batch. To see whether flagged arrays matter, set `exclude` for them and run again.
- **Contamination**: the ewastools SNP outlier score, the average log odds that the SNP probe beta values fit none of the three genotypes. Arrays above `--snp_outlier_threshold` (default -4, as recommended by the ewastools authors) fail.
- **Identity**: SNP genotypes of all arrays below the contamination threshold are compared. Arrays of one `replicate_group` with different genotypes, and arrays of different donors with the same genotypes (agreement above 0.9), are flagged.
- **Replicates**: two arrays of one person are not two independent observations; counted as such, they make P-values too small. Of the arrays of one `replicate_group`, only the one with status `PASS` and the most detected probes is analysed (a `FLAG` array when none passed); the others get the status `REPLICATE`. Arrays of a group whose genotypes differ are not replicates and stay in, flagged. Arrays that have the same genotypes without a shared `replicate_group` also stay in, flagged, since they can be a sample swap or identical twins: give them one `replicate_group` if they are one person. To analyse every array, use `--replicate_handling all`, with `block: replicate_group` in the association models.

| Parameter                   | Default                | Meaning                                                                |
| --------------------------- | ---------------------- | ---------------------------------------------------------------------- |
| `--max_undetected_fraction` | `0.1`                  | Largest fraction of undetected probes for a passing array              |
| `--snp_outlier_threshold`   | `-4`                   | Arrays with a higher SNP outlier score fail as possibly contaminated   |
| `--replicate_handling`      | `one_per_donor`        | One array per `replicate_group`, or `all`                              |
| `--genotypes`               |                        | VCF file with the genotypes of the individuals (see below)             |
| `--snp_annotation_source`   | Zhou lab annotation    | Alleles of the SNP probes (URL or local path), read with `--genotypes` |
| `--skip_ewastools`          | `false`                | Skip the control-probe, X/Y sex, contamination and identity checks     |
| `--ewastools_source`        | ewastools 1.8.2 source | ewastools source package (URL or local path), installed by the QC task |

ewastools is not available from conda or CRAN. The QC task installs it from its source package (a fixed GitHub commit) into the task directory, so it works with every profile. For runs without network access, download the file given by `--ewastools_source` once and pass its local path.

### SNP probes that do not genotype

Some SNP probes of the array read as heterozygous in almost everyone. No published list names them for EPIC v2, but kinship tools remove such SNPs from the data itself: MethylGenotyper (Jiang et al. 2024) drops SNPs that deviate from Hardy-Weinberg proportions with P below 1e-6 before it estimates relatedness. The pipeline applies the same limit to an excess of heterozygotes, tested in one array per donor (exact test, Wigginton et al. 2005). A deficit does not count, because a mixture of ancestries causes it at good SNPs. This limit can only be reached with 24 or more donors, so from 10 donors on SNPs heterozygous in more than 90% of them are left out too.

These SNPs are not used for the relatedness, the genotype agreement and the comparison with external genotypes. They add the same evidence to every pair, so with them unrelated pairs look slightly more alike. In simulations with 300 donors, identical pairs were always found and no unrelated pair was called related, with and without them. The contamination score and the identity conflicts come from ewastools and use all SNP probes.

The SNP probes find arrays of the same person, not relatives: Jiang et al. (2024) also found that the 53 autosomal SNP probes of EPIC cannot separate relatives from unrelated people.

### External genotypes

The identity check above compares the arrays with each other, so it cannot see that two samples were swapped when each person has one array. With genotypes from another source, such as a genotyping array or sequencing, `--genotypes` finds these swaps: the SNP probes of every array are compared with every individual of a VCF file (`.vcf` or `.vcf.gz`).

- **Which individual**: the samplesheet column `genotype_id`; without it, the individual named like the `replicate_group` or the `sample`.
- **Which SNPs**: the autosomal SNP probes of EPIC v2 with known alleles, about 44, by rs number (ID column) or hg38 position. At least 20 must be in the file. REF and ALT may be in either order, but on the forward strand. SNP probes that do not genotype are left out (see [below](#snp-probes-that-do-not-genotype)).
- **Result**: the log10 likelihood ratio of the same person against an unrelated one. An array matches above 60 times the number of comparisons, so the chance of any false match is at most 5%. In simulations with 300 arrays and 300 individuals, every array matched its individual with 35 or more SNPs, and none matched another one.

| `result`                    | Meaning                                                                    | QC status |
| --------------------------- | -------------------------------------------------------------------------- | --------- |
| `match`                     | the expected individual                                                    |           |
| `mismatch`                  | not the expected individual; `best_match` names the one it matches, if any | `FLAG`    |
| `unclear`                   | the evidence favours the expected individual, but is too weak              |           |
| `match_without_expectation` | no individual is expected, but one matches: check the names                |           |
| `not_in_genotypes`          | no individual is expected and none matches                                 |           |
| `too_few_snps`              | fewer than 20 SNPs measured in both                                        |           |

A mismatch does not remove the array: decide which side is wrong, then correct the samplesheet or set `exclude`. Close relatives and twins need care, because identical twins match each other.

The whole file is read, so cut a genome-wide file down to the SNPs of the array first:

```bash
curl -L https://raw.githubusercontent.com/zhou-lab/InfiniumAnnotationV1/175566c157b8cb902ba6d9d7525547fca41adbe5/Anno/EPICv2/EPICv2.hg38.snp.tsv.gz | gzip -dc | cut -f 10 | grep '^rs' | sed 's/_.*//' | sort -u > array_snps.txt
bcftools view -i 'ID=@array_snps.txt' -O z -o array_snps.vcf.gz genotypes.vcf.gz
```

## Probe filtering

The arrays with QC status `PASS` or `FLAG` go on to probe filtering. Every removed probe is listed with its reasons in `probe_filter/` (see [docs/output.md](output.md#probe-filtering)).

| Parameter                    | Default      | Meaning                                                                                                                                                   |
| ---------------------------- | ------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--probe_fail_fraction`      | `0.1`        | Remove probes with a detection p-value above `--detection_pval` in more than this fraction of arrays                                                      |
| `--bead_fail_fraction`       | `0.05`       | Remove probes masked for another reason (bead count, quality mask) in more than this fraction of arrays                                                   |
| `--snp_mask`                 | `common_1pt` | SNP mask: `common_1pt`, `common_5pt`, `afr`, `amr`, `eas`, `eur`, `sas` or `none`                                                                         |
| `--crosshyb_filter`          | `wgbs`       | Cross-hybridising probes to remove: `wgbs` (WGBS evidence), `blat` (any predicted off-target hit) or `none`                                               |
| `--illumina_filter`          | `false`      | Remove the probes of the two Illumina lists (see below) instead of only counting them                                                                     |
| `--remove_snp_like`          | `false`      | Remove CpGs whose betas look like the genotypes of a SNP (see below) instead of only marking them                                                         |
| `--exclude_probes`           |              | List of probe IDs or CpG names to remove (URL or path; first column of a text, CSV or TSV file)                                                           |
| `--keep_sex_chr`             | `false`      | Keep chrX and chrY probes                                                                                                                                 |
| `--replicate_probe_strategy` | `mean`       | `mean`: one row per CpG, the mean of its replicate probes; `best`: one probe per CpG; `legacy`: the mean of the EPIC v1 probes; `none`: one row per probe |
| `--probe_filters`            | `all`        | Filter steps to apply: `all`, `none` or a comma-separated list (see below)                                                                                |
| `--probe_annotation`         |              | Saved `probe_annotation.tsv.gz`, used instead of building it                                                                                              |

The probe annotation comes from two pinned sources: the Peters et al. 2024 extended EPIC v2 manifest (`--probe_manifest_source`, about 300 MB) and the Zhou lab InfiniumAnnotation mask (`--probe_mask_source`). Choose the SNP population that matches the study: the `common_*` masks use global allele frequencies. Values that failed detection or the bead count in only a few arrays stay in the data as `NA`.

`--probe_filters` takes the steps `non_cg`, `no_position`, `sex_chromosome`, `detection`, `bead_or_quality_mask`, `snp`, `zhou_general_mask` and `cross_hybridisation`; probes of the steps left out are kept and counted as `report_only_*` rows. Genotyping, somatic variant and control probes are always removed. Two examples:

```bash
--probe_filters sex_chromosome --replicate_probe_strategy none  # remove only chrX and chrY
--probe_filters none --replicate_probe_strategy best            # remove only duplicate probes
```

With `--replicate_probe_strategy mean`, a replicate that Peters et al. 2024 call inferior, or that titrates poorly in the Zhou lab annotation, is left out of the mean when the CpG has another replicate that passes every filter (step `poor_replicate` of the attrition table). `best` keeps the replicate that Peters et al. 2024 call superior, best in precision or best in sensitivity, then the one detected in most arrays. `legacy` first leaves out the replicates that are not the same probe as on EPIC v1 when the CpG has one that is (step `not_epicv1_probe`), then works like `mean`; it is meant for clocks and references made with EPIC v1. Its effect is small: of the 5,222 CpGs with replicate probes, 3,485 have only EPIC v1 probes, 1,665 have none, and 72 have both kinds. With `none`, rows are probe IDs: cell fractions then use the mean of the replicate probes, gene sets count a CpG as a hit when one of its probes is, and regions use one probe per position.

Probes with manifest position mismatches (Peters et al. 2024 `MismatchPos`) and probes with poor titration (Zhou) are report-only: they are annotated and counted in the attrition table (`report_only_*` rows), never removed.

The SNP masks hold known variants of reference populations. A variant that is rare there, or common only in the population of the study, is not in them, and its CpG then shows genotype instead of methylation. With at least 50 arrays the pipeline looks for such CpGs with the rule of MethylToSNP (LaBarre et al. 2019): the betas span at least 0.5, fall into three groups with clear gaps, and the groups lie at low, middle and high methylation. Only autosomal probes that passed the steps before are tested. The CpGs are listed (`probe_filter/<method>_filtered_snp_like.tsv`), counted as the row `report_only_snp_like` of the attrition table and marked in the association results (`snp_like`); the report says how many of them belong to clocks, scores and hits. They stay in the data, because a methylation QTL can give the same three groups without a variant under the probe: Andrews et al. (2016) recommend to mark such CpGs and to look at them rather than to remove them. `--remove_snp_like` removes them.

Illumina lists about 49,000 EPIC v2 probes that did not meet its performance expectations and about 190 probes with mapping inaccuracies, as files on the EPIC v2 product files page of its support site. They may not be redistributed, so the pipeline does not include them. Download them and pass `--illumina_flagged_probes` and `--illumina_mapping_inaccuracy` (Illumina's CSV files with an `IlmnID` or `Name` column, or one probe ID or CpG name per line): the probes are annotated (`illumina_flagged`, `illumina_mapping_inaccuracy`) and counted as report-only rows, not removed. With `--illumina_filter` they are removed, each list as its own step of the attrition table. They apply when the annotation is built, so not together with `--probe_annotation` from a run without them.

### Rules of Qi et al. 2025 (`-profile qi`)

`-profile qi` sets the sample QC and probe rules of Qi et al. 2025 and of their published script. The script is for EPIC v1; on EPIC v2 its probe lists cover few probes, so the profile uses their EPIC v2 counterparts. Combine it with a container profile (`-profile qi,docker`). Every value can be overridden on the command line; with `test`, name `qi` last.

| Rule of Qi et al.                                                                | In the profile                                                                                                                        |
| -------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| Arrays with a call rate of at most 96% (detection P 0.01) removed                | `--detection_pval 0.01 --minfi_detection negative --max_undetected_fraction 0.04`                                                     |
| Arrays with mismatched sex removed                                               | Sample QC, always on                                                                                                                  |
| Sample mix-ups by the correlation of the SNP probes                              | Genotype agreement of every pair of arrays (ewastools)                                                                                |
| Probes with detection P above 0.01 in 10% of the arrays removed                  | `--detection_pval 0.01 --minfi_detection negative --probe_fail_fraction 0.1`                                                          |
| Probes with fewer than 3 beads in 10% of the arrays removed                      | `--min_beads 3 --bead_fail_fraction 0.1`                                                                                              |
| Cross-reactive probes of Pidsley et al. 2016 removed                             | The same list (`--exclude_probes`, for probes shared with EPIC v1) and the BLAT hits of Peters et al. 2024 (`--crosshyb_filter blat`) |
| Probes of the Zhou masks `MASK_general_EUR` and `MASK_snp5_EUR` removed          | The EPIC v2 general mask and `--snp_mask eur`                                                                                         |
| Illumina's flagged and mapping-inaccuracy probes removed (their EPIC v2 studies) | `--illumina_filter`, with `--illumina_flagged_probes` and `--illumina_mapping_inaccuracy` from Illumina's support page                |
| Sex chromosomes removed                                                          | Default                                                                                                                               |
| Noob values (last step of the script)                                            | `--minfi_norm noob`; their article names stratified quantile normalisation (`--minfi_norm quantile`)                                  |
| IDOL cell fractions as covariates                                                | `--ewas_cells idol`                                                                                                                   |
| M-values beyond 3 interquartile ranges set to missing                            | `--ewas_outlier_iqr 3`                                                                                                                |
| Benjamini-Hochberg on the uncorrected P-values                                   | `--ewas_correction none`                                                                                                              |

Differences that remain:

- Single values that fail detection or the bead count are set to missing; the script keeps them when the probe passes.
- Probes are filtered after Noob, not before, which changes the betas only marginally.
- The script estimates the cell fractions from the unfiltered arrays, the pipeline from the filtered data. With the Illumina lists removed, slightly fewer than 90% of the reference CpGs remain, so the profile sets `--min_reference_coverage 0.85`.
- The bisulfite conversion score (GCT above 1.5) of the script is not computed; the control-probe metrics of ewastools flag arrays instead.
- The probe lists and the settings file that the script reads are not published, so the probes cannot be matched one by one.
- The association models are limma models. The script fits robust regressions of the trait on methylation and mixed models over repeated samples.
- The Illumina lists may not be redistributed. Without them, the profile warns and removes no probe for them.

## Cell composition

With `--tissue blood` (default), leukocyte fractions are estimated with EpiDISH (robust partial correlations) from the filtered, CpG-level beta values without masking. The main reference is `cent12CT` (12 cell types, Luo et al. 2023); `centDHSbloodDMC` (7 types) is reported for comparison. As a cross-check with a different reference and method, the six cell types of the IDOL reference of FlowSorted.Blood.EPIC (Salas et al. 2018; 450 IDOL-optimised CpGs, staged from `--idol_reference` at a fixed commit) are estimated with Houseman's constrained projection and compared with the cent12CT lineages (`--skip_idol` turns this off). Reference CpGs are matched through their EPIC v1 and 450K IDs as well as the CpG ID, because some CpGs have new names on EPIC v2. The run stops if less than `--min_reference_coverage` (default 90%) of the CpGs of `cent12CT` are present. The other two references are only for comparison: below the limit they are left out, and the coverage table says so. EPIC v2 does not measure 21 of the 327 autosomal CpGs of `centDHSbloodDMC`, so its coverage is 94% at most. Use `--tissue other` for tissues without a blood reference.

### Without a reference of the cell types

Most tissues have no methylation reference of their cell types. With `--tissue other` the pipeline therefore computes reference-free components of the cell composition with the ReFACTor algorithm (Rahmani et al. 2016): a principal component analysis of the 500 CpGs that follow the main axes of variation best. Predicted sex and the control-probe components are removed first, so that the components do not follow the batches. Models take them as covariates with `@refactor`:

```yaml
- name: exposure
  trait: exposure
  trait_type: binary
  reference: "no"
  covariates: [age, "@sex", "@refactor"]
```

- The components are not cell fractions and have no cell-type name. `refactor_associations.tsv` shows what they follow (age, batch, plate and, in blood, the estimated fractions).
- The trait is not used to compute them. If the trait itself changes the main axes of variation, holding them can hide its associations; the design check of the model flags a component that follows the trait. Compare with a model without them.
- `--refactor_components` (default 6, the value of the authors for blood) sets their number, at most one per ten arrays. Fewer than ten arrays give none.
- In a comparison of five methods, ReFACTor, ISVA and SmartSVA had the best balance of power and accuracy (Brägelmann and Lorenzo Bermejo 2019); two other comparisons recommend surrogate variable analysis (McGregor et al. 2016, Kaushal et al. 2017), which depends on the trait and would have to be computed for every model. No method removes all false positives.
- With `--refactor` they are computed for blood as well, for example to look for variation that the blood reference misses. `@cells` stays the first choice there.

## Epigenetic clocks

Clocks are computed with dnaMethyAge and DunedinPACE on the detection-masked beta values of the arrays that passed QC, after the probe filter, averaged per CpG, as in studies that apply the sample and probe rules of Qi et al. (2025) before computing clocks; Qi et al. themselves compute no clocks. Clock CpGs removed by the filter are treated like CpGs that EPIC v2 does not measure. The reference means are the same for every array, so a removed CpG no longer separates people: age acceleration changes little, while the level of a clock can shift. To compute the clocks on every CpG, run with `--probe_filters none`, which also leaves the association tests unfiltered. Values that failed detection are set to the CpG's mean over the other arrays. CpGs that EPIC v2 does not measure take the reference means of dnaMethyAge, and DunedinPACE returns NA when less than `--dunedinpace_min_probes` of its CpGs are present. `clocks/clocks_coverage.tsv` reports the coverage of every clock, by number of CpGs and by share of the absolute weights.

Clocks with less than `--min_clock_coverage` (default 80%) of their CpGs in the data are marked as low coverage in that table, in MultiQC and with a star in the report. They are still computed and tested: the missing CpGs have the same value in every array, so they shift the ages and usually weaken the associations. Compare accelerations of such a clock, not ages, and do not read a missing association as evidence of none.

Horvath recommends raw beta values for his 2013 clock, because it has its own normalisation step. The pipeline gives it the values of the preprocessing route, like every other clock. On the six public test arrays, the ages from raw and from Noob values differ by at most 2.3 years (correlation 0.98), so this matters for single ages more than for comparisons between arrays.

| Parameter                  | Default                  | Meaning                                                   |
| -------------------------- | ------------------------ | --------------------------------------------------------- |
| `--clocks`                 | 15 clocks (see schema)   | Comma-separated dnaMethyAge clock names and `DunedinPACE` |
| `--dunedinpace_min_probes` | `0.8`                    | Minimum share of DunedinPACE CpGs in the data             |
| `--min_clock_coverage`     | `0.8`                    | Mark clocks with a smaller share of their CpGs            |
| `--skip_clocks`            | `false`                  | Skip the clocks                                           |
| `--dnamethyage_source`     | dnaMethyAge 0.2.0 source | dnaMethyAge source package (URL or local path)            |
| `--dunedinpace_source`     | DunedinPACE 0.99.0       | DunedinPACE source package (URL or local path)            |

PCGrimAge needs the reported age and sex (`reported_age`, `reported_sex` in the samplesheet); arrays without them get NA. Age acceleration is computed when at least six arrays have a reported age. GrimAge, GrimAge2 and FitAge need licensed coefficients and are not available. BernabeuE2023c (cAge) is not in the default list: dnaMethyAge 0.2.0 fails for it when an array's estimate is below 20 years. A clock that fails gives NA, with the error in the notes of `clocks/clocks_coverage.tsv`. Cell-adjusted age acceleration (`ieaa_`) is the residual on age and the `cent12CT` lineages other than granulocytes, the cells that `@cells` holds in the association models. Published intrinsic age acceleration (IEAA, Horvath) adjusts for other cell types, so the values are not interchangeable. It needs at least five residual degrees of freedom, so at least 12 arrays with ages. Neither dnaMethyAge nor DunedinPACE is on conda or CRAN: the clock task installs them from their source packages at fixed GitHub commits. For runs without network access, download the two files once and pass their local paths.

### Methylation QTLs and genotype-robust clocks

Many clock CpGs are under genetic control: their methylation depends on a nearby genotype (a cis-meQTL), whose allele frequencies differ between populations. With a meQTL table (`--meqtl`), the pipeline:

- marks the clock CpGs with a cis-meQTL (`meqtl` column of `clocks/clocks_weights.tsv`) and shows each clock's weight on them in the report
- computes every clock again with the CpGs that have a common SNP or a cis-meQTL held at their mean over the arrays (`clocks/clocks_robust.tsv`), after Meeks et al. (2025), and repeats the phenotype associations with these accelerations (`genotype-robust` version)
- reports, per association model, how many hits have a cis-meQTL compared with all tested CpGs (`ewas/ewas_summary_meqtl.tsv`)

The pipeline does not ship meQTL data. The table needs a `cpg` column (450K, EPIC v1 or EPIC v2 names); `cistrans` (TRUE for cis) and `pval` are used when present, keeping cis associations with P < `--meqtl_p` (default 1e-8). For the GoDMC blood meQTLs (Min et al. 2021), download `assoc_meta_all.csv.gz` (about 6 GB) from the GoDMC database and keep the cis associations below the threshold once, which gives a file of a few MB:

```bash
zcat assoc_meta_all.csv.gz | awk -F, 'NR == 1 || ($11 == "TRUE" && $5 + 0 < 1e-8)' | gzip > godmc_cis.csv.gz
```

Then run with `--meqtl godmc_cis.csv.gz`. Check the terms of use of the meQTL resource before sharing derived results. GoDMC is based on people of European ancestry, so it misses meQTLs that are common only in other populations.

## Clocks, scores and cell fractions

After the clocks, scores and cell composition, the pipeline relates them to each other and to the data it has: how the accelerations of the clocks (residuals on reported age) and the scores agree, how they follow the cell fractions, whether the DNA plate or BeadChip explains part of them, how each goes with every phenotype column (plain, with the cell fractions held, and with chosen covariates held), and what characterises the bottom and top quarters of each acceleration. Phenotype columns are used as they are: numeric columns with more than two values as continuous, two-value columns as binary. Code categorical traits with more levels as separate yes/no columns if they should be included. The tables are in `biomarkers/` and the plots in the report; neither shows values of single arrays.

Clocks can follow a trait only because both follow a third variable. Men are ahead of women on most clocks, and GrimAge contains a DNA methylation estimate of pack-years (Lu et al. 2019), so any trait that is more common in men or in smokers goes with it. `--clock_covariates` names the covariates to hold, `@sex` by default:

```bash
--clock_covariates '@sex,smoking,pack_years'
```

It takes samplesheet and phenotype columns, and the tokens `@sex` (reported sex), `@cells` (blood cell lineages other than granulocytes), `@smoking` (DNA methylation smoking score) and `@ancestry` (genetic ancestry components). A list replaces the default, so name `@sex` in it to keep sex held. Each test is one model with the phenotype and the covariates together, on the arrays with complete values; age is always held for accelerations, and a covariate is left out of the test of itself. The figures show these tests; the unadjusted ones stay in the table as the version `plain`. Prefer recorded smoking over `@smoking` for GrimAge: both are estimated from smoking-related DNA methylation, so holding the score can remove real signal. The names are checked before the first task starts.

With at least 20 men and 20 women by reported sex, every association is also tested in each sex, and the difference between the sexes is tested. A result that is significant in men and not in women does not show a difference: the smaller group may only have less power. Read the test of the difference for that. The covariates can act differently in each sex, because the models of men and women are separate.

### Counts, scales, many zeros and follow-up times

By default a phenotype is continuous or binary. `--phenotype_types` names columns that need another model:

```bash
--phenotype_types 'cigarettes:count,stage:ordinal,plaque:conditional,followup/event:survival,frail:binary'
```

| Type          | For                                                           | Model                                                                                            |
| ------------- | ------------------------------------------------------------- | ------------------------------------------------------------------------------------------------ |
| `count`       | whole numbers from 0                                          | negative binomial regression, rate ratio                                                         |
| `ordinal`     | levels written as numbers in order, at least three            | proportional odds model, odds ratio of a higher level                                            |
| `conditional` | many zeros, else positive (plaque thickness, drinks per week) | above zero or not (odds ratio), and the amount among those above zero (ratio of geometric means) |
| `survival`    | time to an event, as `time/event`                             | Cox regression, hazard ratio, with a test of proportional hazards                                |
| `binary`      | two values, when an odds ratio is wanted                      | logistic regression, odds ratio                                                                  |

Here the phenotype is the outcome and the clock, score or cell fraction the exposure, with age and the covariates of `--clock_covariates` held. The columns also stay in the default tests, except follow-up times.

### Mediation

`--mediation` takes a table with the models to test, for example whether a clock lies between smoking and lung function:

```csv
exposure,mediator,outcome,sex
smoking,DunedinPACE,lung_function,each
```

Names are phenotype columns, clocks, scores (`dnam_smoking`) or cell values (`Gran`, `mdNLR`). `sex` is optional: `all` (default), `men`, `women` or `each`. Only the models in the table are run, with `--mediation_sims` bootstrap samples (default 5000). A mediated effect is causal only if the exposure comes first, then the mediator, then the outcome, and no unmeasured cause links them. Data from one time point cannot show this, so read the result as consistent with mediation, not as proof.

### Genotypes of the SNP probes

The array has about 60 probes that read common SNPs, which the sample QC uses to recognise people. `--snp_associations` also tests them against the clocks (as age acceleration) and scores: the effect per allele in a linear model with sex, reported age and the genetic ancestry components held, for autosomal SNPs with at least 10 carriers of the rarer allele. This is exploratory. The SNPs were chosen to tell people apart and not for their biology, and the studies that found loci for the clocks needed more than 40,000 people (McCartney et al. 2021). A few hundred arrays find only large effects: the column `detectable` gives the smallest effect that a test finds with a power of 80%. No hit is therefore no evidence against genetic effects on a clock.

### Without reported ages

Without reported ages for at least 20 arrays there is no acceleration. The clocks that estimate age, telomere length or cell divisions are then left out of these analyses, because their raw values follow age and so does any phenotype that goes with age. DunedinPACE (a pace) and the DNA methylation scores are kept. The clock values themselves are always in `clocks/`.

## Exploratory analysis

The arrays that passed QC are summarised with two principal component analyses:

- Control-probe PCs (Lehne et al. 2015): the non-negative control probes of both channels, read by ewastools, describe technical variation such as bisulfite conversion, staining and hybridisation. Predicted sex is removed from every control probe first, because some normalisation controls differ between women and men; otherwise one PC follows sex and collides with `@sex`. `--n_ctrl_pcs` (default `auto`: the smallest number explaining at least 90% of their variance, at most 20) are kept as covariates.
- Variance partition (`--variance_partition_cpgs`, default 20,000; `--skip_variance_partition`): for each of the most variable CpGs (M-values), the share of its variance explained by DNA plate, BeadChip, Sentrix row, batch and sex (random effects) and age and five cell lineages (fixed effects), from one linear mixed model per CpG with lme4 and variancePartition (Hoffman and Schadt 2016). Each model is fitted from several starting values and the fit with the highest likelihood is kept. Variables with one value, categorical variables with as many levels as half the arrays, and variables missing in more than 10% of the arrays are left out. It needs at least 10 arrays with complete variables.
- Genetic ancestry components (`--n_ancestry_pcs`, default 4; `--skip_ancestry`): without genotype data, the CpG probes with a common SNP (minor allele frequency 5% or more within 5 bp of the 3' end, Zhou lab mask) and the rs probes carry the genotypes. With `sesame` and `combined`, whose quality mask removes these CpGs, the values from before the mask are used where the probe was detected. Following the EpiAnceR+ approach (Höffler et al. 2025), the CpG beta values are first residualised for the control-probe PCs, the PCs of the cell fractions, sex and age, so that technical and biological variation does not drive the components; the rs genotypes are added and a PCA gives the components. `ancestry_pcs_associations.tsv` and the report show what each component captures. Use them as covariates with `@ancestry` when the arrays come from people of different ancestries. They need at least 10 arrays; they are no replacement for genotype data, and clock accelerations can differ between ancestries through calibration error (see the report).
- PCA of the `--n_variable_cpgs` (default 50,000) most variable CpGs of the filtered data, on the M-value scale and centred, after sex-chromosome, SNP and cross-hybridising probes were removed by the probe filter (they would otherwise give components for sex and genotype). The CpGs are ranked by the variance of their beta values: ranked by M-value variance, the selection fills with CpGs near 0 or 1, where small beta differences become large M-value differences. `--n_pcs` (default `auto`: the random matrix theory estimate of `isva::EstDimRMT`, at most 20) components are tested for association with plate, batch, Sentrix ID and row, detected fraction, control-probe PCs, predicted sex, age, cell lineages and every phenotype column. A strong association of a top component with plate or Sentrix row points to a batch effect that the models should include (`@technical`, `@ctrlpcs`); the variables are not part of the PCA, they are tested against it. The report colours the associations by adjusted R-squared, because a variable with many levels, such as the BeadChip, has a high R-squared by chance (about the number of levels divided by the number of arrays); MultiQC shows -log10 P, as ChAMP's `champ.SVD` does.

Arrays far from the others on PC1 and PC2 are flagged in `pca_outliers.tsv` and the report (robust Mahalanobis distance above the chi-square 0.999 quantile). They are not removed: check them against the sample QC and exclude them in the samplesheet (`exclude`) if needed.

## Association models

Each model of `--models` is tested at every CpG of the filtered data with limma: a linear model on M-values with the trait and the covariates, moderated with `eBayes(trend = TRUE, robust = TRUE)`, and `duplicateCorrelation` when `block` is set (its consensus correlation is one value per model, estimated on a fixed random set of 50,000 CpGs). The same model on beta values gives the effect as a difference in beta (`delta_beta`). Test statistics are corrected for bias and inflation with bacon (van Iterson et al. 2017), and the genomic lambda is reported before and after.

`--ewas_correction` decides which statistics define the hits: `bacon` (default) or `none` (the uncorrected P-values). The summary, the report, the regions and the enrichment all follow it, so their hits agree. `ewas_<model>_stats.tsv.gz` has both versions. bacon estimates the null distribution from the data: when a large share of all CpGs is truly associated with the trait (age, for example), part of that signal can be taken for inflation; compare the two versions then. It also needs many CpGs: with a few thousand (`--probe_filters` or `--exclude_probes` that leave a small set) it can estimate an inflation below 1, and about 7% instead of 5% of the hits at FDR 0.05 are then false. Use `none` for such a set. The cell-type-specific tests are not corrected.

- Covariate tokens: `@cells` adds five cell lineages (CD4 T, CD8 T, B, NK cells and monocytes; granulocytes are the reference; with `--ewas_cells idol` the IDOL fractions, neutrophils being the reference), `@ctrlpcs` the kept control-probe PCs, `@ancestry` the genetic ancestry components, `@technical` plate and Sentrix row, `@sex` the predicted sex, `@smoking` the DNA methylation smoking score (`dnam_smoking`). `@smoking` holds a score that is itself made of smoking-related CpGs of the same data. It can remove real signal at these CpGs, and for traits that smoking affects, such as lung function or inflammation, it can remove part of the effect. Prefer recorded smoking when you have it; the report counts the score CpGs among the hits of such a model.
- Arrays with a missing trait or covariate are left out of that model and listed with their reason. A model with fewer complete cases than its `min_n` is reported as not tested.
- CpGs with too few values are left out of a model, because their estimates would rest on a handful of arrays. A CpG needs a value in as many arrays as the model has coefficients, plus 10 (or half of the remaining arrays, when that is fewer). The same rule holds within every group of `stratify_by`. It matters mostly with a probe filter without the detection step; the default filter removes such probes earlier.
- Before testing, the trait is checked for association with plate and Sentrix row, every covariate for collinearity (VIF), and every numeric covariate against the trait. Confounding is flagged in `ewas_<model>_design_check.tsv`. A methylation-derived covariate (cell fractions, control-probe or ancestry PCs, a DNA methylation score) that follows the trait is flagged too: Uddin et al. (2022) showed that adjusting for methylation PCs that the trait drives can hide its whole association. Consider leaving such a covariate out, or compare the model with and without it.
- Thresholds: FDR < 0.05, `--p_epigenome_wide` (default 9e-8, the EPIC threshold of Mansell et al. 2019) and `--p_suggestive` (default 1e-5).
- Several models: the summary adds a study-wide threshold, `--p_epigenome_wide` divided by the effective number of independent tests across the tested models and contrasts (Meff, Galwey 2009). Meff comes from the correlation of their t statistics over the CpGs, which under the null follows the correlation of the traits; it lies between 1 and the number of tests.
- `sensitivity` fits the same arrays with other cell covariates and reports how many hits stay (same direction, FDR < 0.05), the ratio of the effects and the correlation of t. A hit that disappears without the cell fractions, or with finer ones, may come from the cell composition. With `cells12` neutrophils are the reference.
- `stratify_by` fits every group of the column with at least 20 arrays (at most 10 groups) with the same covariates; covariates that do not vary within a group are left out of it. The estimates are combined by an inverse-variance fixed-effect meta-analysis, with Cochran's Q and I squared for differences between the groups (Cochran 1954, Higgins et al. 2003). With `--ewas_correction bacon`, bias and inflation are corrected in every group before they are combined. The regions and the enrichment use the main model, not the meta-analysis.
- `dose` tests the hits against a numeric measure among the arrays outside the reference group, with the covariates of the model. It needs at least 20 such arrays and does not use `block`. The hits were chosen with the same arrays, so it shows whether the association follows the measure; it is not a replication.
- Cell-type-specific association (not with `--skip_cell_ewas`): every model with a binary or continuous trait and blood cell fractions is also fitted with the CellDMC design of EpiDISH (Zheng et al. 2018). Beta values are modelled on the six cell lineages, the trait times each lineage and the other covariates of the model, without an intercept. Each interaction asks whether the trait changes methylation within one lineage, which separates a change inside a cell type from a shift in cell composition. The estimates equal those of CellDMC's per-CpG linear model; the pipeline fits all CpGs at once with limma (with the model's `block`, if any) and tests each interaction with an ordinary t-test, with FDR within each lineage. Lineages with a median fraction below 5% or a genomic lambda above 1.3 are marked unreliable and left out of the report's plots and top tables: with small fractions the interaction estimate is unstable and can give thousands of false hits. The results are only as good as the cell fractions. To change the limits, add `--min_cell_fraction` and `--max_cell_lambda` to the `ext.args` of `EWAS_LIMMA` in a custom config (keeping the arguments of `conf/modules.config`), for example `--min_cell_fraction 0.03 --max_cell_lambda 1.5`.

### What is known about the hits

The hits of every model are compared with other sources, on the statistics of `--ewas_correction`:

- **CpGs of clocks, scores and known traits**: Fisher's exact test of the hits among the CpGs of every clock and DNA methylation score, against all tested CpGs. `--cpg_sets` adds other sets, for example the CpGs of published traits from the [EWAS Catalog](https://www.ewascatalog.org) (Battram et al. 2022). The report says when hits are CpGs of the smoking score and no covariate of the model names smoking.
- **An external association study** (`--external_ewas`): the direction of the hits, the correlation of z and the replication of the hits of the external study. An external hit is replicated when it has the same direction and FDR < 0.05, with the FDR over the external hits only. Neighbouring CpGs are correlated, so the sign tests are optimistic. Arrays that are in both studies make the agreement meaningless.
- **Gene expression** (`--eqtm`): genes whose expression goes with the methylation of a hit in a published table, and the share of pairs with a negative effect. These genes are also tested for gene set enrichment (GO, KEGG and `--gene_set_gmts`, not with `--skip_enrichment`). The background is every gene of the table with a tested CpG, not all genes, and the test accounts for the number of CpGs per gene: a gene linked to many CpGs has more chances of a hit.
- **Purified cell types** (`--cell_type_reference`): the methylation of the hits in sorted cells. The report gives the share of hits that differ by more than 0.2 between two cell types, against CpGs with the same mean methylation in your data. A share above the expected one is a hint that the cell composition explains part of the association, even when the model holds cell fractions. Compare it with the model key `sensitivity`.

| Parameter               | Default | Meaning                                                                                                                                              |
| ----------------------- | ------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--external_ewas`       | none    | Table with `cpg` and `effect` or `z`; `p` and `label` (several studies in one table) are optional                                                    |
| `--external_ewas_p`     | `9e-8`  | CpGs of the external study below this P are its hits. Use `1` for a table that lists only published hits. Without P and z, every CpG is a hit        |
| `--cpg_sets`            | none    | GMT file (set, description, CpGs) or a table with `set` and `cpg`                                                                                    |
| `--eqtm`                | none    | Table with `cpg` and `gene`; `effect`, `p` and `cistrans` are optional, and only cis pairs are kept when `cistrans` is there                         |
| `--eqtm_p`              | `1e-5`  | Keep pairs with a smaller P                                                                                                                          |
| `--cell_type_reference` | none    | GEO series matrix with beta values and the sample characteristic `cell type`, or a table with `cpg` and one column of mean beta values per cell type |

CpG names can be from the 450K, EPIC v1 or EPIC v2 array. The pipeline ships none of these tables; check the terms of use of a resource before you share results.

A reference for blood is [GSE110554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110554) (Salas et al. 2018): 37 EPIC v1 samples of sorted neutrophils, monocytes, B cells, CD4 T cells, CD8 T cells and natural killer cells. Mixtures in the file are left out.

```bash
--cell_type_reference https://ftp.ncbi.nlm.nih.gov/geo/series/GSE110nnn/GSE110554/matrix/GSE110554_series_matrix.txt.gz
```

The file has 208 MB. With `--save_reference`, the table of means is kept as `references/cell_type_reference.tsv.gz`, which later runs can take instead.

## Differentially methylated regions

For every tested model, regions are called from the same statistics as the hits of the CpG-level analysis (`--ewas_correction`; with `bacon` also the estimates and standard errors are corrected), by two methods:

- DMRcate (Peters et al. 2015): kernel smoothing of the moderated t-statistics along the genome (`--dmr_lambda` 1000 bp, `--dmr_c` 2). DMRcate's own EPIC v2 annotation step is not used, because it downloads the probe manifest and gene annotation during the run; the pipeline's probe annotation provides the positions and genes. Cross-hybridising probes, which DMRcate can remap to their off-target locus, are removed by the probe filter by default.
- dmrff (Suderman et al. 2018): regions of neighbouring CpGs (at most 500 bp apart) whose combined effect is significant after Bonferroni correction, accounting for the correlation between CpGs.

Region-level statistics are optimistic; the consensus of both methods is the more reliable result. `--skip_dmr` skips regions for every model, `skip_dmr: true` in the models file for one model. dmrff is not on conda or CRAN: the region task installs it from its source package at a fixed GitHub commit (`--dmrff_source`).

## Gene set enrichment

For every tested model, the CpGs at FDR < 0.05 are tested for enrichment against all tested CpGs with missMethyl, which corrects for the number of CpGs per gene (a gene with many CpGs is otherwise more likely to contain a significant one):

- GO (`gometh`), with the annotation packages in the container.
- KEGG (`gometh`): the pathways are downloaded from the KEGG REST service during the run. KEGG offers only its current release, so a later run can give other results: the summary and the report record the release or last update of KEGG, the date of the run and the number of pathways. GO and the GMT collections have fixed versions. Without network access KEGG is recorded as not run in the summary, and the other collections still run.
- Every GMT file of `--gene_set_gmts` (`gsameth`): by default MSigDB 2025.1 Hallmark and Reactome, with Entrez gene IDs. Download them once and pass local paths for runs without network access.

| Parameter                  | Default                   | Meaning                                                                  |
| -------------------------- | ------------------------- | ------------------------------------------------------------------------ |
| `--enrichment_collections` | `GO,KEGG`                 | missMethyl `gometh` collections, or `none`                               |
| `--gene_set_gmts`          | MSigDB Hallmark, Reactome | Comma-separated GMT files with Entrez IDs (URLs or paths); empty to skip |
| `--enrichment_min_hits`    | `10`                      | Minimum number of CpGs at FDR < 0.05 for a contrast to be tested         |
| `--skip_enrichment`        | `false`                   | Skip enrichment for every model (`skip_enrichment: true` for one model)  |

The same significant CpGs are also tested for genomic context with KnowYourCG: all of them, and separately those with higher and those with lower methylation (sign of `delta_beta`), against all tested CpGs, in the knowledgebases of `--kycg_databases` (EPIC v2: chromatin states, transcription factor binding sites, histone marks, CTCF binding, A/B compartments, imprinting DMRs, gene features). CpGs are matched to the probe IDs of the knowledgebases through the probe annotation. Fisher's exact test gives a log2 odds ratio and P, with the FDR within each knowledgebase. The knowledgebases are downloaded from ExperimentHub once per run (about 200 MB with TFBS); keep them with `--save_reference` and pass `--kycg_cache references/kycg_cache` for runs without network access. `--skip_kycg` turns it off.

## DNA methylation scores

Scores are weighted sums of the beta values of published CpG sets, computed like the clocks on the detection-masked beta values of the arrays that passed QC: smoking, alcohol and BMI (McCartney et al. 2018; 233, 450 and 1,109 CpGs) and IL-6 (Stevenson et al. 2021; 35 CpGs). The published weights apply to beta values, without scaling: the IL-6 paper states it, and the scoring script of the group behind the other three (MethylDetectR, Hillary and Marioni 2020) converts M-values to beta values first and uses the same weights. That script gives missing CpGs their training mean; here they drop out of the sum, which shifts a score by the same amount in every array. Compare scores within a run, not their absolute values between array types. The weights are stored in `assets/dnam_scores` with their sources and licences. Select scores with `--dnam_scores` or skip them with `--skip_dnam_scores`. The smoking score (`dnam_smoking`) is the `@smoking` model covariate.

### CpG signatures

`--cpg_signatures` computes other published CpG lists as one score per array, for example the CpGs that a study found for an exposure, a mutation or a disease that you did not measure. The table (CSV or TSV, may be gzipped) has one row per CpG:

| Column      | Meaning                                                                                                           |
| ----------- | ----------------------------------------------------------------------------------------------------------------- |
| `signature` | Name of the signature; one table can hold several                                                                 |
| `cpg`       | CpG name from the 450K, EPIC v1 or EPIC v2 array                                                                  |
| `weight`    | Published weight for beta values. The score is the weighted sum                                                   |
| `direction` | `1` or `-1`, when there are no weights. The score is the mean of the standardised beta values times the direction |

```text
signature,cpg,direction
exposure,cg05575921,-1
exposure,cg03636183,-1
```

The scores (`sig_<signature>`) are tested against the phenotypes, cell fractions and batches like the other scores. A score can always be computed, also when the signature has no meaning in your data. The pipeline therefore tests whether the CpGs of a signature vary together: their mean correlation, each CpG turned to its direction, is compared with that of 200 random CpG sets with the same mean methylation and directions. The match matters, because CpGs of intermediate methylation follow the cell composition and correlate more than others. The test is repeated with the cell lineages held. Read the result like this:

- not above the random sets: the signature does not measure one process in these arrays; do not interpret the score;
- above them only without the cell fractions held: the signature follows the cell composition;
- above them in both: the CpGs share variation that the cell fractions do not explain. This does not prove that its cause is the exposure or disease the signature is named after. CpGs that are close to each other in the genome also vary together.

Like the scores, signatures use all CpGs measured on the array. `cpg_signatures_summary.tsv` counts how many of them pass the probe filter.

## GEO submission files

`--export_geo` writes the processed and raw-intensity matrices that GEO asks for with a methylation array submission, for the arrays that passed sample QC (`geo/`): normalised beta values with detection p-values, and the unnormalised methylated and unmethylated signal read from the IDAT files. Columns carry the samplesheet sample names; rename them before submission if they identify participants. Submit the IDAT files as the raw data and complete the GEO metadata sheet from `geo_samples.tsv`. The export reads every IDAT file again and needs memory similar to the minfi preprocessing.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run bhagesh-h/methylarray --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow.log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run bhagesh-h/methylarray -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also write such a file interactively with `nf-core pipelines launch bhagesh-h/methylarray`.

### Work directory cleanup

A run writes every intermediate file to the Nextflow work directory (`work/` by default), which is often many times the size of the results. When a run finishes successfully, the pipeline deletes the task directories of that run (Nextflow `cleanup`) and the run's cache of downloaded remote inputs (`work/stage-<session>`), after the results have been copied to `--outdir`. Failed runs keep their task directories, so you can inspect them and continue with `-resume`.

- Add `--skip_cleanup` while you still expect to change parameters and rerun with `-resume`: a cleaned run cannot be resumed, so every step would run again.
- Cleanup needs real copies of the results. It cannot be combined with `--publish_dir_mode symlink` or `rellink`, and the pipeline stops at the start if you try. `copy` (the default) and `link` work.
- Task directories of older or failed runs are not touched. Remove them with `nextflow clean` (preview with `nextflow clean -n`).
- Caches you pass with `--sesame_cache` or `--kycg_cache` are outside the work directory and are kept. The caches the pipeline builds itself during a run are inside it and are removed; use `--save_reference` to keep a copy in the results.

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available, even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull bhagesh-h/methylarray
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [bhagesh-h/methylarray releases page](https://github.com/bhagesh-h/methylarray/releases) and find the latest pipeline version, numeric only (for example `1.3.1`). Then specify it with `-r` (one hyphen), for example `-r 1.3.1`. Until the first release, use `-r dev` or a commit ID.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

### Data lineage

Nextflow can record which run, task, code and input files made every output file. This helps to answer later where a table came from. It is off by default; turn it on with a small config file:

```groovy title="lineage.config"
lineage.enabled = true
lineage.store.location = '/path/to/lineage'
```

Add `-c lineage.config` to the run, and use the same file for the queries:

```bash
nextflow -c lineage.config lineage list                                # the runs, each with its lineage ID
nextflow -c lineage.config lineage view lid://<run>                    # code, options and session of a run
nextflow -c lineage.config lineage view lid://<run>/clocks/clocks.tsv  # checksum and task of a file in the output folder
nextflow -c lineage.config lineage render lid://<run>/clocks/clocks.tsv clocks.html  # its history as a graph
```

- The path after the ID of the run is the path in `--outdir`.
- The records hold file paths, sample names in task names and all options. Treat them like the results, and do not publish them with a study whose sample names are confidential.
- The records are small and stay when the work directory is deleted.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda), see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example `-profile test,docker`. The order of arguments is important.
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - Six public EPIC v2 blood arrays from GEO GSE286313, read over HTTPS, with resources capped at 4 CPUs and 15 GB
  - Needs no other parameters except `--outdir`
- `test_full`
  - A larger set of arrays from the same GEO series
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above.
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

The default requirements may not suit every machine or data set. Steps that read all arrays together (preprocessing, ewastools QC, probe filtering, clocks, GEO export) use the `process_high` label, which requests 12 CPUs and 72 GB of memory; on a smaller machine, set `process.resourceLimits` in a config passed with `-c`. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline step. Each module of this pipeline pins its conda packages (from conda-forge and Bioconda) in an `environment.yml`. Its container image is built from that file, either by Wave in the Seqera Containers registry (`community.wave.seqera.io`) or, for environments that Wave could not build, as a Docker Hub image referenced by digest.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~/.bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
