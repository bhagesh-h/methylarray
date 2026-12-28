# Design decisions

Why the defaults are what they are. The references are in [CITATIONS.md](../../CITATIONS.md); the options are described in [usage.md](../usage.md), and their effect on public data in [benchmarks.md](../benchmarks.md).

## Preprocessing and quality control

- **Methods.** `minfi` with Noob is the default. SeSAMe, ENmix and a combination of the three are options, and `--preprocessing parallel` runs them side by side, because no method is best for every data set.
- **Detection.** The background of the detection p-values of the `minfi` and `enmix` routes is the non-specific signal (Heiss and Just 2019). With the negative controls most chrY probes count as detected in women.
- **Failed values are set to missing, not imputed.** Probes and arrays are removed only above the failure fractions, and every removed probe and array is listed with its reason.
- **Unreadable files fail one array, not the run.** The other arrays are worth analysing, and the sample QC table says what is wrong with the file.
- **One array per person.** Replicates count as independent observations otherwise. `--replicate_handling all` keeps them, for models with a random effect of the person.

## Probes

- **Cross-hybridisation** uses the probes with evidence from bisulfite sequencing (Peters et al. 2024). The predicted off-target matches are a much longer list; `--crosshyb_filter blat` uses it.
- **SNPs** use the allele frequencies of all populations together, because the ancestry of a study is not known to the pipeline. A mask for one population can be chosen.
- **Flags without a filter.** Probes with a position mismatch, a poor titration or betas like the genotypes of a SNP are counted and kept. The evidence that removing them helps is weaker, or they can be real biology.
- **Replicate probes** of EPIC v2 are averaged per CpG after the detection filter, without the probes that are known to be worse. One row per CpG keeps the number of tests right, and references and clocks name CpGs, not probes.
- **Names.** Clocks, scores and references are matched through the EPIC v1 and 450K names of the manifest, since some CpGs have a new name on EPIC v2.

## Statistics

- **M-values are tested, betas are reported.** M-values have the more even variance (Du et al. 2010), a difference in beta is easier to read.
- **limma, one task per model**, with a trend of the variance and robust moderation. Values can be missing per CpG.
- **Technical variation is held in the model.** ComBat is not offered: adjusting the data before the test can create false positives when the batches are not balanced (Price and Robinson 2018, Zindler et al. 2020). Use plate, Sentrix row and the control-probe components instead, or a random effect.
- **Cell fractions** come from a reference with 12 blood cell types, summed into six lineages; one lineage is left out of the models, since fractions add up to one. For other tissues there are reference-free components.
- **bacon** corrects bias and inflation (van Iterson et al. 2017), and defines the hits. The uncorrected statistics are in the same table.
- **Thresholds.** FDR below 0.05, and P < 9e-8 as epigenome-wide threshold of the EPIC array (Mansell et al. 2019).
- **Regions** need support by two methods, DMRcate with its default settings and dmrff. The FDR of region callers is optimistic, so regions are supporting evidence.
- **Enrichment** accounts for the number of CpGs per gene (missMethyl). Without it, long genes with many probes look enriched.
- **Clocks** are computed on the filtered data, like the other results. Clocks with fewer than 80% of their CpGs are marked, not hidden.

## Implementation

- **Results do not depend on order.** Arrays are sorted by name, and steps with random numbers set a seed.
- **Large matrices stay on disk** as SummarizedExperiment with HDF5, so memory grows slowly with the number of arrays.
- **No download of code or images at run time that is not pinned.** Packages have exact versions, source files a commit, images a digest or build tag.
- **`publishDir` in `conf/modules.config`**, as in the nf-core template. Workflow outputs and typed processes of newer Nextflow versions follow when the template and its lint support them.
