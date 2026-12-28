# Benchmarks

How the options of the pipeline change the results on public data, and what the default run finds where the answer is known.

## Data and models

- **Arrays:** 72 EPIC v2 whole-blood arrays of [GSE286313](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286313) (Zhuang et al. 2025): 44 from women and 28 from men, from four studies, age 20 to 86.
- **Replicates:** three people have two arrays. One array per person is analysed, so the results below are for 69 people. All 72 arrays are used where the methods are compared on replicates.
- **Association models:** age (with sex, cell fractions and study held) and sex (with age, cell fractions and study held). Both have known answers.
- **Settings:** version 1.1.2 with the default options, apart from the option that a section compares.
- The data are small. The numbers show the size and direction of an effect of an option, not its exact value in another study.

## Known answers

**Age CpGs.** The known age CpGs of blood are at the top of the 851,247 CpGs tested.

| CpG          | Gene     | Rank | Change in beta per year |
| ------------ | -------- | ---- | ----------------------- |
| `cg16867657` | ELOVL2   | 1    | +0.0068                 |
| `cg04875128` | F5       | 2    | +0.0036                 |
| `cg10501210` | C1orf132 | 4    | -0.0090                 |
| `cg07553761` | TRIM59   | 12   | +0.0031                 |
| `cg06639320` | FHL2     | 48   | +0.0028                 |

`cg14361627` (KLF14) is not in the filtered data.

**Inflation.** Lambda is 1.73 for age and 1.11 for sex. Age changes many CpGs, so a high lambda is expected; bacon estimates an inflation of 1.10 and 1.04. After the correction, 321 CpGs are associated with age and 183 autosomal CpGs with sex (FDR below 0.05).

**Clocks against age.** The range of 66 years makes these correlations high; they are lower in a study with a narrow age range.

| Clock           | CpGs present | Correlation with age | Median absolute difference (years) |
| --------------- | ------------ | -------------------- | ---------------------------------- |
| Zhang 2019      | 96%          | 0.99                 | 8.2                                |
| Horvath 2018    | 95%          | 0.98                 | 3.6                                |
| PC GrimAge      | 93%          | 0.98                 | 12.6                               |
| Hannum 2013     | 89%          | 0.97                 | 4.7                                |
| PC Hannum       | 93%          | 0.95                 | 7.3                                |
| PC PhenoAge     | 93%          | 0.95                 | 4.5                                |
| Horvath 2013    | 96%          | 0.94                 | 4.8                                |
| Levine 2018     | 96%          | 0.94                 | 6.6                                |
| PC Horvath 2013 | 93%          | 0.94                 | 5.5                                |
| PC Horvath 2018 | 93%          | 0.92                 | 6.1                                |

- Use the age acceleration, not the difference from age: several clocks are shifted by years on EPIC v2, and the acceleration removes a shift that all arrays share.
- The telomere length estimate (Lu 2019) falls with age (r = -0.90), but only 76% of its CpGs are present, so the pipeline marks it.

**Cell fractions.** Naive CD8 T cells fall with age (Spearman rho -0.79) and memory CD8 T cells rise (0.43), as known from flow cytometry.

EpiDISH with the 12-type reference agrees with the independent IDOL reference, of which 93% of the autosomal CpGs are present:

| Lineage                          | Spearman rho | Mean difference of the fractions |
| -------------------------------- | ------------ | -------------------------------- |
| Granulocytes (IDOL: neutrophils) | 0.97         | +0.10                            |
| CD4 T                            | 0.90         | -0.04                            |
| CD8 T                            | 0.88         | -0.01                            |
| B                                | 0.86         | -0.02                            |
| Monocytes                        | 0.85         | -0.02                            |
| NK                               | 0.82         | -0.02                            |

The ranking of the arrays agrees; the absolute fractions differ, so do not mix the two references in one analysis.

**Reference-free components.** The six ReFACTor components (`--refactor`) together explain 81% of the variance of the granulocyte fraction, 55% of B, 53% of CD8 T, 45% of CD4 T, 44% of NK and 20% of monocytes. They follow the large differences between arrays and miss much of the small lineages: use them when there is no reference for the tissue, not in place of one.

## Preprocessing methods

`--preprocessing parallel` with the default options, on the same 69 arrays. `combined` takes the beta values of the ENmix route and the mask of SeSAMe, so its values are those of `enmix`.

| Method     | CpGs tested | Probes lost to detection and quality mask | Age hits | Sex hits | Lambda, age |
| ---------- | ----------- | ----------------------------------------- | -------- | -------- | ----------- |
| `minfi`    | 851,248     | 12,877                                    | 320      | 176      | 1.73        |
| `sesame`   | 829,037     | 57,084                                    | 503      | 210      | 1.68        |
| `enmix`    | 851,248     | 12,877                                    | 214      | 166      | 1.66        |
| `combined` | 829,037     | 57,084                                    | 460      | 161      | 1.62        |

The `minfi` numbers differ slightly from the sections above, because a parallel run chooses the array of a replicate group for all methods together: for two of the three people it is the other array.

**Agreement on the 828,843 CpGs that all methods keep:**

| Methods             | Beta values of an array (Spearman) | CpGs with a mean difference above 0.05 | Age effects (correlation) | Age hits of the first, the second, both |
| ------------------- | ---------------------------------- | -------------------------------------- | ------------------------- | --------------------------------------- |
| `minfi`, `sesame`   | 0.999                              | 0.3%                                   | 0.98                      | 319, 503, 312                           |
| `minfi`, `enmix`    | 0.992                              | 33%                                    | 0.97                      | 320, 214, 189                           |
| `sesame`, `enmix`   | 0.992                              | 22%                                    | 0.94                      | 503, 212, 200                           |
| `enmix`, `combined` | 1.000                              | 0%                                     | 0.98                      | 212, 460, 205                           |

- `minfi` and `sesame` give almost the same beta values. ENmix shifts many of them by more than 0.05, while the ranking of the CpGs stays the same.
- Every hit that two methods share has the same direction in both. Nearly every hit of the shorter list is also supported by the other method, so the lists differ mainly in where the threshold falls.
- The known age CpGs are at the top with every method: ELOVL2 and F5 are the first two, C1orf132 is fifth.

**Replicates.** The three pairs do not separate the methods: the mean RMSE between the two arrays of a person is 0.021 for all four. Three pairs are too few to rank methods.

**Clocks.** The correlation with age is the same for every method to within 0.01. The level is not:

| Clock        | `minfi`, mean | `sesame`, difference | `enmix`, difference |
| ------------ | ------------- | -------------------- | ------------------- |
| Horvath 2013 | 55.3 years    | +0.7                 | +3.7                |
| Hannum 2013  | 55.9 years    | +0.1                 | -1.7                |
| Levine 2018  | 46.5 years    | +0.1                 | +1.2                |
| Horvath 2018 | 49.2 years    | -0.1                 | +1.2                |
| PC GrimAge   | 64.7 years    | +0.6                 | -1.2                |

The age accelerations of `minfi` and the other methods still correlate at 0.96 or higher for these clocks. Never compare raw clock ages between data sets with different preprocessing.

**Cell fractions** depend more on the method. With ENmix the granulocyte fraction is 0.74 on average, with `minfi` 0.65 and with SeSAMe 0.66; monocytes fall from 0.05 to 0.03. The neutrophil-to-lymphocyte ratio (`mdnlr`) nearly doubles, from 2.5 to 4.9. The agreement with IDOL is a little lower with ENmix for B, CD8 T, NK cells and monocytes. If the absolute fractions matter, `minfi` or `sesame` is the safer choice for this reference.

**What to use.** The data give no reason to leave the default. `sesame` finds the most hits here, but more hits are not evidence of better data, and without a truth for the weak hits the benchmark cannot decide. Choose the method before looking at the results and use the others as a sensitivity analysis.

## Replicate probes

EPIC v2 measures some CpGs with several probes: 4,696 CpGs with 10,327 probes after the filters. `--replicate_probe_strategy` sets what happens to them.

| Strategy         | CpGs or probes tested | Age hits | Shared with `mean` | Largest mean change of an age clock (years) |
| ---------------- | --------------------- | -------- | ------------------ | ------------------------------------------- |
| `mean` (default) | 851,247               | 321      |                    |                                             |
| `best`           | 851,247               | 300      | 299                | 0.40 (Zhang 2019, Levine 2018)              |
| `legacy`         | 851,247               | 310      | 310                | 0.39 (Levine 2018)                          |
| `none`           | 856,878               | 317 CpGs | 311                | 0.08 (Horvath 2018)                         |

- The choice hardly changes the effects: the correlation of the estimates with the default is 0.998 or higher.
- The number of hits moves more than the effects, because CpGs close to the threshold cross it when the correction with bacon changes slightly. Do not read a difference of 20 hits as a better method.
- With `none`, 17 CpGs with several probes had an age hit, and all probes agreed for 6 of them. A hit of one probe whose replicates disagree needs a second look.
- The change of a clock is small next to its error, but use one strategy for all arrays of a study.

## Probe filters

The default filters were compared with a run without the SNP and the cross-hybridisation filter, which tests 10,176 more CpGs.

| Sex model             | CpGs that pass the default filters | CpGs that the two filters remove |
| --------------------- | ---------------------------------- | -------------------------------- |
| CpGs tested           | 851,247                            | 10,176                           |
| Hits (FDR below 0.05) | 186                                | 11                               |
| Hits per million CpGs | 219                                | 1,081                            |

- Sex is a test for cross-hybridisation: a probe that also binds to chrX or chrY looks different in men and women wherever it is annotated.
- Of the 11 extra hits, 10 are probes with evidence of cross-hybridisation and one is a probe with a common SNP.
- The strongest hit of the whole unfiltered model, `cg09829303` on chr7, is one of them. Without the filter it would lead the result table.
- The filters do not cost true findings here: all 183 sex hits of the default run are also hits without them. For age, they remove one hit.
- Lambda hardly changes (age 1.73, sex 1.11 in both runs), so lambda does not show this problem.

## What a study can detect

The smallest effect that a single CpG needs to reach P < 9e-8, the epigenome-wide threshold of Mansell et al. (2019), with a power of 80%:

| Arrays | Correlation with a continuous trait | Variance explained | Difference between two equal groups (SD) |
| ------ | ----------------------------------- | ------------------ | ---------------------------------------- |
| 50     | 0.72                                | 52%                | 1.75                                     |
| 72     | 0.63                                | 40%                | 1.46                                     |
| 100    | 0.56                                | 31%                | 1.24                                     |
| 200    | 0.41                                | 17%                | 0.88                                     |
| 300    | 0.34                                | 12%                | 0.71                                     |
| 500    | 0.27                                | 7%                 | 0.55                                     |
| 1,000  | 0.19                                | 4%                 | 0.39                                     |

- These are values for a model without covariates. Covariates that follow the trait lower the power.
- A model without hits does not show that there is no association. With 100 arrays it excludes only large effects.

## Limits

- One tissue, one array type and one data set. The four studies differ in age, so part of the age effect cannot be told apart from the study.
- Agreement between options shows that a result does not depend on them. It does not show that the result is right.
- The two models are positive controls. Weak associations are more sensitive to the options than age and sex.
