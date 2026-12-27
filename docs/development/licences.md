# Licences of the tools and data

The pipeline code is released under the [MIT License](../../LICENSE). It calls the tools below and does not include their code. The licence of every tool is in the `meta.yml` of its module, and the versions are in [versions.md](versions.md).

## Tools that are not on conda

The modules install these from a pinned source file at run time, so no image of the pipeline contains them.

| Tool        | Licence      | Used by                              |
| ----------- | ------------ | ------------------------------------ |
| dnaMethyAge | GPL-3.0      | Epigenetic clocks                    |
| DunedinPACE | GPL-3.0      | DunedinPACE                          |
| ewastools   | CC0-1.0      | Control metrics, sex, SNP genotypes  |
| dmrff       | Artistic-2.0 | Differentially methylated regions    |

## Data in the repository

| Data                                      | Licence   | Source                                                                                                                                       |
| ----------------------------------------- | --------- | -------------------------------------------------------------------------------------------------------------------------------------------- |
| CpG weights of the DNA methylation scores | CC BY 4.0 | McCartney et al. 2018 and Stevenson et al. 2021, listed in [assets/dnam_scores/sources.tsv](../../assets/dnam_scores/sources.tsv) |

## Not included, because the terms do not allow it or are not stated

- Illumina's lists of flagged and mapping-inaccuracy probes: supply them with `--illumina_flagged_probes` and `--illumina_mapping_inaccuracy`.
- The GoDMC meQTL table: supply it with `--meqtl`.
- GrimAge, GrimAge2 and FitAge need licensed coefficients. The principal component version `PCGrimAge` of dnaMethyAge is used instead.

KEGG pathways are retrieved from the KEGG web service during the run. KEGG allows this for academic use; other users need their own agreement with KEGG, or can leave KEGG out of the enrichment collections.
