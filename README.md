# IsletLink

**Linking genetic susceptibility to cell-type-specific transcriptional programs in type 2 diabetes**

[Interactive dashboard](https://aynemoon.github.io/IsletLink/) · [Scientific report](reports/IsletLink.pdf) · [Evidence network](https://aynemoon.github.io/IsletLink/results/networks/) · [Executed notebook](notebooks/aggregate_results.ipynb)

![IsletLink study overview](results/figures/graphical_abstract.png)

## Biological question

Do T2D-associated genes show consistent cell-type expression in human pancreatic islets, and does a genome-wide disease program reproducibly prioritize a cell type? I reproduced a PLINK teaching study, checked genotype agreement with cellink and independently scored two pancreatic expression cohorts using a published GWAS.
## Results

| Endpoint | Verified result |
|---|---|
| Genotype import | Cellink 0.3.0 agreed with PLINK at all 3,056,972 post-QC genotype entries, including 10,237 missing calls. |
| Candidate locus | rs7903146 allelic p = 5.918 × 10⁻⁶; PC1-adjusted p = 4.337 × 10⁻⁶; separate family TDT p = 5.006 × 10⁻⁸. No case–control marker survived scan-wide correction. |
| Expression | 3,301 cells across 22 retained donor records. TCF7L2, SLC30A8, KCNJ11 and ABCC8 had their highest donor-balanced expression in beta cells among the four shared endocrine types in both cohorts. |
| Disease relevance | Cellink scDRS matched 804 and 656 of 1,000 genes. Neither scDRS nor seismic yielded a cell type at 5% FDR in either cohort. |
| Replication | For scDRS, Spearman ρ = 0.40 across four cell types, exact p = 0.75. The whole-donor bootstrap 95% interval was −0.60 to 1.00. |
| Pathways | No Reactome pathway passed BH across 1,336 tests (minimum q = 0.170). |

The two expression studies used different technologies. Six Xin donor records had demographics compatible with a donor in the primary cohort and were excluded conservatively. Direct donor identity could not be verified. Xin supplied processed RPKM. Broad cell-type enrichment, candidate expression and T2D–control differences address distinct questions. Numerical coursework allele codes were preserved; reference annotations use genuine rsIDs on GRCh38.

## Acknowledgments and licensing

I acknowledge the Theis Lab and cellink developers, PLINK, scDRS and seismic developers, GWAS investigators, pancreatic dataset authors and tissue donors. Original IsletLink code is MIT-licensed. Third-party data and methods retain their original terms. See [data provenance](data/README.md) and [the research report](reports/IsletLink.md) for study and method citations.
