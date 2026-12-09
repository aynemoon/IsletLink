# IsletLink: Linking Genetic Susceptibility to Cell-Type-Specific Transcriptional Programs in Type 2 Diabetes

**Aysan Neghabi · Computational research mini-project · 9 December 2026**

## Abstract

We asked whether pancreatic cell types prioritized by a published type 2 diabetes (T2D) GWAS gene set replicate across two human expression cohorts. We first reproduced a PLINK teaching study and benchmarked cellink v0.3.0 against PLINK. All 3,056,972 post-QC genotype entries agreed. A separate family panel reproduced under-transmission of the numerically coded rs7903146 A1 allele (130 transmissions versus 234 non-transmissions, p = 5.006 × 10⁻⁸). In 3,301 annotated pancreatic cells, four prespecified susceptibility genes had their highest donor-balanced expression in beta cells among the four endocrine types shared across studies. Neither scDRS nor seismic identified a cell type at 5% FDR in either cohort. Cross-cohort scDRS rank agreement was 0.40, with a donor-bootstrap 95% interval of −0.60 to 1.00. The data support the four-gene expression observation and leave the broader polygenic ranking uncertain.

## Introduction and objectives

The intronic TCF7L2 variant rs7903146 is a well-studied T2D susceptibility variant. In human islets, heterozygous samples show allele-dependent chromatin accessibility, and reporter assays support enhancer activity [1]. Such evidence motivates examining pancreatic expression while leaving the regulatory target, cell type and mechanism as distinct questions.

IsletLink addressed three objectives. First, could cellink recover PLINK genotype calls and equivalent association statistics? Second, would individual susceptibility genes show similar expression patterns in two studies? Third, would cellink’s scDRS and seismic workflows identify the same genetically implicated cell types across cohorts? The expression participants and the coursework genetic participants came from separate datasets. Integration used gene symbols and variant references.

![Overview of the genotype and expression analyses](../results/figures/graphical_abstract.png)

## Materials and methods

### Genetic data and association

The teaching case–control dataset contained 44 cases and 45 controls. We filtered individual missingness above 5%, variant missingness above 5%, minor allele frequency below 5%, and control Hardy–Weinberg p below 0.05. PLINK 1.9 generated allelic association, PC1-adjusted additive logistic regression, and transmission disequilibrium tests in a separate family sample. The archived PC1 covariate was used for exact logistic reproduction. A sensitivity PCA used genotype-correlation pruning with a 50-marker window, step five and r² threshold 0.2. The teaching file’s genomic coordinates were artificial; the original 2 kb pruning recipe was not repeated.

Cellink read the original and QC-filtered binary PLINK files. We compared A1 dosage, frequency and missingness directly. We compared additive linear models on fully called variants with the same PC1 and phenotype indicator, converting cellink likelihood-ratio output to an equivalent finite-sample t-test for a like-for-like p-value comparison. The linear-probability benchmark addressed software agreement. We used the PLINK logistic test for disease odds.

### Pancreatic datasets and evidence of expression

Segerstolpe et al. supplied Smart-seq2 counts for 3,514 wells; Xin et al. supplied C1/SMARTer RPKM for 1,600 GEO profiles [2,3]. The Xin paper reports a 1,492-cell analysis. We could not verify which GEO cells made up that published subset. We retained classified, study-QC-passing Segerstolpe cells and screened Xin donors for possible overlap. Six of 18 Xin donors matched a Segerstolpe donor on recorded age, sex and disease group. We excluded all six. This conservative screen can discard unrelated donors and does not conclusively establish identity.

We harmonized gene symbols, removed ambiguous mappings and spike-ins, required at least 200 detected features and retained expressed genes. Each cell’s expression was rescaled to a sum of 10,000 and log1p-transformed. For Xin this starts from length-normalized RPKM. We computed PCA on 1,500 high-variance genes and built a 15-neighbor UMAP for each cohort. Neither retained symbol matrix contained MT-prefixed genes, so a mitochondrial-expression fraction could not be estimated. Cell types were source annotations checked against canonical marker expression.

The candidate panel comprised TCF7L2, SLC30A8, KCNJ11 and ABCC8. For each gene and cell type, we computed a mean within each donor and then gave donors equal weight. For Segerstolpe, we summed counts within each donor–cell-type profile, computed log2(1 + counts per million), and tested T2D minus control mean differences by exact donor-label permutation. Tests required at least 10 cells per profile and three donors per group. BH correction spanned all eligible panel contrasts. Donor-label permutations assume exchangeability. Age and sex were not adjusted, so these disease contrasts remain exploratory. For Xin, analogous aggregate RPKM contrasts were descriptive.

### Polygenic programs and robustness

We used the published scDRS top 1,000 MAGMA-weighted genes for PASS_Type_2_Diabetes (Morris et al., predominantly European discovery cohorts) and the associated genome-wide Z statistics [4,5]. The genetic weights were independent of the coursework and pancreatic measurements. Genes detected in at least 50 cells and cells with at least 250 detected genes were eligible. Cellink scDRS used variance-stabilized weighting, mean/variance-matched control sets (200), and cell-specific normalized scores. For our cohort-level test we compared each donor-balanced cell-type mean with the corresponding means for those controls, with a plus-one empirical p-value and within-cohort BH correction. This is a project-specific donor-balanced summary of scDRS controls.

The cellink seismic Torch backend regressed the complete set of available MAGMA Z statistics on cell-type expression specificity [6]. Gene-block computation reduced peak memory, followed by one regression across all matched genes per cell type. We verified equivalence with the unmodified wrapper in Xin. We benchmarked an unweighted mean and Scanpy gene-set scoring, reduced the T2D input to 250 genes, scored a hair-pigmentation gene set, used three Scanpy seeds, and resampled whole donors. Cross-cohort rank comparisons used the four shared endocrine types with all 24 permutations for the exact two-sided test.

We tested all Reactome pathways with 10–500 MAGMA-tested genes by one-sided hypergeometric test, applying BH across 1,336 pathways. The background contained all 17,395 finite gene-level Z statistics. This exploratory overrepresentation test does not model dependence between neighboring genes.

## Results

| Reproduced genetic endpoint | Result |
|---|---|
| Input and QC | 89 participants; 50,971 input and 34,348 retained variants |
| Allelic rs7903146 | Numeric A1 OR 0.2409 (95% CI 0.1284–0.4521), p = 5.918 × 10⁻⁶ |
| PC1-adjusted rs7903146 | Numeric A1 OR 0.01915 (0.003544–0.1035), p = 4.337 × 10⁻⁶ |
| Inflation | Allelic λ = 1.18127; adjusted λ = 1.01362 |
| Family rs7903146 | 2,011 participants in family file; T/U = 130/234; OR 0.5556 (0.4483–0.6884) |
| Equivalent linear models | 27,877 fully called loci; Spearman ρ = 0.99999999; maximum slope difference 0.000050 |

All 89 case–control participants survived QC. After filtering, 10,237 genotype entries were missing; all missingness and observed calls agreed with PLINK. Five adjusted logistic fits were invalid. No case–control marker passed scan-wide BH or Bonferroni correction. Five variants passed the exploratory allelic threshold of 10⁻⁵. Verified rsID lookups placed three in or downstream of ZDBF2, one in an intergenic region, and rs7903146 inside TCF7L2. The latter maps to chromosome 10 position 112,998,590 on GRCh38. We did not orient the numeric effect allele to a nucleotide.

| Expression and disease relevance | Segerstolpe | Xin |
|---|---:|---:|
| Retained cells / genes | 2,127 / 22,563 | 1,174 / 30,877 |
| Donors, control / T2D | 6 / 4 | 9 / 3 |
| Cell types / donor–cell-type profiles | 11 / 90 | 4 / 45 |
| Matched scDRS genes of 1,000 | 804 | 656 |
| Seismic genes | 12,780 | 10,232 |
| Minimum donor-balanced scDRS BH q | 0.566 | 0.809 |
| Minimum seismic BH q | 0.349 | 0.431 |

Among common endocrine types, beta cells ranked first for all four candidates in both cohorts. TCF7L2 mean beta-cell expression was 0.215 and 0.228 on the respective log-normalized scales. These values reflect different platforms and do not estimate an inter-study fold change. The sixteen eligible candidate disease contrasts yielded no BH-significant result (minimum q = 0.686). The rarest primary cell types had five to seven cells and exceptionally uncertain rankings.

![Candidate expression among the four common endocrine types](../results/figures/candidate_expression.png)

Neither disease-relevance method identified a cell type at 5% FDR. In Segerstolpe, alpha had the highest mean scDRS score among shared endocrine types (0.195); in Xin, delta ranked first (0.030). Across these four types, both scDRS and seismic gave ρ = 0.40 (exact p = 0.75). For scDRS, 2,000 whole-donor resamples gave a 95% interval of −0.60 to 1.00. An unweighted expression baseline also gave 0.40. Scanpy yielded 0.60–0.80 across seeds 17, 29 and 47. The hair-pigmentation control gave −0.40. No pathway passed BH correction; the lowest q was 0.170.

![Disease relevance and donor bootstrap intervals](../results/figures/disease_relevance.png)

## Discussion and limitations

A reproducible expression pattern for individual susceptibility genes coexisted with uncertain polygenic rankings. For example, beta cells expressed the four focal genes most strongly among the shared types, yet the 1,000-gene score integrated hundreds of other measured genes and a matched null. The distinction matters for interpreting a biologically plausible candidate panel.

Differences in sequencing, gene detection and cell-type composition change the expression backgrounds available to both methods. In particular, Xin supplied endocrine cells only. Six donor exclusions reduce replication power; unidentified overlap remains possible. The analysis is exploratory and underpowered for disease-state effects. The teaching effect estimates are unsuitable as population risk estimates. Pathway overrepresentation and locus annotation support hypothesis generation. LD at the neighboring KCNJ11 and ABCC8 loci limits interpretation of their evidence as independent. The differing baseline rankings provide insufficient evidence of an advantage for any method.

## Conclusion

Cellink reproduced the teaching genotype representation exactly and supported two complementary ways to evaluate pancreatic disease relevance. The strongest cross-study expression observation concerned four prespecified genes. The study did not establish a reproducible polygenic cell-type priority or a causal expression mechanism.

## Availability and AI assistance

Original data accessions, source URLs, restrictions, file sizes and checksums are recorded in the repository. Public artifacts include aggregate genetics and expression results, graph exports, figures, scripts, tests and an executed notebook. Authorized coursework files are required only for the private genotype rerun. [Code and aggregate data](https://github.com/aynemoon/IsletLink)

Aysan Neghabi defined the project and supplied the coursework context. OpenAI Codex executed the computational work and assisted with analysis design, code, figures, documentation and drafting. This portfolio mini-paper has not undergone external peer review.

## References

1. Gaulton et al. A map of open chromatin in human pancreatic islets. *Nature Genetics* (2010). [DOI](https://doi.org/10.1038/ng.530)
2. Segerstolpe et al. Single-cell transcriptome profiling of human pancreatic islets in health and type 2 diabetes. *Cell Metabolism* (2016). [DOI](https://doi.org/10.1016/j.cmet.2016.08.020)
3. Xin et al. RNA sequencing of single human islet cells reveals type 2 diabetes genes. *Cell Metabolism* (2016). [DOI](https://doi.org/10.1016/j.cmet.2016.08.018)
4. Morris et al. Large-scale association analysis provides insights into the genetic architecture and pathophysiology of type 2 diabetes. *Nature Genetics* (2012). [DOI](https://doi.org/10.1038/ng.2383)
5. Zhang et al. Polygenic enrichment distinguishes disease associations of individual cells in single-cell RNA-seq data. *Nature Genetics* (2022). [DOI](https://doi.org/10.1038/s41588-022-01167-z)
6. Disentangling associations between complex traits and cell types with seismic. *Nature Communications* (2025). [DOI](https://doi.org/10.1038/s41467-025-63753-z)
