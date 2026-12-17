# TOSC
TCR Occurrence Score-conditioned regression for T-cell receptor repertoire-wide association studies

## What is the purpose of TOSC regression?
TOSC (**T**CR **O**ccurrence **S**core-**C**onditioned) regression is a statistical framework designed to identify phenotype-associated　clonotypes while controlling for confounding effects from Human Leukocyte Antigen (HLA) genotypes. By conditioning on pre-computed TCR Occurrence Scores (TOS) derived from an independent reference cohort, TOSC regression effectively attenuates *P*-value inflation caused by HLA allele imbalance between phenotype groups.

<p align="center">
  <img src="images/TOS_overview.png" alt="Overview of TOS and TOSC regression" width="850">
</p>

* **Left panel — TCR Occurrence Score ($\text{TOS}_{ij}$):** For each donor $i$ and clonotype $j$, $\text{TOS}_{ij}$ aggregates the association statistics between $\text{TCR}_j$ and all HLA alleles carried by donor $i$, learned from an independent reference cohort. This summarizes an individual's HLA-driven propensity to harbor $\text{TCR}_j$ into a single continuous covariate.
* **Right panel — TOS-conditioned (TOSC) regression:** By including $\text{TOS}_{ij}$ as a covariate in the regression model (e.g., a complementary log-log model accounting for sequencing depth $N_i$), TOSC regression blocks the confounding path mediated by HLA alleles and isolates the direct association between $\text{TCR}_j$ and the phenotype of interest.

## Tutorial
A step-by-step tutorial with an example dataset is available in the tutorial/ directory ([TOSC regression tutorial](tutorial/TOSC_regression_tutorial.ipynb)).

## Reference Data for TOS Calculation
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24994326.svg)](https://doi.org/10.5281/zenodo.24994326)

The TCR–HLA association statistics computed from the CMV-positive reference cohort—which can be directly used to calculate TCR Occurrence Scores (TOS)—are archived on Zenodo ([https://doi.org/10.5281/zenodo.24994326](https://doi.org/10.5281/zenodo.24994326)).

## Dataset
We used the Emerson et al. dataset for the main analysis and tutorial.  

The Emerson et al. dataset is available at https://adaptivepublic.blob.core.windows.net/publishedproject-supplements/emerson-2017-natgen/emerson-2017-natgen.zip.  

CMV serostatus and HLA typing metadata associated with this dataset are available on Zenodo at https://zenodo.org/record/1248193/files/pubtcrs_data_v1.tgz.

References:
> Emerson RO, DeWitt WS, Vignali M et al. Immunosequencing identifies signatures of cytomegalovirus exposure history and HLA-mediated effects on the T cell repertoire. *Nat Genet* 2017;49(5):659–65. https://doi.org/10.1038/ng.3822
>
> DeWitt WS, Smith A, Schoch G et al. Human T cell receptor occurrence patterns encode immune history, genetic background, and receptor specificity. *eLife* 2018;7:e38358. https://doi.org/10.7554/eLife.38358

## Citation
If you use this repository, please cite the following preprint (or forthcoming publication):

> **A statistical framework for case-control T-cell receptor repertoire-wide association studies in HLA-related diseases: conditioning on HLA effects via TCR Occurrence Score**  
> Takahiro Nishino and Kazuyoshi Ishigaki  
> *bioRxiv* (2026) | DOI: [10.64898/2026.12.01.770426](https://doi.org/10.64898/2026.12.01.770426)


## License

* **Code:** Licensed under the [MIT License].
* **Documentation & Original Figures:** Licensed under [CC BY 4.0].
* **Exception (BioRender Figure):** The overview figure in the README was created with [BioRender.com](https://biorender.com) and is **excluded** from the licenses above. It may not be reused, modified, or redistributed without permission from BioRender.
