# TOSC
TCR Occurrence Score-conditioned regression for T-cell receptor repertoire-wide association studies

## What is the purpose of TOSC regression?
TOSC (TCR Occurrence Score-Conditioned) regression is a statistical framework designed to identify phenotype-associated　clonotypes while controlling for confounding effects from Human Leukocyte Antigen (HLA) genotypes. By conditioning on pre-computed TCR Occurrence Scores (TOS) derived from an independent reference cohort, TOSC regression effectively attenuates *p*-value inflation caused by HLA allele imbalance between phenotype groups.

## Tutorial
A step-by-step tutorial with an example dataset is available in the tutorial/ directory (TOSC_regression_tutorial.ipynb).

## Citation
If you use this repository, please cite the following preprint (or forthcoming publication):


## License

* **Code:** Licensed under the [MIT License].
* **Documentation & Original Figures:** Licensed under [CC BY 4.0].
* **Exception (BioRender Figure):** The overview figure in the README was created with [BioRender.com](https://biorender.com) and is **excluded** from the licenses above. It may not be reused, modified, or redistributed without permission from BioRender.
