### Script for making clonotype by donor matrix
* `make_canonical_aaCDR3_V_J_emerson_for_git.R`
* `public_N666_rmorV_exist_matrix_for_git.R`


### Scripts for analysis related to Figure 1
* `N334_A0201_fisher_pheno_OR32_for_git.R` (Fisher's exact test; representative script for OR = 32, applied identically across OR = 1, 2, 4, 8, 16, 32)
* `N334_A0201_fisher_pheno_perm_for_git.R` (Permutation analysis for Fisher's exact test)
* `OR_A0201_N334_for_git.R` (TCR-A*02:01 association calculation)


### Scripts for analysis related to Figure 2
* `OR_HLA_TCR_N271_for_git.R` (TCR-HLA association calculation in the CMV-seropositive cohort; generates the summary statistics deposited on Zenodo)
* `calc_TOS_for_git.R` (Calculation of TOS candidates in the CMV-seronegative cohort)
* `eval_auc_score_for_git.R` (AUC calculation for TOS candidates)
* `eval_auc_hla_for_git.R` (AUC calculation for the most strongly associated HLA alleles)


### Scripts for analysis related to Figure 3
* `N334_A0201_TOSC_logi_OR32_for_git.R` (Logistic additive model with and without TOS; representative script for OR = 32, applied identically across OR = 1, 2, 4, 8, 16, 32)
* `N334_A0201_TOSC_logi_perm_for_git.R` (Permutation analysis for logistic additive model with and without TOS)


### Scripts for analysis related to Figure 4
* `prep_data_with_freq_for_git.R` (Preprocessing of TCR repertoire data and calculation of clonotype frequencies)
* `make_spikein_simulation_for_git.ipynb` (Generation of synthetic TCR repertoire datasets)
* `TOSC_sk_OR32_1M_cloglog_for_git.R` (TOSC regression; clog log additive model)
* `TOSC_sk_OR32_1M_logi_for_git.R` (TOSC regression; logistic additive model)
* `TOSC_sk_OR32_1M_cloglog_by_for_git.R` (TOSC regression; cloglog interaction model)
* `TOSC_sk_OR32_1M_logi_by_for_git.R` (TOSC regression; logistic interaction model)
* `TOSC_sk_OR32_1M_fisher_for_git.R` (One-sided Fisher's exact test across all donors)
* `TOSC_sk_OR32_1M_fisher_A0201_for_git.R` (One-sided Fisher's exact test in HLA-A\*02:01-positive donors)


### Scripts for analysis related to Figure S1
* `sim_small_size_cloglog_logi_10e6_for_git.R` (Simulation for determining the minimum number of sharing donors for association testing)

**Note:** While the core logic is unchanged, details such as file paths and names have been modified as needed for privacy and readability.
