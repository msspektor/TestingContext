# Defining and Testing Context Effects

This project accompanies the manuscript:

Kellen, D., & Spektor, M. S. (2026). Defining and Testing Context Effects. *PsyArXiv*. https://doi.org/10.31234/d25t9

## Structure

| Folder     | File                                                         | Description                                                  |
|------------|--------------------------------------------------------------|--------------------------------------------------------------|
| `./`       | `README.md`                                                  | This file                                                    |
|            | `requirements.txt`                                           | Python packages required to run the analyses                 |
| `code/`    | `TestingContext.ipynb`                                       | Jupyter Notebook that implements the analyses and creates figures |
|            | `TestingContext.html`                                        | Read-only HTML export of `TestingContext.ipynb`              |
|            | `TestingContextRPM.R`                                        | R code for the random preference model analyses that is executed from within the `TestingContext.ipynb` notebook |
| `data/`    | `dataset_full.csv`                                           | Trial-level data from Turner et al. (2018, *Psychological Review*) |
|            | `Turner_codebook.xlsx`                                       | Codebook of the choice sets in `dataset_full.csv`            |
| `results/` | `choice_counts.csv`                                          | Choice counts per participant and choice set. This file is created by the notebook and later read by the R code |
|            | `attraction.csv`, `similarity.csv`, `compromise.csv`         | Random preference model outputs per participant for the attraction, similarity, and compromise designs. |
|            | `rpm_triangle.csv`                                           | Tests of the triangle inequalities in the compromise design  |
|            | `rpm_diagnostics.csv`                                        | Diagnostics of the random preference model fits and bootstrap tests |
|            | `constant_ratio.csv`                                         | Tests of constant ratio                                      |
|            | `rpmsh_attraction.csv`, `rpmsh_similarity.csv`, `rpmsh_compromise.csv` | Fits and tests of the heuristics model                       |
|            | `rpmsh_theta1.csv`                                           | Analysis of the θ<sub>1</sub> parameter in the attraction design |
|            | `context_rpm.csv`                                            | Tests of the context-dependent random preference models      |
|            | `rpm_bayes_factors.csv`                                      | Bayes factors of the random preference model                 |
|            | `cache/`                                                     | Intermediate results of the R code                           |
| `figures/` | `gumbels.pdf`                                                | Figure 1                                                     |
|            | `polytopes.pdf`                                              | Figure 2                                                     |
|            | `individual_differences.pdf`                                 | Figure 3                                                     |
|            | `rpm_residuals.pdf`                                          | Figure 4                                                     |
|            | `rpmsh_compromise.pdf`                                       | Figure 6                                                     |

## Requirements
- Python with the packages in `requirements.txt`
  (`pip install -r requirements.txt`)
- R with the package `multinomineq` (Bayes factors)
- A LaTeX distribution with `amsmath`, `lmodern`, `sourcesans` and `greek-fontenc` used to typeset the text in the figures

Correspondence should be sent to David Kellen (davekellen@gmail.com) or Mikhail Spektor (mikhail@spektor.ch)
