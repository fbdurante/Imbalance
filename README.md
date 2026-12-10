# Imbalance

R code for the paper

> F. Durante, A. Gatto, F. Ravazzolo (2024).
> **Understanding relationships with the Aggregate Zonal Imbalance using copulas.**
> *Statistical Methods & Applications*, 33(2).
> [doi:10.1007/s10260-023-00736-8](https://doi.org/10.1007/s10260-023-00736-8)

The paper studies the Aggregate Zonal Imbalance (AZI) in the northern Italian
electricity macro-zone and its dependence on forecasted demand and forecasted
wind and solar PV generation, using vine copulas, model-based measures of
association and copula-based feature selection.

## What is in this repository

`Imbalance.R` contains the functions used in the paper. Every function takes a
matrix of **pseudo-observations** whose **first column is the AZI** and whose
other columns are the explanatory variables.

| Function | What it does |
|---|---|
| `Plot.Vine(Pobs.h)` | Fits a vine copula and plots the first tree |
| `Heat.Map(Pobs.h, N, type)` | Heat map of model-based Spearman's rho or Kendall's tau |
| `Barplot.cor(Pobs.h, N, type)` | Bar plot of the association between the AZI and each other variable |
| `Corr.full(Pobs.h, N.B, B)` | Pairwise association measures over B bootstrap replications (for confidence intervals) |
| `BSS.cor(Pobs.h, N, type)` | Best subset selection of the variables most associated with the AZI (Kendall distribution function) |
| `FS.cor(Pobs.h, N, type)` | Forward selection version of the above |

`type` is `"spearman"` or `"kendall"`; `N` is the simulation size and should be large.

## Requirements

R (≥ 4.0) and the packages:

```r
install.packages(c("copula", "VineCopula", "rvinecopulib",
                   "ggplot2", "reshape2", "ggraph", "combinat"))
```

## Usage

```r
source("Imbalance.R")

# X: data matrix, first column = Aggregate Zonal Imbalance
U <- copula::pobs(X)               # pseudo-observations

Plot.Vine(U)
Heat.Map(U, N = 10^3, type = "spearman")
Barplot.cor(U, N = 10^3, type = "kendall")
```

## Data

The data are not included in this repository. See the paper for a
description of the data and their sources.
<!-- If the data can be shared, add them in a data/ folder, or link to where they can be downloaded. -->

## How to cite

If you use this code, please cite the paper above. 

## License

See [LICENSE](LICENSE).
