# GDSSGL

Can a predictor have a strong association across a region and still have almost the same slope everywhere? **GDSSGL** is an R package for studying how an average slope and its spatial variation differ. The global-deviation spike-and-slab group lasso (GD–SSGL) regularizes the two components separately.

**Version 0.1.3** · [Tutorial](inst/doc/getting-started.md) · [Installation](#installation) · [Licenses](LICENSE)

## Two slopes in one simulated dataset

![GD estimates at the same 700 sites. X1 has a large average slope with little variation. X3 has a small average and clear local contrasts. Blue indicates negative deviations and red indicates positive deviations.](tools/figures/spatial-deviations.png)

The dots show posterior mean deviations at the same 700 training locations, on one color scale. X1 has an average slope near one and varies little. The positive and negative deviations of X3 largely cancel in its average. Here, RMS is the root mean square of the **posterior mean deviations** over training sites. It can differ from the posterior mean of the RMS computed separately for each draw.

The [worked example](inst/doc/getting-started.md) uses saved simulation fits from S1, replicate 043. It also compares whole-surface shrinkage (WS–SSGL). For X1, the GD slab probability is below 0.001 for the **deviation**. The WS probability exceeds 0.999 for the **entire coefficient**, including the average. The two probabilities describe different quantities.

## Installation

Use R 4.1 or later with a C++17 compiler, BLAS, LAPACK and Fortran linkage. Install Rcpp, RcppArmadillo and GIGrvg before building. If you need to download these dependencies, run the following once from an R session with a configured CRAN mirror.

```r
install.packages(c("Rcpp", "RcppArmadillo", "GIGrvg"))
```

**For a regular installation**, run one of these commands in a terminal. Use the first from the repository root or the second from the directory containing the source archive.

```sh
R CMD INSTALL .
# Alternatively, from the source archive
R CMD INSTALL GDSSGL_0.1.3.tar.gz
```

Open R and inspect one saved fit. Sampling is off by default.

```r
library(GDSSGL)
e <- load_saved_example()
allocation_summary(e$objects$GD)[c(1, 3), ]
```

**For a complete replay in an isolated R library**, use the workflow below instead. It also runs the checks and writes the example tables. The repository includes the replay tools. The source tarball alone includes the package, example data, help and tutorial.

## Run the saved example

From the repository root, choose a new directory outside the repository, with a writable parent. Once the dependencies are installed this command runs offline.

```sh
Rscript --vanilla tools/run_saved.R ../gdssgl-test
```

This installs the package in an isolated library under the new directory. The runner checks saved results and leaves the source tree untouched. Choose an unused path for each run. To test the distributed source archive instead, supply its local path as a second argument. The runner checks its SHA-256 digest before installation. Use the source workflow for your own rebuilds, whose archive bytes may differ.

```sh
Rscript --vanilla tools/run_saved.R ../gdssgl-archive ../GDSSGL_0.1.3.tar.gz
```

| Folder | Contents |
|---|---|
| `library/` | Installed package, help, offline tutorial and provenance notice |
| `demo/` | Ten CSV files with estimates, predictions, grids and selected intervals |
| `tutorial/` | Six CSV files including the X1 and X3 comparison and a coefficient decomposition |
| `fixed/` | Numerical comparisons, expected errors and sampling guard results |

### Inspect a fitted coefficient

Start a fresh R session in the repository root after the previous step.

```r
options(GDSSGL.allow_sampling = FALSE)
library(GDSSGL, lib.loc = normalizePath("../gdssgl-test/library"))
e <- load_saved_example()
g <- e$objects$GD
b <- posterior_components(g, e$test$coords)
j <- match("X3", names(b$theta))
round(c(average = unname(b$theta[j]), deviation = unname(b$u[1, j]),
        slope = unname(b$beta[1, j])), 4)
allocation_summary(g)[c(1, 3), ]
```

At the first test site, the average plus the deviation gives the local slope. The model intercept is separate. For X3 the example includes draws for intervals. Use the joint draws when calculating intervals for the local slope.

### Compare predictions on the same 250 test sites

```r
mspe <- vapply(e$objects[c("GD", "WS")], function(fit) {
  yhat <- predict(fit, e$test$X, e$test$coords)
  mean((e$test$y - yhat)^2)
}, numeric(1))
round(mspe, 6)
```

The mean squared prediction errors are **0.210813** for GD and **0.222333** for WS. These values check one saved example. Comparisons across simulations require the full set of eligible replicates.

## Explore the package

| Task | R interface |
|---|---|
| Load and inspect the saved fits | `load_saved_example()`, `print()`, `summary()` |
| Separate the average and deviation | `posterior_components()`, `allocation_summary()` |
| Summarize uncertainty | `posterior_intervals()`, `surface_intervals()` |
| Reuse the training transformation | `make_ssgl_basis()`, `apply_ssgl_basis()` |
| Obtain posterior mean predictions | `predict()` |
| Read the fitting documentation | `?gd_ssgl`, `?ws_ssgl` |

The GD sampler, Collapsed Allocation-Scale Proposals with Exact Restoration (CASPER), uses balanced block elimination. The fitting interfaces support one to three chains, explicit rates and distinct seeds. They require explicit opt-in and do not tune the rates automatically. This version was checked with saved results and fixed inputs. The example retains its original diagnostic labels, including an advisory warning for GD. It cannot establish the convergence or speed of a new fit.

### Installed files and development tools

After loading the package, use `help("GDSSGL")`, `citation("GDSSGL")` or the following installed files.

```r
system.file("doc", "getting-started.html", package = "GDSSGL")
system.file("NOTICE", package = "GDSSGL")
```

The full runner and plotting script live in the source repository. Recreate the illustration in a new file after the saved example.

```sh
Rscript --vanilla tools/plot_example.R ../gdssgl-test/library ../deviations.png
```

To rebuild the tutorial, work in a disposable copy, add the matching installed library to `R_LIBS` and run `Rscript --vanilla tools/render.R` with knitr and Pandoc installed. The bundled [HTML tutorial](inst/doc/getting-started.html) is ready to open offline.

## Scope and attribution

The tutorial covers one simulation replicate. The satellite application, complete chains, article figures and full simulation study are outside this package.

Original code uses **GPL-3.0-only**. Original tutorial, help and README prose, the example illustration and the two simulation files use **CC BY 4.0**. The [license file](LICENSE) describes these boundaries. Run `citation("GDSSGL")` for the software citation.

**Software authors** Cheng-Han Yu (maintainer) and Qishi Zhan. See [version history](NEWS.md), [provenance](THIRD_PARTY.md) and the [citation record](CITATION.cff).
