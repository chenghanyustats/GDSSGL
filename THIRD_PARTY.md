# Source and dependency notes

The [notice](inst/NOTICE) lists the six functions in `R/basis_original.R` that match [common.R](https://github.com/Qishi7/GD_SSGL/blob/962d11d1e90c9e909be6d7c7c8c27eac46a0ef31/new_method_comparison/R/common/common.R#L3-L59) and [newssgl_intercept.R](https://github.com/Qishi7/GD_SSGL/blob/962d11d1e90c9e909be6d7c7c8c27eac46a0ef31/new_method_comparison/R/methods/accelerated/newssgl_intercept.R#L32-L72) in Qishi Zhan’s earlier repository. The [license](LICENSE) covers the specified GDSSGL materials. It does not grant rights to the rest of that repository.

## Native interface

The interface uses Rcpp and RcppArmadillo. To verify the generated registrations, run `Rcpp::compileAttributes()` in a disposable source copy with `src/c4_kernel.h` temporarily outside the scanned directory. The header is included in the adapter and has its own internal annotations. Scanning it separately can introduce duplicate exports. Restore the header before compiling. Preserve the two Armadillo aliases immediately after the Armadillo include in `src/RcppExports.cpp`. Compare both generated files against the distributed versions. No regeneration is needed to install GDSSGL.

## External software

R supplies stats, splines and the interfaces to BLAS and LAPACK. Rcpp, RcppArmadillo and GIGrvg are separate dependencies. Their tested versions declare GPL (>= 2). The plotting script uses R graphics and the system sans font. The documentation build uses knitr and Pandoc. The HTML tutorial uses an original local template, with no embedded external script, font or stylesheet. The software dependencies themselves are not distributed here.
