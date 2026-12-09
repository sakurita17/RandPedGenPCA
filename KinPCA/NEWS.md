# KinPCA 0.0.0.9008

* Package renamed from `randPedGenPCA` to `KinPCA`. Use `library(KinPCA)`.
* `dspc()` also accepts `rppca` objects from randPedPCA.
* The first argument of `autoplot()` for `rhpca` objects is now `object`, as in
  ggplot2.
* Add examples to the help pages, and installation and metafounder instructions
  to the README.

# KinPCA 0.0.0.9007

* Remove support for genotypes prepared with `pedigreeTools::prepareGx()`, which
  no longer exists. Pass the genotypes directly. Results are unchanged.
* Require pedigreeTools >= 0.3.0.9000. CRAN 0.3 lacks the functions needed here.

# KinPCA 0.0.0.9005

* Warn in `rhpca()` and `hutchH()` when the allele frequencies and `gamma` refer
  to different base populations: 0.5 without `gamma`, or `gamma` with other
  frequencies. Only for pedigree input. Numerical results are unchanged.
* Document which allele frequencies to use with and without metafounders.
* Register the `print()`, `summary()`, `plot()` and `autoplot()` methods for
  `rhpca` objects, and export `plot3D()`, `plot3DWithProj()` and `dspc()`.

# KinPCA 0.0.0.9003

* Use one production route for every pedigree/genotyping size: exact dependency
  reduction followed by one cached direct factorization shared by Hutch++ and PCA.
* Select reduced by default in PCA, standalone Hutch++ and implicit operators.
* Cholesky and PCG remain explicit experimental/reference options; no size-based
  strategy switch is introduced. Public calls need no solver selection.

# KinPCA 0.0.0.9002

* OPT-002: expose solver, solver_tol, solver_maxiter and solver_preconditioner
  controls for PCA and Hutch++. Cached Cholesky remains the default.
* Add matrix-free PCG (approximate) and exact factor-dependency reduction options.
* Save plain solver diagnostics in the PCA diagnostic attribute.
* Require pedigreeTools >= 0.2.0.9002. No solver silently replaces a failed PCG run.

# KinPCA 0.0.0.9001

* OPT-001 (2026-11-05): prepare one bound Masuda factorization per fixed H/CHC
  operator and share it between Hutch++ trace estimation and PCA iterations.
* Require pedigreeTools >= 0.2.0.9001 for the prepared-cache API.
* Preserve Gaussian/Rademacher draw order and the original U*d score convention.
* No target-population speedup has been claimed; see the benchmark change record.
