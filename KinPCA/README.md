# KinPCA

Fast principal component analysis (PCA) of the hybrid relationship matrix H,
which combines pedigree and genomic relationships. `rhpca()` approximates the
leading components without constructing H, so it can be used with large
pedigrees.

## Installation

The package needs the development version of `pedigreeTools`. The CRAN version
does not have the required functions. Install both in this order:

```r
# install.packages("remotes")
remotes::install_github("sakurita17/pedigreeTools")
remotes::install_github("sakurita17/RandPedGenPCA", subdir = "KinPCA")
```

This installs the latest version. For a fixed version, add `ref` with a
release tag, for example `ref = "v0.3.0.9002"` for pedigreeTools and
`ref = "KinPCA-0.0.0.9008"` for KinPCA.

## Input

* `ped`: a pedigree made with `pedigreeTools::pedigree()`.
* `M`: genotypes coded 0, 1 or 2, with individuals in rows and markers in
  columns. Row names are the individual IDs. Missing genotypes are not allowed.
  `M` can be a matrix or a PLINK BED file opened with `BEDMatrix`.

## PCA with metafounders

Metafounders represent the base populations. Put them first in the pedigree, as
parents of the founders. This example has two base populations:

```r
library(pedigreeTools)
library(KinPCA)

set.seed(1)
id   <- as.character(1:60)
pop  <- rep(c("A", "B"), 30)
draw <- function(i) sample(id[seq_len(i - 1)][pop[seq_len(i - 1)] == pop[i]], 1)
sire <- c(paste0("MF_", pop[1:10]), sapply(11:60, draw))
dam  <- c(paste0("MF_", pop[1:10]), sapply(11:60, draw))
ped  <- pedigree(sire  = c("0", "0", sire), dam = c("0", "0", dam),
                 label = c("MF_A", "MF_B", id))

# Genotypes of the last 30 individuals
freq <- list(A = runif(500), B = runif(500))
M <- t(sapply(31:60, function(i) rbinom(500, 2, freq[[pop[i]]])))
rownames(M) <- id[31:60]

# Relationships among metafounders, estimated from the data
gamma <- getGammaL(ped, M, nmf = 2)$gamma

fit <- rhpca(ped, M, gamma = gamma, centred = "0.5", rho = 5, numVectorsTrace = 50)
summary(fit)
ggplot2::autoplot(fit, colour = c("MF", "MF", pop))
```

`rhpca()` does not estimate `gamma`. If the pedigree has metafounders, always
supply it.

## PCA without metafounders

Leave out `gamma`, and use founder allele frequencies if you know them:

```r
fit <- rhpca(ped, M, centred = "alleleFreq", alleleFreq = founder_freq, rho = 5)
```

## Which allele frequencies?

G and the pedigree relationships must refer to the same base population.

| Analysis | Use |
|---|---|
| With metafounders | `centred = "0.5"` (default) |
| Without metafounders, founder frequencies known | `centred = "alleleFreq"` |
| Without metafounders, founder frequencies unknown | `centred = "observed"`, an approximation |

`rhpca()` warns if 0.5 is used without `gamma`, or `gamma` with other
frequencies. See `?rhpca` for the theory and references.

`centredH = TRUE` is a separate option: it centres H itself, not the genotypes.

## Plots

| Function | Result |
|---|---|
| `summary(fit)` | Variance explained by each component (needs `numVectorsTrace`) |
| `plot(fit)`, `ggplot2::autoplot(fit)` | Two components |
| `plot3D(fit)`, `plot3DWithProj(fit)` | Three components (needs `rgl`) |
| `dspc(fit, to = 10000)` | Keeps 10,000 random individuals for plotting |

`randPedPCA` has functions with the same names. If both packages are loaded, use
for example `KinPCA::plot3D()`.

## Numerical details

In this section, K is H, or CHC when `centredH = TRUE`, where C = I - 11'/n.

A Gaussian sketch is multiplied by K, with q orthonormalised power iterations.
Pivoted QR removes numerically dependent columns. The full surviving sketch
is used in B = Q'KQ before selecting rho eigenpairs. An incompatible rho
raises an error rather than silently changing output dimensions. Centred
operators have rank at most n-1. QR uses relative threshold
`100 * .Machine$double.eps * max(dim(sketch))` against the largest pivot.

The relative Frobenius asymmetry `norm(B-t(B), "F") / max(norm(B, "F"), eps)`
is checked before symmetrising B and calling `svd(B)`.
The default `symmetryTol = 1e-8` is a diagnostic threshold, not a universal
error guarantee. Investigate factorisations, conditioning, IDs and operator
construction before relaxing it. Diagnostics add no operator calls.

A Cholesky check of B plus a diagonal numerical tolerance rejects materially
indefinite reduced matrices, so SVD cannot silently hide negative eigenvalues.
The tolerance is `100 * eps * nrow(B) * max(singular_values, eps)`.
`d` contains non-negative singular values, equal to eigenvalues for PSD B.
A valid reduced matrix does not certify positive semidefiniteness in directions
outside the sketch.

| Output | Meaning |
|---|---|
| `u` | n by rho approximate orthonormal eigenvectors of K |
| `d` | rho non-negative singular values (eigenvalues for PSD K), descending |
| `x` | n by rho eigenvalue-scaled scores, `sweep(u, 2, d, "*")` |
| `sdev` | `sqrt(d / max(1, n-1))` |
| `rotation` | r by rho right singular vectors of B; r is the surviving sketch rank |
| `center`, `scale` | Selected relationship centring and FALSE, respectively |
| `varProps` | Optional eigenvalues / Hutch++ trace of the same K |

Scores use the original U*Lambda convention, consistent with `rppca`.
`tcrossprod(x)` approximates the dominant low-rank part of K squared.
`sdev` and `varProps` retain their relationship-eigenvalue definitions;
`sdev` is not the empirical standard deviation of these scaled scores.
Plot axes and distances reflect eigenvalue scaling. For scientific validation,
compare with `eigen(K, symmetric = TRUE)` using eigenspace projectors or
score products, which are invariant to signs and rotations within repeated
eigenspaces.

`hutchH()` uses the same operator settings, independent Rademacher sketches,
QR projection and Hutchinson residual estimation. The existing allocation is
s = round(numVectors * sketchFrac / 2), t = numVectors - s. There are
s + r + t equivalent vector products in up to three block calls. `numVectors`
is not a strict product budget. Rank-deficient sketches are supported.

Hutch++ estimates have sampling uncertainty. Non-finite, numerically
non-positive estimates, or estimates below the retained non-negative spectral
sum, cause a warning and `varProps = NA`; increase `numVectorsTrace` and
investigate conditioning. Other positive estimates still have random error.
No confidence interval is claimed. `attr(pc, "diagnostics")` records the
measured symmetry error, thresholds, sketch rank and optional trace estimate.

Tests and check commands are described in [tests/README.md](tests/README.md).
The small explicit-matrix example is in
[running_examples/centred_pca.R](running_examples/centred_pca.R).
