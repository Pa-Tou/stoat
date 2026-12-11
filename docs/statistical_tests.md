<!--
STOAT (Snarl Tree Orchestrated Association Test)
Copyright (C) 2026  INRAE

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
-->

# Statistical test implementation

This document describes how the SVD-based linear and logistic association tests
are implemented in `src/stat_utils.hpp`, `src/stat_utils.cpp`,
`src/anova_svd.hpp`, and `src/anova_svd.cpp`.

## Statistical and numerical models

### Data and model representation

Each test operates on a design matrix `X` (`n_samples x p`) and a response
vector `Y` (`n_samples`). Columns of `X` are explanatory variables; column 0 is
expected to be the intercept (all ones). A model is defined by an `IndexList`,
which is the set of column indices selected from `X`.

Two models are compared at a time:

- a **reduced** (null) model;
- one or more **full** models.

Every full model must be nested: the reduced model's index set must be included
in the full model's index set. The reduced model is fitted once and reused for
each full model.

### Linear model fitting (SVD least squares)

`AnovaSvd` fits a linear model

```
Y = X_sub * beta + residual
```

where `X_sub` contains the selected columns of `X`. The fit uses a thin
singular value decomposition:

```
X_sub = U * S * V^T
```

Singular values are treated as zero when they are below a relative threshold:

```
s_i <= svd_tolerance * max(S),    svd_tolerance = 1e-10 by default
```

The numerical rank is the number of singular values above this threshold. The
least-squares solution uses only those significant components (truncated
pseudoinverse):

```
beta = sum_{i < rank} (u_i^T * Y / s_i) * v_i
RSS  = ||Y - X_sub * beta||^2
```

This rank-revealing computation makes the fit stable when columns are collinear
or duplicated: redundant columns do not inflate the rank.

Special case: when the index set is empty, the model is intercept-only with
`rank = 0` and

```
RSS = sum((Y - mean(Y))^2)
```

### ANOVA F-test (nested linear models)

For each full/reduced pair, `AnovaSvd` computes an F-test from the two RSS
values. Degrees of freedom are derived from numerical ranks, not raw column
counts:

```
df_num = rank(full) - rank(reduced)
df_den = n_samples - rank(full)
```

The statistic and p-value are:

```
F = ((SSE_reduced - SSE_full) / df_num) / (SSE_full / df_den)
p = P(F_{df_num, df_den} >= F)
```

The p-value is the upper tail of the Fisher F distribution
(`boost::math::fisher_f_distribution`, evaluated with
`boost::math::cdf(complement(...))`).

Degenerate inputs produce `F = 0`, `p = 1` instead of an error (`df_num == 0`,
`df_den == 0`, non-positive denominator, or a negative F caused by numerical
noise, which is clamped to zero).

### Logistic model fitting

`LogisticRegressionLrt` fits a binary logistic model

```
logit(P(Y_i = 1)) = eta_i
```

by maximum likelihood.

**Response recoding.** `Y` must contain exactly two distinct values. Values are
recoded to 0/1 using the midpoint of the minimum and maximum:

```
y_i = (Y_i > (min(Y) + max(Y)) / 2) ? 1 : 0
```

**SVD basis.** The selected design matrix is decomposed as
`X_sub = U * S * V^T`. Only the left singular vectors corresponding to
significant singular values are kept, forming an orthonormal basis
`U_r` (`n_samples x rank`) for the column space of `X_sub`. The linear
predictor is parameterised in this basis:

```
eta = U_r * gamma
p_i = sigmoid(eta_i) = 1 / (1 + exp(-eta_i))
```

Optimising `gamma` (size `rank`) instead of raw column coefficients reduces the
parameter count and avoids arbitrary solutions in rank-deficient designs.

**Objective and gradient.** The optimiser minimises the negative log-likelihood:

```
-l(gamma) = -sum_i [ y_i * log(p_i) + (1 - y_i) * log(1 - p_i) ]
```

The gradient is closed form:

```
d(-l) / d gamma = U_r^T * (p - y)
```

The sigmoid and the log terms are evaluated in a numerically stable form
(separate branches for positive/negative `eta`, probabilities clamped away from
0 and 1).

**Optimiser.** Minimisation uses Dlib `find_min` with a BFGS search strategy
and an objective-delta stop strategy (`1e-7`). The maximised log-likelihood is
then evaluated at the optimum.

**Intercept-only model.** When the index set is empty, no optimisation is run.
The fit uses the closed form `p = mean(y)`, `rank = 0`, `converged = true`, and
the corresponding Bernoulli log-likelihood.

### Likelihood-ratio test (nested logistic models)

For each full/reduced pair, the likelihood-ratio statistic is:

```
LR = 2 * (loglik_full - loglik_reduced)
p  = P(chi2_{df} >= LR),    df = rank(full) - rank(reduced)
```

The p-value is the upper tail of the chi-square distribution
(`boost::math::chi_squared_distribution`). When `df == 0`, the p-value is 1.
Non-finite or negative LR values (numerical noise) are treated as degenerate
and yield `LR = 0`, `p = 1`.

### Numerical and validation rules

- **SVD tolerance** is relative to the largest singular value; increasing it
  lowers the numerical rank and changes degrees of freedom.
- **Nested-model check**: a reduced model that is not contained in a full model
  is rejected (`std::invalid_argument`).
- **Compatibility checks** before a test: both models must have the same
  `nb_sample` and `DataInfo`; logistic fits must also have the same `Penalize`
  value. Mismatches raise `DataInfoMismatch`, `NbSampleMismatch`, or
  `PenalizeMismatch` (all derived from `std::invalid_argument`).
- **Input checks**: `X`/`Y` row counts must match, `X` must have at least one
  column, and logistic `Y` must contain exactly two distinct values.
- **Intercept warning**: if column 0 is not all ones, a warning is logged and
  execution continues.

## Classes and organisation

### Overview

```mermaid
classDiagram
    direction TB

    class IndexList {
        +add(index)
        +remove(index)
        +contains(index) bool
        +size() size_t
        +get_all() vector~size_t~
        +toStr() string
        +fromStr(string)
    }

    class DataInfo {
        +operator==() bool
    }

    class Penalize {
        <<enumeration>>
        None
        Firth
    }

    class ModelComparisonError
    class DataInfoMismatch
    class NbSampleMismatch
    class PenalizeMismatch
    ModelComparisonError <|-- DataInfoMismatch
    ModelComparisonError <|-- NbSampleMismatch
    ModelComparisonError <|-- PenalizeMismatch

    class SvdFitResult {
        +rss : double
        +rank : size_t
        +data_info : DataInfo
        +nb_sample : size_t
    }

    class LogisticFitResult {
        +log_likelihood : double
        +rank : size_t
        +iterations : int
        +converged : bool
        +penalize : Penalize
        +data_info : DataInfo
        +nb_sample : size_t
    }

    class LrtResult {
        +deviance : double
        +p_value : double
        +df_num : size_t
        +df_den : size_t
    }

    class FTest {
        <<detail>>
        +f_value() double
        +p_value() double
    }

    class LikelihoodRatioTest {
        <<detail>>
        +statistic() double
        +p_value() double
    }

    class AnovaSvd {
        +AnovaSvd(X, Y, svd_tolerance)
        +run(reduced, full_models) vector~FTest~
        +compute_rss(X, Y, indices, tol) SvdFitResult
    }

    class LogisticRegressionLrt {
        +LogisticRegressionLrt(X, Y, svd_tolerance)
        +run(reduced, full_models) vector~LrtResult~
        +fit(X, Y, indices, tol) LogisticFitResult
    }

    class LogisticObjective {
        <<internal>>
        -U_basis
        -y
        +operator()(gamma) double
        +gradient(gamma) vector
    }

    AnovaSvd --> IndexList : selects columns
    AnovaSvd --> SvdFitResult : computes
    AnovaSvd --> FTest : creates
    AnovaSvd ..> DataInfoMismatch : throws
    AnovaSvd ..> NbSampleMismatch : throws

    LogisticRegressionLrt --> IndexList : selects columns
    LogisticRegressionLrt --> LogisticFitResult : computes
    LogisticRegressionLrt --> LikelihoodRatioTest : creates
    LogisticRegressionLrt --> LogisticObjective : optimizes
    LogisticRegressionLrt ..> DataInfoMismatch : throws
    LogisticRegressionLrt ..> NbSampleMismatch : throws
    LogisticRegressionLrt ..> PenalizeMismatch : throws

    SvdFitResult --> DataInfo
    LogisticFitResult --> DataInfo
    LogisticFitResult --> Penalize
```

### Responsibilities

| Component | Responsibility |
| --- | --- |
| `IndexList` | Ordered, duplicate-free set of column indices; model selection and range serialisation (`a-b` notation). |
| `DataInfo` | Model metadata placeholder; equality-comparable so compatibility checks can evolve without changing callers. |
| `Penalize` | Identifies the logistic fitting mode (`None`, `Firth` reserved). |
| `ModelComparisonError` and derived exceptions | Report incompatible models; inherit from `std::invalid_argument` and append an optional detail message to a fixed default message. |
| `SvdFitResult` | Output of one linear fit: RSS, numerical rank, `DataInfo`, sample count. |
| `LogisticFitResult` | Output of one logistic fit: log-likelihood, rank, optimiser status, penalisation mode, `DataInfo`, sample count. |
| `LrtResult` | Output of one likelihood-ratio comparison: deviance, p-value, numerator and denominator degrees of freedom. |
| `detail::FTest` | Pure statistic computation from two RSS values and two degrees of freedom; no model access, no compatibility checks. |
| `detail::LikelihoodRatioTest` | Pure statistic computation from two log-likelihoods and a degree-of-freedom difference. |
| `AnovaSvd` | Owns the linear data (`X`, `Y`, tolerance), fits models by SVD, validates nesting/compatibility, and emits `FTest` results. |
| `LogisticRegressionLrt` | Owns the data (`X`, recoded binary `Y`, tolerance), fits logistic models in an SVD basis, validates nesting/compatibility, and emits `LrtResult` values. |
| `LogisticObjective` (anonymous namespace, `.cpp` only) | Dlib-compatible callable exposing negative log-likelihood and gradient over the SVD-basis parameter `gamma`; not part of the public interface. |

### Execution flow

```mermaid
flowchart LR
    A[IndexList reduced + full models] --> B[Fit reduced once]
    B --> C{For each full model}
    C --> D[Check nesting]
    D --> E[Fit full model]
    E --> F[Check compatibility]
    F --> G[Compute statistic and p-value]
    G --> C
    G --> H[Vector of results]
```

For `AnovaSvd::run`, "fit" means `compute_rss` (SVD + RSS + rank) and "statistic"
means `detail::FTest`. For `LogisticRegressionLrt::run`, "fit" means `fit`
(SVD basis + Dlib optimisation + log-likelihood) and "statistic" means
`detail::LikelihoodRatioTest`.

The `detail` namespace isolates the statistic classes: `AnovaSvd` and
`LogisticRegressionLrt` are responsible for model compatibility, while `FTest`
and `LikelihoodRatioTest` only compute from already-validated numeric inputs.

### Integration

Production code in `src/snarl_analyzer.cpp` builds the reduced and full
`IndexList` values from the genotype/covariate matrix layout (intercept and
covariates in the reduced model; all columns in the full model), runs the
appropriate solver, and reads the p-value from the first result.

The legacy solvers in `src/stats_test.cpp` (`LinearRegression` and
`LogisticRegression`) remain in the codebase for reference and non-regression
tests; the new solvers are the active path in the analyser.

## Build dependencies

- Eigen: matrix storage and Jacobi SVD.
- Boost.Math: Fisher F and chi-square upper-tail probabilities.
- Dlib: BFGS minimisation for logistic fitting.
