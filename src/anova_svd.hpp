/*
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
*/

#ifndef ANOVA_SVD_HPP
#define ANOVA_SVD_HPP

#include <cstddef>
#include <stdexcept>
#include <vector>

#include <Eigen/Dense>

#include "stat_utils.hpp"

namespace stoat {

// ===========================================================================
// ANOVA F-test via SVD-based least squares
// ===========================================================================

/// Result of an SVD-based least-squares fit: residual sum of squares, the
/// numerical rank of the design matrix's column space (rank-revealing SVD),
/// the number of samples, and data metadata.
struct SvdFitResult {
    double rss;
    std::size_t rank;
    DataInfo data_info{};   // metadata about the data (reserved for future use)
    std::size_t nb_sample;  // size of the Y vector
};

/// ANOVA F-test via SVD-based least squares.
///
/// Solves the linear model Y = X * beta by singular value decomposition and
/// computes residual sums of squares (RSS) for one reduced model and several
/// full models. Each full model is compared to the shared reduced model
/// through an FTest; the F value and p-value are computed by FTest, not here.
///
/// The explanatory variables are columns of the Eigen matrix X. The first
/// column is expected to contain only ones (intercept); if it does not, a
/// warning is logged but execution continues.
///
/// Degrees of freedom use the numerical rank of each model's column space
/// (rank-revealing SVD), not the raw number of columns:
///   df_num = rank(full) - rank(reduced)
///   df_den = n_samples - rank(full)
///
/// SVD tolerance: singular values <= tolerance * max_singular_value are
/// treated as zero when determining the rank.
///
/// R comparison (for a single full vs reduced model):
///   fit <- aov(Y ~ X_full)               # full model
///   fit0 <- aov(Y ~ X_reduced)           # reduced model
///   rss_full  <- sum(residuals(fit)^2)
///   rss_reduced <- sum(residuals(fit0)^2)
///   anova(fit)  # gives Df and Sum Sq for verification
class AnovaSvd {
public:
    /// Build the ANOVA solver.
    /// svd_tolerance: relative threshold for singular values (default 1e-10).
    AnovaSvd(const Eigen::MatrixXd& X, const Eigen::VectorXd& Y,
             double svd_tolerance = 1e-10);
    ~AnovaSvd() = default;

    // Run one reduced model against several full models.
    // reduced must be included in every full model (verified internally;
    // std::invalid_argument is thrown otherwise).
    // Returns one FTest per full model:
    //   df_num = rank(full) - rank(reduced)
    //   df_den = n_samples - rank(full)
    std::vector<detail::FTest> run(const IndexList& reduced,
                           const std::vector<IndexList>& full_models) const;

    // Compute the residual sum of squares and numerical rank for the model
    // defined by column indices, solving the least-squares problem by SVD.
    static SvdFitResult compute_rss(const Eigen::MatrixXd& X,
                                    const Eigen::VectorXd& Y,
                                    const IndexList& indices,
                                    double svd_tolerance = 1e-10);

    // Number of observations (rows of X).
    std::size_t n_samples() const noexcept;

    // SVD tolerance used for rank determination.
    double svd_tolerance() const noexcept;

private:
    SvdFitResult compute_rss(const IndexList& indices) const;

    const Eigen::MatrixXd& X_;
    const Eigen::VectorXd& Y_;
    const std::size_t n_;
    const double svd_tolerance_;
};

// ===========================================================================
// Logistic regression + likelihood ratio test
// ===========================================================================

/// Result of fitting a single logistic regression model by maximum
/// likelihood.
///
/// Model: logit(P(Y_i = 1)) = X_i * beta
///
/// Log-likelihood:
///   l(beta) = sum_i [ y_i * log(p_i) + (1 - y_i) * log(1 - p_i) ]
///   where p_i = 1 / (1 + exp(-X_i * beta))
///
/// Gradient (closed form):
///   d l / d beta_j = sum_i (y_i - p_i) * X_ij
///
/// Note: beta coefficients are intentionally NOT returned. The SVD-based
/// optimization avoids the infinite family of solutions in rank-deficient
/// cases; returning a single beta would pick an arbitrary solution. A future
/// function will compute coefficients under user-supplied constraints.
struct LogisticFitResult {
    double log_likelihood;         // maximized log-likelihood
    std::size_t rank;              // numerical rank of X's column space
    int iterations;                // Dlib optimizer iterations
    bool converged;                // whether the optimizer converged
    Penalize penalize = Penalize::None;  // penalization method used
    DataInfo data_info{};          // metadata about the data (reserved)
    std::size_t nb_sample;         // size of the Y vector
};

/// Result of a likelihood ratio test comparing a full model to a reduced
/// (nested) model.
///
/// Deviance:
///   D = -2 * (loglik_reduced - loglik_full)
///
/// Under the null hypothesis (reduced model is true), D follows a
/// chi-squared distribution with df_num = rank(full) - rank(reduced)
/// degrees of freedom.
struct LrtResult {
    double deviance;
    double p_value;
    std::size_t df_num;
    std::size_t df_den;  // n_samples - rank(full), for reference
};

/// Logistic regression with likelihood ratio test.
///
/// Fits logistic regression models logit(P(Y=1)) = X * beta by maximum
/// likelihood, optimizing the log-likelihood with Dlib (function + gradient).
/// The SVD of Eigen is used on the design matrix of each model to handle
/// rank-deficient cases.
///
/// Y must contain exactly two distinct values; they are recoded to 0/1
/// internally (the smaller value becomes 0, the larger becomes 1).
///
/// The reduced model must be nested in every full model (verified internally;
/// std::invalid_argument is thrown otherwise).
///
/// R comparison:
///   mod_reduit  <- glm(y ~ x1,  data = df, family = binomial())
///   mod_complet <- glm(y ~ x1 + x2 + x3, data = df, family = binomial())
///   anova(mod_reduit, mod_complet, test = "Chisq")
class LogisticRegressionLrt {
public:
    /// Build the logistic regression solver.
    /// svd_tolerance: relative threshold for singular values (default 1e-10).
    LogisticRegressionLrt(const Eigen::MatrixXd& X, const Eigen::VectorXd& Y,
                          double svd_tolerance = 1e-10);
    ~LogisticRegressionLrt() = default;

    // Run one reduced model against several full models.
    // Returns one LrtResult per full model.
    std::vector<LrtResult> run(const IndexList& reduced,
                               const std::vector<IndexList>& full_models) const;

    // Fit a single logistic regression model for the given column indices.
    static LogisticFitResult fit(const Eigen::MatrixXd& X,
                            const Eigen::VectorXd& Y,
                            const IndexList& indices,
                            double svd_tolerance = 1e-10);

    // Number of observations (rows of X).
    std::size_t n_samples() const noexcept;

    // SVD tolerance used for rank determination.
    double svd_tolerance() const noexcept;

private:
    LogisticFitResult fit(const IndexList& indices) const;

    const Eigen::MatrixXd& X_;
    Eigen::VectorXd Y_binary_;  // recoded Y (0/1)
    const std::size_t n_;
    const double svd_tolerance_;
};

/// Placeholder for a future constrained linear regression coefficient
/// solver. Declared but not defined: any call site causes a link error.
/// User-supplied constraints will be added once the design is settled.
Eigen::VectorXd linear_regression_coefficients(const Eigen::MatrixXd& X,
                                               const Eigen::VectorXd& Y,
                                               const IndexList& indices);

/// Placeholder for a future constrained logistic regression coefficient
/// solver. Declared but not defined: any call site causes a link error.
/// User-supplied constraints will be added once the design is settled.
Eigen::VectorXd logistic_regression_coefficients(
    const Eigen::MatrixXd& X, const Eigen::VectorXd& Y,
    const IndexList& indices);

} // namespace stoat

#endif
