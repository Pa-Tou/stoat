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

#include "anova_svd.hpp"

#include "log.hpp"

#include <algorithm>
#include <boost/math/distributions/chi_squared.hpp>
#include <dlib/matrix.h>
#include <dlib/optimization.h>

#include <stdexcept>

namespace stoat {

// ===========================================================================
// ANOVA F-test via SVD-based least squares
// ===========================================================================

AnovaSvd::AnovaSvd(const Eigen::MatrixXd& X, const Eigen::VectorXd& Y,
                   double svd_tolerance)
    : X_(X), Y_(Y), n_(X.rows()), svd_tolerance_(svd_tolerance) {
    if (X.rows() != static_cast<Eigen::Index>(Y.size())) {
        throw std::invalid_argument(
            "AnovaSvd: X and Y must have the same number of rows");
    }
    if (X.cols() == 0) {
        throw std::invalid_argument("AnovaSvd: X must have at least one column");
    }

    // The first column is expected to contain only ones (intercept). If it
    // does not, log a warning but continue: it is not an error.
    const bool first_col_is_ones = (X.col(0).array() == 1.0).all();
    if (!first_col_is_ones) {
        stoat::LOG_WARN(
            "AnovaSvd: the first column of X is not all ones (intercept); "
            "this is not an error but the model may be misspecified.",
            "anova_svd_intercept_not_ones");
    }
}

SvdFitResult AnovaSvd::compute_rss(const Eigen::MatrixXd& X,
                                   const Eigen::VectorXd& Y,
                                   const IndexList& indices,
                                   double svd_tolerance) {
    const std::vector<std::size_t> cols = indices.get_all();

    SvdFitResult result{0.0, 0, DataInfo{}, static_cast<std::size_t>(Y.size())};

    if (cols.empty()) {
        // No predictors: residual = deviation from the mean of Y.
        const double y_mean = Y.sum() / static_cast<double>(Y.size());
        result.rss = (Y.array() - y_mean).square().sum();
        result.rank = 0;
        return result;
    }

    Eigen::MatrixXd X_sub(X.rows(), cols.size());
    for (std::size_t j = 0; j < cols.size(); ++j) {
        X_sub.col(static_cast<Eigen::Index>(j)) =
            X.col(static_cast<Eigen::Index>(cols[j]));
    }

    // SVD for rank-revealing least squares.
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(
        X_sub, Eigen::ComputeThinU | Eigen::ComputeThinV);
    const Eigen::VectorXd& singular_values = svd.singularValues();

    // Numerical rank: count singular values above the relative threshold.
    const double max_sv = singular_values.maxCoeff();
    const double threshold = svd_tolerance * max_sv;
    std::size_t rank = 0;
    for (int i = 0; i < singular_values.size(); ++i) {
        if (singular_values(i) > threshold) {
            ++rank;
        }
    }

    // Pseudoinverse solve using only significant singular values.
    const Eigen::MatrixXd& U = svd.matrixU();
    const Eigen::MatrixXd& V = svd.matrixV();
    Eigen::VectorXd beta = Eigen::VectorXd::Zero(X_sub.cols());
    for (std::size_t i = 0; i < rank; ++i) {
        const double uTy = U.col(static_cast<Eigen::Index>(i)).dot(Y);
        beta += (uTy / singular_values(static_cast<Eigen::Index>(i))) *
                V.col(static_cast<Eigen::Index>(i));
    }

    const Eigen::VectorXd residuals = Y - X_sub * beta;
    result.rss = residuals.squaredNorm();
    result.rank = rank;
    return result;
}

SvdFitResult AnovaSvd::compute_rss(const IndexList& indices) const {
    return compute_rss(X_, Y_, indices, svd_tolerance_);
}

std::vector<detail::FTest> AnovaSvd::run(const IndexList& reduced,
                                         const std::vector<IndexList>& full_models) const {
    std::vector<detail::FTest> results;
    results.reserve(full_models.size());

    // The reduced model fit is computed once and shared across all full models.
    const SvdFitResult reduced_fit = compute_rss(reduced);
    const double rss_reduced = reduced_fit.rss;
    const std::size_t rank_reduced = reduced_fit.rank;

    for (const IndexList& full : full_models) {
        // The reduced IndexList must be included in the full IndexList.
        if (!full.contains(reduced)) {
            throw std::invalid_argument(
                "AnovaSvd: the reduced IndexList is not included in a full "
                "IndexList");
        }

        const SvdFitResult full_fit = compute_rss(full);
        const double rss_full = full_fit.rss;
        const std::size_t rank_full = full_fit.rank;

        // Compatibility check: DataInfo and nb_sample must match between
        // the reduced and full models.
        if (reduced_fit.data_info != full_fit.data_info) {
            throw DataInfoMismatch(
                "AnovaSvd: DataInfo differs between the reduced and full "
                "models; F-test comparison is not possible.");
        }
        if (reduced_fit.nb_sample != full_fit.nb_sample) {
            throw NbSampleMismatch(
                "AnovaSvd: nb_sample differs between the reduced and full "
                "models; F-test comparison is not possible.");
        }

        // Degrees of freedom use numerical ranks (rank-revealing SVD), not
        // raw column counts.
        const std::size_t df_num = rank_full - rank_reduced;
        const std::size_t df_den =
            (n_ > rank_full) ? (n_ - rank_full) : 0;

        results.emplace_back(rss_full, rss_reduced, df_num, df_den);
    }

    return results;
}

std::size_t AnovaSvd::n_samples() const noexcept {
    return n_;
}

double AnovaSvd::svd_tolerance() const noexcept {
    return svd_tolerance_;
}

// ===========================================================================
// Logistic regression + likelihood ratio test
// ===========================================================================

namespace {

/// Objective function for logistic regression: negative log-likelihood with
/// closed-form gradient, wrapped for Dlib optimization.
///
/// Optimization is performed in the SVD basis: the design matrix's column
/// space is spanned by the left singular vectors U_r (n_samples x rank)
/// corresponding to significant singular values. We optimize over gamma
/// (size = rank) where the linear predictor is eta = U_r * gamma. This
/// reduces the number of parameters (rank instead of n_cols) and improves
/// numerical stability (columns of U_r are orthonormal).
///
/// Model: logit(P(Y_i = 1)) = (U_r * gamma)_i
///
/// Negative log-likelihood:
///   -l(gamma) = -sum_i [ y_i * log(p_i) + (1 - y_i) * log(1 - p_i) ]
///   where p_i = 1 / (1 + exp(-(U_r * gamma)_i))
///
/// Gradient (closed form):
///   d(-l) / d gamma_j = -sum_i (y_i - p_i) * U_r_ij = sum_i (p_i - y_i) * U_r_ij
class LogisticObjective {
public:
    LogisticObjective(const Eigen::MatrixXd& U_basis,
                      const Eigen::VectorXd& y)
        : U_basis_(U_basis), y_(y) {}

    /// Negative log-likelihood value at gamma.
    double operator()(const dlib::matrix<double, 0, 1>& gamma) const {
        const Eigen::VectorXd gamma_eigen = to_eigen(gamma);
        const Eigen::VectorXd eta = U_basis_ * gamma_eigen;
        // Numerically stable sigmoid: p = 1 / (1 + exp(-eta))
        Eigen::VectorXd p = eta.unaryExpr([](double v) {
            if (v >= 0.0) {
                return 1.0 / (1.0 + std::exp(-v));
            } else {
                const double ev = std::exp(v);
                return ev / (1.0 + ev);
            }
        });
        // Avoid log(0)
        p = p.array().min(1.0 - 1e-15).max(1e-15);
        const double nll = -(y_.array() * p.array().log()
                             + (1.0 - y_.array()) * (1.0 - p.array()).log())
                               .sum();
        return nll;
    }

    /// Gradient of the negative log-likelihood at gamma.
    dlib::matrix<double, 0, 1> gradient(
        const dlib::matrix<double, 0, 1>& gamma) const {
        const Eigen::VectorXd gamma_eigen = to_eigen(gamma);
        const Eigen::VectorXd eta = U_basis_ * gamma_eigen;
        Eigen::VectorXd p = eta.unaryExpr([](double v) {
            if (v >= 0.0) {
                return 1.0 / (1.0 + std::exp(-v));
            } else {
                const double ev = std::exp(v);
                return ev / (1.0 + ev);
            }
        });
        const Eigen::VectorXd residuals = p - y_;
        const Eigen::VectorXd grad_eigen = U_basis_.transpose() * residuals;
        return to_dlib(grad_eigen);
    }

    static Eigen::VectorXd to_eigen(const dlib::matrix<double, 0, 1>& m) {
        Eigen::VectorXd v(m.nr());
        for (long i = 0; i < m.nr(); ++i) {
            v(static_cast<Eigen::Index>(i)) = m(i);
        }
        return v;
    }

    static dlib::matrix<double, 0, 1> to_dlib(const Eigen::VectorXd& v) {
        dlib::matrix<double, 0, 1> m(v.size());
        for (Eigen::Index i = 0; i < v.size(); ++i) {
            m(static_cast<long>(i)) = v(static_cast<Eigen::Index>(i));
        }
        return m;
    }

private:
    const Eigen::MatrixXd& U_basis_;
    const Eigen::VectorXd& y_;
};

} // namespace

LogisticRegressionLrt::LogisticRegressionLrt(
    const Eigen::MatrixXd& X, const Eigen::VectorXd& Y,
    double svd_tolerance)
    : X_(X), n_(X.rows()), svd_tolerance_(svd_tolerance) {
    if (X.rows() != static_cast<Eigen::Index>(Y.size())) {
        throw std::invalid_argument(
            "LogisticRegressionLrt: X and Y must have the same number of rows");
    }
    if (X.cols() == 0) {
        throw std::invalid_argument(
            "LogisticRegressionLrt: X must have at least one column");
    }

    // Verify Y has exactly two distinct values and recode to 0/1.
    Eigen::VectorXd sorted_y = Y;
    std::sort(sorted_y.data(), sorted_y.data() + sorted_y.size());
    // Count unique values.
    std::size_t unique_count = 1;
    for (Eigen::Index i = 1; i < sorted_y.size(); ++i) {
        if (sorted_y(i) != sorted_y(i - 1)) {
            ++unique_count;
        }
    }
    if (unique_count != 2) {
        throw std::invalid_argument(
            "LogisticRegressionLrt: Y must contain exactly two distinct values");
    }
    const double y_min = sorted_y(0);
    const double y_max = sorted_y(sorted_y.size() - 1);

    Y_binary_.resize(Y.size());
    for (Eigen::Index i = 0; i < Y.size(); ++i) {
        Y_binary_(static_cast<Eigen::Index>(i)) =
            (Y(static_cast<Eigen::Index>(i)) > (y_min + y_max) / 2.0) ? 1.0 : 0.0;
    }

    // First column expected to be ones (intercept); warning if not.
    const bool first_col_is_ones = (X.col(0).array() == 1.0).all();
    if (!first_col_is_ones) {
        stoat::LOG_WARN(
            "LogisticRegressionLrt: the first column of X is not all ones "
            "(intercept); this is not an error but the model may be "
            "misspecified.",
            "logistic_regression_intercept_not_ones");
    }
}

LogisticFitResult LogisticRegressionLrt::fit(const Eigen::MatrixXd& X,
                                           const Eigen::VectorXd& Y,
                                           const IndexList& indices,
                                           double svd_tolerance) {
    const std::vector<std::size_t> cols = indices.get_all();

    LogisticFitResult fit_result;
    fit_result.log_likelihood = 0.0;
    fit_result.rank = 0;
    fit_result.iterations = 0;
    fit_result.converged = false;
    fit_result.penalize = Penalize::None;
    fit_result.data_info = DataInfo{};
    fit_result.nb_sample = Y.size();

    // Recode Y to 0/1 (verify exactly two modalities).
    Eigen::VectorXd sorted_y = Y;
    std::sort(sorted_y.data(), sorted_y.data() + sorted_y.size());
    const double y_min = sorted_y(0);
    const double y_max = sorted_y(sorted_y.size() - 1);
    if (y_min == y_max) {
        throw std::invalid_argument(
            "LogisticRegressionLrt::fit: Y must contain exactly two distinct "
            "values");
    }
    Eigen::VectorXd y_binary(Y.size());
    for (Eigen::Index i = 0; i < Y.size(); ++i) {
        y_binary(static_cast<Eigen::Index>(i)) =
            (Y(static_cast<Eigen::Index>(i)) > (y_min + y_max) / 2.0) ? 1.0 : 0.0;
    }

    if (cols.empty()) {
        // Intercept-only model: p = mean(y_binary), log-likelihood is closed
        // form.
        const double p = y_binary.mean();
        const double p_clipped = std::min(std::max(p, 1e-15), 1.0 - 1e-15);
        fit_result.log_likelihood =
            (y_binary.array() * std::log(p_clipped)
             + (1.0 - y_binary.array()) * std::log(1.0 - p_clipped))
                .sum();
        fit_result.rank = 0;
        fit_result.converged = true;
        return fit_result;
    }

    // Build sub-design matrix.
    Eigen::MatrixXd X_sub(X.rows(), cols.size());
    for (std::size_t j = 0; j < cols.size(); ++j) {
        X_sub.col(static_cast<Eigen::Index>(j)) =
            X.col(static_cast<Eigen::Index>(cols[j]));
    }

    // SVD for rank-revealing basis of span(X_sub).
    // U_r (n_samples x rank) is an orthonormal basis for the column space.
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(
        X_sub, Eigen::ComputeThinU | Eigen::ComputeThinV);
    const Eigen::MatrixXd& U = svd.matrixU();
    const Eigen::VectorXd& singular_values = svd.singularValues();

    // Numerical rank: count singular values above the relative threshold.
    const double max_sv = singular_values.maxCoeff();
    const double threshold = svd_tolerance * max_sv;
    std::size_t rank = 0;
    for (int i = 0; i < singular_values.size(); ++i) {
        if (singular_values(i) > threshold) {
            ++rank;
        }
    }

    // Orthonormal basis for span(X_sub): first `rank` columns of U.
    const Eigen::MatrixXd U_r =
        U.block(0, 0, U.rows(), static_cast<Eigen::Index>(rank));

    // Optimize negative log-likelihood with Dlib in the SVD basis.
    // We optimize over gamma (size = rank) where eta = U_r * gamma.
    LogisticObjective objective(U_r, y_binary);
    dlib::matrix<double, 0, 1> gamma_dlib(rank);
    gamma_dlib = 0.0;

    const auto nll_fn = [&objective](const dlib::matrix<double, 0, 1>& g) {
        return objective(g);
    };
    const auto nll_grad = [&objective](const dlib::matrix<double, 0, 1>& g) {
        return objective.gradient(g);
    };

    dlib::find_min(
        dlib::bfgs_search_strategy(),
        dlib::objective_delta_stop_strategy(1e-7),
        nll_fn,
        nll_grad,
        gamma_dlib,
        -1e100);

    const Eigen::VectorXd gamma = LogisticObjective::to_eigen(gamma_dlib);

    // Compute log-likelihood at optimum: eta = U_r * gamma.
    const Eigen::VectorXd eta = U_r * gamma;
    Eigen::VectorXd p = eta.unaryExpr([](double v) {
        if (v >= 0.0) {
            return 1.0 / (1.0 + std::exp(-v));
        } else {
            const double ev = std::exp(v);
            return ev / (1.0 + ev);
        }
    });
    p = p.array().min(1.0 - 1e-15).max(1e-15);
    const double log_likelihood =
        (y_binary.array() * p.array().log()
         + (1.0 - y_binary.array()) * (1.0 - p.array()).log())
            .sum();

    fit_result.log_likelihood = log_likelihood;
    fit_result.rank = rank;
    fit_result.converged = true;

    return fit_result;
}

LogisticFitResult LogisticRegressionLrt::fit(const IndexList& indices) const {
    return fit(X_, Y_binary_, indices, svd_tolerance_);
}

std::vector<LrtResult> LogisticRegressionLrt::run(
    const IndexList& reduced,
    const std::vector<IndexList>& full_models) const {
    std::vector<LrtResult> results;
    results.reserve(full_models.size());

    // Fit the reduced model once.
    const LogisticFitResult reduced_fit = fit(reduced);
    const double loglik_reduced = reduced_fit.log_likelihood;
    const std::size_t rank_reduced = reduced_fit.rank;

    for (const IndexList& full : full_models) {
        // The reduced IndexList must be included in the full IndexList.
        if (!full.contains(reduced)) {
            throw std::invalid_argument(
                "LogisticRegressionLrt: the reduced IndexList is not included "
                "in a full IndexList");
        }

        const LogisticFitResult full_fit = fit(full);
        const double loglik_full = full_fit.log_likelihood;
        const std::size_t rank_full = full_fit.rank;

        // Compatibility check: penalize, DataInfo and nb_sample must match
        // between the reduced and full models.
        if (reduced_fit.penalize != full_fit.penalize) {
            throw PenalizeMismatch(
                "LogisticRegressionLrt: penalize differs between the reduced "
                "and full models; likelihood-ratio test is not possible.");
        }
        if (reduced_fit.data_info != full_fit.data_info) {
            throw DataInfoMismatch(
                "LogisticRegressionLrt: DataInfo differs between the reduced "
                "and full models; likelihood-ratio test is not possible.");
        }
        if (reduced_fit.nb_sample != full_fit.nb_sample) {
            throw NbSampleMismatch(
                "LogisticRegressionLrt: nb_sample differs between the reduced "
                "and full models; likelihood-ratio test is not possible.");
        }

        // Degrees of freedom use numerical ranks.
        const std::size_t df_num = rank_full - rank_reduced;
        const std::size_t df_den =
            (n_ > rank_full) ? (n_ - rank_full) : 0;

        // Likelihood-ratio statistic: D = 2 * (loglik_full - loglik_reduced)
        // P-value from chi-squared distribution (upper tail).
        // Using detail::LikelihoodRatioTest (internal to this file) rather than
        // computing inline, so that the test is centralized and reusable.
        const detail::LikelihoodRatioTest lrt(
            loglik_full, loglik_reduced, df_num);
        const double deviance = lrt.statistic();
        double p_value = 1.0;
        if (df_num > 0) {
            p_value = lrt.p_value();
        }

        results.emplace_back(LrtResult{deviance, p_value, df_num, df_den});
    }

    return results;
}

std::size_t LogisticRegressionLrt::n_samples() const noexcept {
    return n_;
}

double LogisticRegressionLrt::svd_tolerance() const noexcept {
    return svd_tolerance_;
}

} // namespace stoat
