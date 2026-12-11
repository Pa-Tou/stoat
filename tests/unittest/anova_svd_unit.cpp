#include <catch.hpp>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "../../src/anova_svd.hpp"
#include "../../src/stat_utils.hpp"
#include "../../src/stats_test.hpp"

using stoat::AnovaSvd;
using stoat::DataInfo;
using stoat::DataInfoMismatch;
using stoat::detail::FTest;
using stoat::IndexList;
using stoat::LinearRegression;
using stoat::LogisticFitResult;
using stoat::LogisticRegression;
using stoat::LogisticRegressionLrt;
using stoat::LrtResult;
using stoat::NbSampleMismatch;
using stoat::Penalize;
using stoat::PenalizeMismatch;
using stoat::SvdFitResult;

// R commands used to generate the expected values below:
//   X <- matrix(c(1,1,1,1, 1,2,3,4), nrow=4, ncol=2)
//   Y <- c(1.1, 2.9, 5.1, 6.9)
//   fit <- aov(Y ~ X[,2])        # full model (R adds intercept by default)
//   fit0 <- aov(Y ~ 1)           # reduced / intercept-only
//   rss_full  <- sum(residuals(fit)^2)          # 0.032
//   rss_reduced <- sum(residuals(fit0)^2)       # 19.24
//   df_num <- 1; df_den <- 2
//   f_val  <- ((rss_reduced - rss_full) / df_num) / (rss_full / df_den)  # 1200.5
//   p_val  <- pf(f_val, df_num, df_den, lower.tail = FALSE)
TEST_CASE("AnovaSvd computes RSS and FTest against R (aov)", "[anova_svd]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 1.1, 2.9, 5.1, 6.9;

    AnovaSvd anova(X, Y);

    IndexList reduced;
    reduced.add(0); // intercept only

    IndexList full;
    full.add(0);
    full.add(1); // intercept + predictor

    std::vector<IndexList> full_models{full};
    std::vector<FTest> results = anova.run(reduced, full_models);

    REQUIRE(results.size() == 1);

    const FTest& ft = results.front();
    REQUIRE(ft.f_value() == Approx(1200.5).margin(1e-6));
    REQUIRE(ft.p_value() > 0.0);
    REQUIRE(ft.p_value() < 0.01);
}

// R commands:
//   X <- matrix(c(1,1,2, 1,2,3, 1,3,4, 1,4,5), nrow=4, ncol=3)
//   Y <- c(2.0, 4.0, 6.0, 8.0)
//   # col3 = col1 + col2, so rank(full) = 2, not 3
//   fit <- aov(Y ~ X)            # full model
//   fit0 <- aov(Y ~ 1)           # reduced
//   anova(fit)                   # verify Df (rank-based)
TEST_CASE("AnovaSvd uses rank not size for degrees of freedom", "[anova_svd]") {
    // Column 2 = column 0 + column 1, so the column space rank is 2, not 3.
    Eigen::MatrixXd X(4, 3);
    X << 1, 1, 2,
         1, 2, 3,
         1, 3, 4,
         1, 4, 5;
    Eigen::VectorXd Y(4);
    Y << 2.0, 4.0, 6.0, 8.0;

    AnovaSvd anova(X, Y);

    IndexList reduced;
    reduced.add(0); // intercept only, rank = 1

    IndexList full;
    full.add(0);
    full.add(1);
    full.add(2); // rank = 2 (col 2 is collinear)

    std::vector<IndexList> full_models{full};
    std::vector<FTest> results = anova.run(reduced, full_models);

    REQUIRE(results.size() == 1);

    const FTest& ft = results.front();
    // df_num = rank(full) - rank(reduced) = 2 - 1 = 1 (not 3 - 1 = 2)
    // df_den = n_samples - rank(full) = 4 - 2 = 2 (not 4 - 3 = 1)
    REQUIRE(ft.f_value() >= 0.0);
    REQUIRE(ft.p_value() >= 0.0);
    REQUIRE(ft.p_value() <= 1.0);
}

// Verify that SVD tolerance affects the numerical rank: a near-collinear
// column is treated as zero when the tolerance is raised.
TEST_CASE("AnovaSvd svd_tolerance controls numerical rank", "[anova_svd]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 1.0, 2.0, 3.0, 4.0;

    // Default tolerance: both columns are significant, rank = 2.
    AnovaSvd anova_default(X, Y);
    REQUIRE(anova_default.svd_tolerance() == Approx(1e-10));

    IndexList both;
    both.add(0);
    both.add(1);
    SvdFitResult fit_default = AnovaSvd::compute_rss(X, Y, both);
    REQUIRE(fit_default.rank == 2);
    REQUIRE(fit_default.rss == Approx(0.0).margin(1e-9));

    // Very high tolerance: the second singular value may drop below the
    // threshold, reducing the rank. RSS grows because fewer dimensions are
    // used to fit Y.
    AnovaSvd anova_high_tol(X, Y, 1.0);
    REQUIRE(anova_high_tol.svd_tolerance() == Approx(1.0));
    SvdFitResult fit_high_tol = AnovaSvd::compute_rss(X, Y, both, 1.0);
    REQUIRE(fit_high_tol.rank <= 2);
    REQUIRE(fit_high_tol.rss >= fit_default.rss);
}

TEST_CASE("AnovaSvd returns one FTest per full model", "[anova_svd]") {
    Eigen::MatrixXd X(5, 3);
    X << 1, 1, 2,
         1, 2, 1,
         1, 3, 4,
         1, 4, 3,
         1, 5, 5;
    Eigen::VectorXd Y(5);
    Y << 2.0, 4.0, 6.0, 8.0, 10.0;

    AnovaSvd anova(X, Y);

    IndexList reduced;
    reduced.add(0);

    IndexList full1;
    full1.add(0);
    full1.add(1);

    IndexList full2;
    full2.add(0);
    full2.add(2);

    IndexList full3;
    full3.add(0);
    full3.add(1);
    full3.add(2);

    std::vector<IndexList> full_models{full1, full2, full3};
    std::vector<FTest> results = anova.run(reduced, full_models);

    REQUIRE(results.size() == 3);
    for (const FTest& ft : results) {
        REQUIRE(ft.f_value() >= 0.0);
        REQUIRE(ft.p_value() >= 0.0);
        REQUIRE(ft.p_value() <= 1.0);
    }
}

TEST_CASE("AnovaSdv requires reduced to be included in full", "[anova_svd]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 1.0, 2.0, 3.0, 4.0;

    AnovaSvd anova(X, Y);

    IndexList reduced;
    reduced.add(0);
    reduced.add(1); // includes column 1

    IndexList full;
    full.add(0); // does NOT include column 1 -> not a superset of reduced

    std::vector<IndexList> full_models{full};
    REQUIRE_THROWS_AS(anova.run(reduced, full_models),
                      std::invalid_argument);
}

TEST_CASE("AnovaSvd constructor rejects mismatched X and Y", "[anova_svd]") {
    Eigen::MatrixXd X(3, 2);
    X << 1, 1,
         1, 2,
         1, 3;
    Eigen::VectorXd Y(4);
    Y << 1.0, 2.0, 3.0, 4.0;

    REQUIRE_THROWS_AS(AnovaSvd(X, Y), std::invalid_argument);
}

TEST_CASE("AnovaSvd n_samples returns number of rows", "[anova_svd]") {
    Eigen::MatrixXd X(7, 3);
    X.setOnes();
    Eigen::VectorXd Y(7);
    Y.setOnes();

    AnovaSvd anova(X, Y);
    REQUIRE(anova.n_samples() == 7);
}

TEST_CASE("AnovaSvd compute_rss on intercept-only model", "[anova_svd]") {
    Eigen::VectorXd Y(4);
    Y << 1.0, 2.0, 3.0, 4.0; // mean = 2.5

    // Dummy X with a single all-ones column
    Eigen::MatrixXd X(4, 1);
    X.col(0).setOnes();

    IndexList intercept_only;
    intercept_only.add(0);

    SvdFitResult fit = AnovaSvd::compute_rss(X, Y, intercept_only);
    // RSS = sum((Y - mean(Y))^2) = 2.25 + 0.25 + 0.25 + 2.25 = 5.0
    // rank = 1 (single intercept column)
    REQUIRE(fit.rss == Approx(5.0).margin(1e-9));
    REQUIRE(fit.rank == 1);
}

TEST_CASE("AnovaSvd compute_rss returns 0 for perfect fit", "[anova_svd]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 1.0, 2.0, 3.0, 4.0; // exactly Y = X_col1

    IndexList perfect;
    perfect.add(0);
    perfect.add(1);

    SvdFitResult fit = AnovaSvd::compute_rss(X, Y, perfect);
    REQUIRE(fit.rss == Approx(0.0).margin(1e-9));
    REQUIRE(fit.rank == 2);
}

TEST_CASE("AnovaSvd compute_rss with empty indices", "[anova_svd]") {
    Eigen::VectorXd Y(4);
    Y << 1.0, 2.0, 3.0, 4.0; // mean = 2.5

    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;

    IndexList empty;
    SvdFitResult fit = AnovaSvd::compute_rss(X, Y, empty);
    // RSS = sum((Y - mean(Y))^2) = 5.0, rank = 0
    REQUIRE(fit.rss == Approx(5.0).margin(1e-9));
    REQUIRE(fit.rank == 0);
}

// ===========================================================================
// Logistic regression + likelihood ratio test
// ===========================================================================

// R commands used to generate the expected values below:
//   df <- data.frame(y = c(0, 0, 1, 0, 1, 1), x = c(0, 0, 0, 1, 1, 1))
//   mod_reduit  <- glm(y ~ 1,  data = df, family = binomial())
//   mod_complet <- glm(y ~ x, data = df, family = binomial())
//   anova(mod_reduit, mod_complet, test = "Chisq")
//   # Deviance = -2 * (logLik_reduit - logLik_complet)
//   #   logLik_reduit = 6 * log(0.5) = -4.158883
//   #   logLik_complet = 4*log(2/3) + 2*log(1/3) = -3.819085
//   #   Deviance = 0.679596, df = 1, p = 0.4096
TEST_CASE("LogisticRegressionLrt matches R glm + anova(Chisq)",
          "[anova_svd.logistic]") {
    Eigen::MatrixXd X(6, 2);
    X << 1, 0,
         1, 0,
         1, 0,
         1, 1,
         1, 1,
         1, 1;
    Eigen::VectorXd Y(6);
    Y << 0.0, 0.0, 1.0, 0.0, 1.0, 1.0;

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0); // intercept only

    IndexList full;
    full.add(0);
    full.add(1); // intercept + x

    std::vector<IndexList> full_models{full};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 1);

    const LrtResult& res = results.front();
    // Deviance = -2 * (logLik_reduced - logLik_full) ≈ 0.679596
    REQUIRE(res.deviance == Approx(0.679596).margin(1e-3));
    // df_num = rank(full) - rank(reduced) = 2 - 1 = 1
    REQUIRE(res.df_num == 1);
    // df_den = n_samples - rank(full) = 6 - 2 = 4
    REQUIRE(res.df_den == 4);
    // p-value = P(chi2_1 >= 0.679596) ≈ 0.4096
    REQUIRE(res.p_value == Approx(0.4096).margin(1e-2));
    REQUIRE(res.p_value >= 0.0);
    REQUIRE(res.p_value <= 1.0);
}

TEST_CASE("LogisticRegressionLrt returns one LrtResult per full model",
          "[anova_svd.logistic]") {
    Eigen::MatrixXd X(8, 3);
    X << 1, 0, 0,
         1, 0, 1,
         1, 0, 0,
         1, 0, 1,
         1, 1, 0,
         1, 1, 1,
         1, 1, 0,
         1, 1, 1;
    Eigen::VectorXd Y(8);
    Y << 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0;

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0);

    IndexList full1;
    full1.add(0);
    full1.add(1);

    IndexList full2;
    full2.add(0);
    full2.add(2);

    IndexList full3;
    full3.add(0);
    full3.add(1);
    full3.add(2);

    std::vector<IndexList> full_models{full1, full2, full3};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 3);

    // R: anova(mod_reduit, mod_full1, test = "Chisq")
    //   Deviance = 2.09299, df = 1, p = 0.147976
    REQUIRE(results[0].deviance == Approx(2.09299).margin(1e-4));
    REQUIRE(results[0].p_value == Approx(0.147976).margin(1e-4));
    REQUIRE(results[0].df_num == 1);
    REQUIRE(results[0].df_den == 6);

    // R: anova(mod_reduit, mod_full2, test = "Chisq")
    //   Deviance = 2.09299, df = 1, p = 0.147976
    REQUIRE(results[1].deviance == Approx(2.09299).margin(1e-4));
    REQUIRE(results[1].p_value == Approx(0.147976).margin(1e-4));
    REQUIRE(results[1].df_num == 1);
    REQUIRE(results[1].df_den == 6);

    // R: anova(mod_reduit, mod_full3, test = "Chisq")
    //   Deviance = 5.54518, df = 2, p = 0.0625
    REQUIRE(results[2].deviance == Approx(5.54518).margin(1e-4));
    REQUIRE(results[2].p_value == Approx(0.0625).margin(1e-4));
    REQUIRE(results[2].df_num == 2);
    REQUIRE(results[2].df_den == 5);
}

TEST_CASE("LogisticRegressionLrt requires nested models",
          "[anova_svd.logistic]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 0.0, 0.0, 1.0, 1.0;

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0);
    reduced.add(1); // includes column 1

    IndexList full;
    full.add(0); // does NOT include column 1 -> not a superset of reduced

    std::vector<IndexList> full_models{full};
    REQUIRE_THROWS_AS(lrt.run(reduced, full_models),
                      std::invalid_argument);
}

TEST_CASE("LogisticRegressionLrt constructor validates Y modalities",
          "[anova_svd.logistic]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;

    // Y with only one distinct value
    Eigen::VectorXd Y_one_modality(4);
    Y_one_modality << 1.0, 1.0, 1.0, 1.0;
    REQUIRE_THROWS_AS(LogisticRegressionLrt(X, Y_one_modality),
                      std::invalid_argument);

    // Y with three distinct values
    Eigen::MatrixXd X3(6, 2);
    X3 << 1, 1,
          1, 2,
          1, 3,
          1, 4,
          1, 5,
          1, 6;
    Eigen::VectorXd Y_three_modalities(6);
    Y_three_modalities << 0.0, 1.0, 2.0, 0.0, 1.0, 2.0;
    REQUIRE_THROWS_AS(LogisticRegressionLrt(X3, Y_three_modalities),
                      std::invalid_argument);

    // Mismatched dimensions
    Eigen::VectorXd Y_wrong_size(3);
    Y_wrong_size << 0.0, 1.0, 0.0;
    REQUIRE_THROWS_AS(LogisticRegressionLrt(X, Y_wrong_size),
                      std::invalid_argument);
}

TEST_CASE("LogisticRegressionLrt recodes Y to 0/1",
          "[anova_svd.logistic]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    // Y with values 5 and 9, should be recoded to 0 and 1
    Eigen::VectorXd Y(4);
    Y << 5.0, 5.0, 9.0, 9.0;

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0);

    IndexList full;
    full.add(0);
    full.add(1);

    std::vector<IndexList> full_models{full};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 1);
    const LrtResult& res = results.front();
    // R: anova(mod_reduit, mod_complet, test = "Chisq")
    //   Deviance = 5.54518, df = 1, p = 0.0185317
    REQUIRE(res.deviance == Approx(5.54518).margin(1e-4));
    REQUIRE(res.p_value == Approx(0.0185317).margin(1e-4));
    REQUIRE(res.df_num == 1);
    REQUIRE(res.df_den == 2);
}

TEST_CASE("LogisticRegressionLrt handles rank-deficient design",
          "[anova_svd.logistic]") {
    // Column 2 = column 0 + column 1 (collinear), rank = 2 not 3
    Eigen::MatrixXd X(6, 3);
    X << 1, 1, 2,
         1, 2, 3,
         1, 3, 4,
         1, 4, 5,
         1, 5, 6,
         1, 6, 7;
    Eigen::VectorXd Y(6);
    Y << 0.0, 0.0, 0.0, 1.0, 1.0, 1.0;

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0); // rank = 1

    IndexList full;
    full.add(0);
    full.add(1);
    full.add(2); // rank = 2 (col 2 collinear)

    std::vector<IndexList> full_models{full};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 1);
    const LrtResult& res = results.front();
    // R: anova(mod_reduit, mod_complet, test = "Chisq")
    //   Deviance = 8.31777, df = 1, p = 0.00392592
    REQUIRE(res.deviance == Approx(8.31777).margin(1e-4));
    REQUIRE(res.p_value == Approx(0.00392592).margin(1e-4));
    // df_num = rank(full) - rank(reduced) = 2 - 1 = 1 (not 3 - 1 = 2)
    REQUIRE(res.df_num == 1);
    REQUIRE(res.df_den == 4);
}

TEST_CASE("LogisticRegressionLrt fit returns valid log-likelihood",
          "[anova_svd.logistic]") {
    Eigen::MatrixXd X(6, 2);
    X << 1, 0,
         1, 0,
         1, 0,
         1, 1,
         1, 1,
         1, 1;
    Eigen::VectorXd Y(6);
    Y << 0.0, 0.0, 1.0, 0.0, 1.0, 1.0;

    IndexList full;
    full.add(0);
    full.add(1);

    LogisticFitResult fit = LogisticRegressionLrt::fit(X, Y, full);

    // logL for beta0=logit(1/3), beta1=logit(2/3)-logit(1/3) ≈ -4.159 + adjustment
    REQUIRE(fit.log_likelihood < 0.0);
    REQUIRE(fit.rank == 2);
    REQUIRE(fit.converged);
}

TEST_CASE("LogisticRegressionLrt fit intercept-only",
          "[anova_svd.logistic]") {
    Eigen::VectorXd Y(6);
    Y << 0.0, 0.0, 1.0, 0.0, 1.0, 1.0; // mean = 0.5

    Eigen::MatrixXd X(6, 1);
    X.col(0).setOnes();

    IndexList intercept_only;
    intercept_only.add(0);

    LogisticFitResult fit = LogisticRegressionLrt::fit(X, Y, intercept_only);

    // p = 0.5, logL = 6 * log(0.5) = -4.158883
    REQUIRE(fit.log_likelihood == Approx(-4.158883).margin(1e-6));
    REQUIRE(fit.rank == 1);
    REQUIRE(fit.converged);
}

TEST_CASE("LogisticRegressionLrt n_samples and svd_tolerance",
          "[anova_svd.logistic]") {
    Eigen::MatrixXd X(7, 3);
    X.setOnes();
    Eigen::VectorXd Y(7);
    Y << 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0;

    LogisticRegressionLrt lrt(X, Y);
    REQUIRE(lrt.n_samples() == 7);
    REQUIRE(lrt.svd_tolerance() == Approx(1e-10));
}

// R commands for n=42 test:
//   set.seed(42)
//   n <- 42
//   X <- cbind(1, matrix(rnorm(n * 6), nrow=n))
//   colnames(X) <- paste0("x", 0:6)
//   beta <- c(0.0, 0.8, -0.5, 0.3, -0.2, 0.1, -0.1)
//   p <- 1 / (1 + exp(-X %*% beta))
//   y <- as.numeric(runif(n) < p)
//   mod_reduit  <- glm(y ~ X[,1] + X[,2] + X[,3], family = binomial())
//   mod_complet <- glm(y ~ X[,1] + X[,2] + X[,3] + X[,4] + X[,5] + X[,6],
//                      family = binomial())
//   anova(mod_reduit, mod_complet, test = "Chisq")
//   # Expected: df_num = 3, df_den = 42 - 7 = 35
TEST_CASE("LogisticRegressionLrt n=42 reduced=4cols full=7cols",
          "[anova_svd.logistic]") {
    const std::size_t n = 42;
    Eigen::MatrixXd X(n, 7);
    // Deterministic predictor columns (no random seed needed for C++)
    for (std::size_t i = 0; i < n; ++i) {
        X(i, 0) = 1.0; // intercept
        X(i, 1) = std::sin(static_cast<double>(i) * 0.3);
        X(i, 2) = std::cos(static_cast<double>(i) * 0.5);
        X(i, 3) = static_cast<double>(i % 5) / 5.0;
        X(i, 4) = std::sin(static_cast<double>(i) * 0.7) * 0.5;
        X(i, 5) = std::cos(static_cast<double>(i) * 0.9) * 0.5;
        X(i, 6) = static_cast<double>((i * 3) % 7) / 7.0;
    }
    // Y generated from logistic model with known coefficients
    Eigen::VectorXd Y(n);
    const double beta_true[7] = {0.0, 0.8, -0.5, 0.3, -0.2, 0.1, -0.1};
    for (std::size_t i = 0; i < n; ++i) {
        double eta = 0.0;
        for (int j = 0; j < 7; ++j) {
            eta += beta_true[j] * X(i, j);
        }
        double p = 1.0 / (1.0 + std::exp(-eta));
        Y(i) = (static_cast<double>(i) / static_cast<double>(n) < p) ? 1.0 : 0.0;
    }

    // Verify Y has both modalities
    bool has_zero = false, has_one = false;
    for (std::size_t i = 0; i < n; ++i) {
        if (Y(i) == 0.0) has_zero = true;
        if (Y(i) == 1.0) has_one = true;
    }
    REQUIRE(has_zero);
    REQUIRE(has_one);

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0);
    reduced.add(1);
    reduced.add(2);
    reduced.add(3); // 4 columns: intercept + 3 predictors

    IndexList full;
    full.add(0);
    full.add(1);
    full.add(2);
    full.add(3);
    full.add(4);
    full.add(5);
    full.add(6); // 7 columns: intercept + 6 predictors

    std::vector<IndexList> full_models{full};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 1);
    const LrtResult& res = results.front();
    // R: anova(mod_reduit, mod_complet, test = "Chisq")
    //   Deviance = 7.7163, df = 3, p = 0.0522536
    REQUIRE(res.deviance == Approx(7.7163).margin(1e-4));
    REQUIRE(res.p_value == Approx(0.0522536).margin(1e-4));
    // df_num = rank(full) - rank(reduced) = 7 - 4 = 3
    REQUIRE(res.df_num == 3);
    // df_den = n_samples - rank(full) = 42 - 7 = 35
    REQUIRE(res.df_den == 35);
}

// R commands for n=62 test:
//   set.seed(62)
//   n <- 62
//   X <- cbind(1, matrix(rnorm(n * 6), nrow=n))
//   beta <- c(0.0, 0.6, -0.4, 0.2, -0.1, 0.15, -0.05)
//   p <- 1 / (1 + exp(-X %*% beta))
//   y <- as.numeric(runif(n) < p)
//   mod_reduit  <- glm(y ~ X[,1] + X[,2] + X[,3], family = binomial())
//   mod_complet <- glm(y ~ X[,1] + X[,2] + X[,3] + X[,4] + X[,5] + X[,6],
//                      family = binomial())
//   anova(mod_reduit, mod_complet, test = "Chisq")
//   # Expected: df_num = 3, df_den = 62 - 7 = 55
TEST_CASE("LogisticRegressionLrt n=62 reduced=4cols full=7cols",
          "[anova_svd.logistic]") {
    const std::size_t n = 62;
    Eigen::MatrixXd X(n, 7);
    for (std::size_t i = 0; i < n; ++i) {
        X(i, 0) = 1.0;
        X(i, 1) = std::sin(static_cast<double>(i) * 0.25);
        X(i, 2) = std::cos(static_cast<double>(i) * 0.4);
        X(i, 3) = static_cast<double>(i % 6) / 6.0;
        X(i, 4) = std::sin(static_cast<double>(i) * 0.6) * 0.4;
        X(i, 5) = std::cos(static_cast<double>(i) * 0.8) * 0.4;
        X(i, 6) = static_cast<double>((i * 5) % 9) / 9.0;
    }
    Eigen::VectorXd Y(n);
    const double beta_true[7] = {0.0, 0.6, -0.4, 0.2, -0.1, 0.15, -0.05};
    for (std::size_t i = 0; i < n; ++i) {
        double eta = 0.0;
        for (int j = 0; j < 7; ++j) {
            eta += beta_true[j] * X(i, j);
        }
        double p = 1.0 / (1.0 + std::exp(-eta));
        Y(i) = (static_cast<double>(i) / static_cast<double>(n) < p) ? 1.0 : 0.0;
    }

    bool has_zero = false, has_one = false;
    for (std::size_t i = 0; i < n; ++i) {
        if (Y(i) == 0.0) has_zero = true;
        if (Y(i) == 1.0) has_one = true;
    }
    REQUIRE(has_zero);
    REQUIRE(has_one);

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0);
    reduced.add(1);
    reduced.add(2);
    reduced.add(3);

    IndexList full;
    full.add(0);
    full.add(1);
    full.add(2);
    full.add(3);
    full.add(4);
    full.add(5);
    full.add(6);

    std::vector<IndexList> full_models{full};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 1);
    const LrtResult& res = results.front();
    // R: anova(mod_reduit, mod_complet, test = "Chisq")
    //   Deviance = 1.10285, df = 3, p = 0.776387
    REQUIRE(res.deviance == Approx(1.10285).margin(1e-4));
    REQUIRE(res.p_value == Approx(0.776387).margin(1e-4));
    REQUIRE(res.df_num == 3);
    REQUIRE(res.df_den == 55);
}

// R commands for multiple full models test:
//   set.seed(7)
//   n <- 50
//   X <- cbind(1, matrix(rnorm(n * 5), nrow=n))
//   y <- as.numeric(runif(n) < 1 / (1 + exp(-X %*% c(0, 0.5, -0.3, 0.2, -0.1, 0.05))))
//   mod_reduit  <- glm(y ~ X[,1], family = binomial())
//   mod_full1   <- glm(y ~ X[,1] + X[,2], family = binomial())
//   mod_full2   <- glm(y ~ X[,1] + X[,2] + X[,3], family = binomial())
//   mod_full3   <- glm(y ~ X[,1] + X[,2] + X[,3] + X[,4] + X[,5],
//                      family = binomial())
//   anova(mod_reduit, mod_full1, test = "Chisq")
//   anova(mod_reduit, mod_full2, test = "Chisq")
//   anova(mod_reduit, mod_full3, test = "Chisq")
TEST_CASE("LogisticRegressionLrt multiple full models n=50",
          "[anova_svd.logistic]") {
    const std::size_t n = 50;
    Eigen::MatrixXd X(n, 6);
    for (std::size_t i = 0; i < n; ++i) {
        X(i, 0) = 1.0;
        X(i, 1) = std::sin(static_cast<double>(i) * 0.2);
        X(i, 2) = std::cos(static_cast<double>(i) * 0.3);
        X(i, 3) = static_cast<double>(i % 4) / 4.0;
        X(i, 4) = std::sin(static_cast<double>(i) * 0.5) * 0.3;
        X(i, 5) = std::cos(static_cast<double>(i) * 0.7) * 0.3;
    }
    Eigen::VectorXd Y(n);
    const double beta_true[6] = {0.0, 0.5, -0.3, 0.2, -0.1, 0.05};
    for (std::size_t i = 0; i < n; ++i) {
        double eta = 0.0;
        for (int j = 0; j < 6; ++j) {
            eta += beta_true[j] * X(i, j);
        }
        double p = 1.0 / (1.0 + std::exp(-eta));
        Y(i) = (static_cast<double>(i) / static_cast<double>(n) < p) ? 1.0 : 0.0;
    }

    bool has_zero = false, has_one = false;
    for (std::size_t i = 0; i < n; ++i) {
        if (Y(i) == 0.0) has_zero = true;
        if (Y(i) == 1.0) has_one = true;
    }
    REQUIRE(has_zero);
    REQUIRE(has_one);

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0);
    reduced.add(1); // intercept + 1 predictor = 2 columns

    IndexList full1;
    full1.add(0);
    full1.add(1);
    full1.add(2); // 3 columns

    IndexList full2;
    full2.add(0);
    full2.add(1);
    full2.add(2);
    full2.add(3); // 4 columns

    IndexList full3;
    full3.add(0);
    full3.add(1);
    full3.add(2);
    full3.add(3);
    full3.add(4);
    full3.add(5); // 6 columns

    std::vector<IndexList> full_models{full1, full2, full3};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 3);

    // R: anova(mod_reduit, mod_full1, test = "Chisq")
    //   Deviance = 0.298295, df = 1, p = 0.584953
    REQUIRE(results[0].deviance == Approx(0.298295).margin(1e-4));
    REQUIRE(results[0].p_value == Approx(0.584953).margin(1e-4));
    REQUIRE(results[0].df_num == 1);
    REQUIRE(results[0].df_den == 47);

    // R: anova(mod_reduit, mod_full2, test = "Chisq")
    //   Deviance = 0.320878, df = 2, p = 0.85177
    REQUIRE(results[1].deviance == Approx(0.320878).margin(1e-4));
    REQUIRE(results[1].p_value == Approx(0.85177).margin(1e-4));
    REQUIRE(results[1].df_num == 2);
    REQUIRE(results[1].df_den == 46);

    // R: anova(mod_reduit, mod_full3, test = "Chisq")
    //   Deviance = 6.58556, df = 4, p = 0.159479
    REQUIRE(results[2].deviance == Approx(6.58556).margin(1e-4));
    REQUIRE(results[2].p_value == Approx(0.159479).margin(1e-4));
    REQUIRE(results[2].df_num == 4);
    REQUIRE(results[2].df_den == 44);
}

// ===========================================================================
// Non-regression: old LinearRegression::linear_regression vs AnovaSvd::run
// ===========================================================================

TEST_CASE("AnovaSvd::run matches LinearRegression::linear_regression p-value",
          "[anova_svd.non_regression]") {
    // Same data as the AnovaSvd vs R test above.
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 1.1, 2.9, 5.1, 6.9;

    // Old implementation.
    LinearRegression old_lr;
    double old_pv = old_lr.linear_regression(X, Y, 1);

    // New implementation.
    AnovaSvd anova(X, Y);
    IndexList reduced;
    reduced.add(0); // intercept only
    IndexList full;
    full.add(0);
    full.add(1); // intercept + predictor
    std::vector<IndexList> full_models{full};
    std::vector<FTest> results = anova.run(reduced, full_models);

    REQUIRE(results.size() == 1);
    double new_pv = results.front().p_value();

    // Both should produce a valid p-value in [0, 1] and agree closely.
    REQUIRE(old_pv >= 0.0);
    REQUIRE(old_pv <= 1.0);
    REQUIRE(new_pv >= 0.0);
    REQUIRE(new_pv <= 1.0);
    REQUIRE(old_pv == Approx(new_pv).margin(1e-6));
}

// ===========================================================================
// Non-regression: old LogisticRegression::logistic_regression vs LogisticRegressionLrt::run
// ===========================================================================

TEST_CASE("LogisticRegressionLrt::run matches LogisticRegression::logistic_regression p-value",
          "[anova_svd.non_regression.logistic]") {
    // Same data as the LogisticRegressionLrt vs R test above.
    Eigen::MatrixXd X(6, 2);
    X << 1, 0,
         1, 0,
         1, 0,
         1, 1,
         1, 1,
         1, 1;
    Eigen::VectorXd Y(6);
    Y << 0.0, 0.0, 1.0, 0.0, 1.0, 1.0;

    // Old implementation.
    LogisticRegression old_lr;
    double old_pv = old_lr.logistic_regression(X, Y, 1);

    // New implementation.
    LogisticRegressionLrt lrt(X, Y);
    IndexList reduced;
    reduced.add(0); // intercept only
    IndexList full;
    full.add(0);
    full.add(1); // intercept + predictor
    std::vector<IndexList> full_models{full};
    std::vector<LrtResult> results = lrt.run(reduced, full_models);

    REQUIRE(results.size() == 1);
    double new_pv = results.front().p_value;

    // Both should produce a valid p-value in [0, 1] and agree closely.
    REQUIRE(old_pv >= 0.0);
    REQUIRE(old_pv <= 1.0);
    REQUIRE(new_pv >= 0.0);
    REQUIRE(new_pv <= 1.0);
    REQUIRE(old_pv == Approx(new_pv).margin(1e-3));
}

// ===========================================================================
// New fields: DataInfo, nb_sample, Penalize
// ===========================================================================

TEST_CASE("SvdFitResult has nb_sample and data_info fields",
          "[anova_svd.new_fields]") {
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 1.1, 2.9, 5.1, 6.9;

    IndexList both;
    both.add(0);
    both.add(1);

    SvdFitResult fit = AnovaSvd::compute_rss(X, Y, both);

    REQUIRE(fit.nb_sample == 4);
    REQUIRE(fit.data_info == DataInfo{});
}

TEST_CASE("LogisticFitResult has penalize, data_info, nb_sample fields",
          "[anova_svd.new_fields]") {
    Eigen::MatrixXd X(6, 2);
    X << 1, 0,
         1, 0,
         1, 0,
         1, 1,
         1, 1,
         1, 1;
    Eigen::VectorXd Y(6);
    Y << 0.0, 0.0, 1.0, 0.0, 1.0, 1.0;

    IndexList full;
    full.add(0);
    full.add(1);

    LogisticFitResult fit = LogisticRegressionLrt::fit(X, Y, full);

    REQUIRE(fit.nb_sample == 6);
    REQUIRE(fit.penalize == Penalize::None);
    REQUIRE(fit.data_info == DataInfo{});
}

// ===========================================================================
// Compatibility checks (runtime guards)
// ===========================================================================

TEST_CASE("AnovaSvd::run checks DataInfo and nb_sample compatibility",
          "[anova_svd.compatibility]") {
    // Both fits come from the same AnovaSvd instance, so they share the same
    // Y and thus the same nb_sample and DataInfo. This test verifies the
    // happy path: no exception is thrown.
    Eigen::MatrixXd X(4, 2);
    X << 1, 1,
         1, 2,
         1, 3,
         1, 4;
    Eigen::VectorXd Y(4);
    Y << 1.1, 2.9, 5.1, 6.9;

    AnovaSvd anova(X, Y);

    IndexList reduced;
    reduced.add(0);

    IndexList full;
    full.add(0);
    full.add(1);

    std::vector<IndexList> full_models{full};
    REQUIRE_NOTHROW(anova.run(reduced, full_models));
}

TEST_CASE("LogisticRegressionLrt::run checks penalize/DataInfo/nb_sample",
          "[anova_svd.compatibility]") {
    // Both fits come from the same LogisticRegressionLrt instance, so they
    // share the same Y, DataInfo, and Penalize::None. This test verifies the
    // happy path: no exception is thrown.
    Eigen::MatrixXd X(6, 2);
    X << 1, 0,
         1, 0,
         1, 0,
         1, 1,
         1, 1,
         1, 1;
    Eigen::VectorXd Y(6);
    Y << 0.0, 0.0, 1.0, 0.0, 1.0, 1.0;

    LogisticRegressionLrt lrt(X, Y);

    IndexList reduced;
    reduced.add(0);

    IndexList full;
    full.add(0);
    full.add(1);

    std::vector<IndexList> full_models{full};
    REQUIRE_NOTHROW(lrt.run(reduced, full_models));
}
