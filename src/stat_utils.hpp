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

#ifndef STAT_UTILS_HPP
#define STAT_UTILS_HPP

#include <cstddef>
#include <set>
#include <string>
#include <vector>

namespace stoat {

/// Penalization method used when fitting a logistic regression model.
enum class Penalize {
    None,   // No penalization (standard MLE)
    Firth   // Firth penalized likelihood (not yet implemented)
};

/// Metadata about the data used to fit a model.
///
/// Currently empty: reserved for future use (e.g. sample names, covariate
/// identifiers). Equality comparison is supported so that two models can be
/// checked for compatibility.
struct DataInfo {
    bool operator==(const DataInfo&) const noexcept { return true; }
    bool operator!=(const DataInfo&) const noexcept { return false; }
};

/// Base exception for model-comparison mismatches. Inherits from
/// std::invalid_argument so existing catch clauses still work.
struct ModelComparisonError : public std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};

/// Thrown when DataInfo differs between two models being compared.
///
/// The default message is "DataInfo differs between models". An optional
/// supplementary message (passed at construction) is appended after a colon.
struct DataInfoMismatch : public ModelComparisonError {
    explicit DataInfoMismatch(const std::string& msg = "")
        : ModelComparisonError("DataInfo differs between models" +
                               (msg.empty() ? "" : ": " + msg)) {}
};

/// Thrown when nb_sample differs between two models being compared.
///
/// The default message is "nb_sample differs between models". An optional
/// supplementary message (passed at construction) is appended after a colon.
struct NbSampleMismatch : public ModelComparisonError {
    explicit NbSampleMismatch(const std::string& msg = "")
        : ModelComparisonError("nb_sample differs between models" +
                               (msg.empty() ? "" : ": " + msg)) {}
};

/// Thrown when Penalize differs between two logistic fits being compared.
///
/// The default message is "Penalize differs between models". An optional
/// supplementary message (passed at construction) is appended after a colon.
struct PenalizeMismatch : public ModelComparisonError {
    explicit PenalizeMismatch(const std::string& msg = "")
        : ModelComparisonError("Penalize differs between models" +
                               (msg.empty() ? "" : ": " + msg)) {}
};

/// IndexList manages a set of std::size_t indices without duplicates.
/// Indices are stored internally in an ordered set (std::set), so iteration
/// and get_all() yield indices in ascending order.
class IndexList {
public:
    using const_iterator = std::set<std::size_t>::const_iterator;

    /// Add indices; duplicates and already-present entries are ignored.
    void add(std::size_t index);
    void add(const std::vector<std::size_t>& indices);
    void add(const IndexList& other);

    /// Remove indices; absent entries are ignored.
    void remove(std::size_t index);
    void remove(const std::vector<std::size_t>& indices);
    void remove(const IndexList& other);

    /// Membership test; for a collection, true only if every element is present.
    bool contains(std::size_t index) const;
    bool contains(const std::vector<std::size_t>& indices) const;
    bool contains(const IndexList& other) const;

    std::size_t size() const noexcept;
    bool empty() const noexcept;
    void clear() noexcept;
    std::vector<std::size_t> get_all() const;

    const_iterator begin() const noexcept;
    const_iterator end() const noexcept;

    /// Condense the output, merging consecutive indexes into ranges
    /// (for example 3 4 5 becomes "3-5"; ranges are comma-separated).
    std::string toStr() const;
    /// Read a list from a string; ranges use a-b notation. Robust to duplicates
    /// and unordered input; malformed input throws without changing the list.
    void fromStr(const std::string& str);

private:
    std::set<std::size_t> indices_;
};

// ------------------------ Internal test implementations ------------------------

// Namespace for internal statistical test implementations.
//
// FTest and LikelihoodRatioTest are intentionally isolated here so they are
// not called directly (at least not easily) from anywhere other than
// AnovaSvd::run and LogisticRegressionLrt::run respectively. The reasons:
//
//   * FTest requires compatible SvdFitResult inputs (matching DataInfo and
//     nb_sample). AnovaSvd::run performs that compatibility check before
//     constructing an FTest. Direct use would bypass the check.
//   * LikelihoodRatioTest requires compatible LogisticFitResult inputs
//     (matching Penalize, DataInfo and nb_sample). LogisticRegressionLrt::run
//     performs that compatibility check before computing the likelihood ratio.
//     Direct use would bypass the check.
//
// Both classes are implementation details of their respective public classes.
namespace detail {

// F-test comparing two nested linear models.
//
// Given the residual sum of squares of the full and reduced models and their
// degrees of freedom, computes the F-statistic:
//
//     F = ((SSE_reduced - SSE_full) / df_num) / (SSE_full / df_den)
//
// and the associated p-value from an F distribution with (df_num, df_den)
// degrees of freedom, using boost::math::fisher_f_distribution (upper tail).
//
// Results can be compared against R:
//   f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2)
//   p_val <- pf(f_val, df1 - df2, df2, lower.tail = FALSE)
class FTest {
public:
    FTest() = default;
    ~FTest() = default;

    // Build the test from the residual sums of squares and degrees of freedom.
    // sse_full   : residual sum of squares of the full model
    // sse_reduced: residual sum of squares of the reduced (null) model
    // df_num     : numerator degrees of freedom (number of tested predictors)
    // df_den     : denominator degrees of freedom (residual df of full model)
    FTest(double sse_full, double sse_reduced, size_t df_num, size_t df_den);

    double f_value() const;
    double p_value() const;

private:
    double f_value_ = 0.0;
    double p_value_ = 1.0;
};

// Likelihood-ratio test comparing two nested models.
//
// Given the maximized log-likelihoods of the full and reduced models and the
// difference in degrees of freedom, computes the likelihood-ratio statistic:
//
//     LR = 2 * (logLik_full - logLik_reduced)
//
// and the associated p-value from a chi-square distribution with df degrees of
// freedom, using boost::math::chi_squared_distribution (upper tail).
//
// Results can be compared against R:
//   lr <- 2 * (ll_full - ll_reduced)
//   p_val <- pchisq(lr, df, lower.tail = FALSE)
class LikelihoodRatioTest {
public:
    LikelihoodRatioTest() = default;
    ~LikelihoodRatioTest() = default;

    // Build the test from the maximized log-likelihoods and df difference.
    // logLik_full   : maximized log-likelihood of the full model
    // logLik_reduced: maximized log-likelihood of the reduced (null) model
    // df            : difference in number of parameters (full - reduced)
    LikelihoodRatioTest(double logLik_full,
                         double logLik_reduced,
                         size_t df);

    double statistic() const;
    double p_value() const;

private:
    double statistic_ = 0.0;
    double p_value_ = 1.0;
};

} // namespace detail

} // namespace stoat

#endif
