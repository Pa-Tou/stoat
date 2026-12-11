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

#include "stat_utils.hpp"

#include <algorithm>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/fisher_f.hpp>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace stoat {

void IndexList::add(std::size_t index) {
    indices_.insert(index);
}

void IndexList::add(const std::vector<std::size_t>& indices) {
    indices_.insert(indices.begin(), indices.end());
}

void IndexList::add(const IndexList& other) {
    indices_.insert(other.begin(), other.end());
}

void IndexList::remove(std::size_t index) {
    indices_.erase(index);
}

void IndexList::remove(const std::vector<std::size_t>& indices) {
    for (const std::size_t index : indices) {
        remove(index);
    }
}

void IndexList::remove(const IndexList& other) {
    for (const std::size_t index : other) {
        remove(index);
    }
}

bool IndexList::contains(std::size_t index) const {
    return indices_.find(index) != indices_.end();
}

bool IndexList::contains(const std::vector<std::size_t>& indices) const {
    for (const std::size_t index : indices) {
        if (!contains(index)) {
            return false;
        }
    }
    return true;
}

bool IndexList::contains(const IndexList& other) const {
    for (const std::size_t index : other) {
        if (!contains(index)) {
            return false;
        }
    }
    return true;
}

std::size_t IndexList::size() const noexcept {
    return indices_.size();
}

bool IndexList::empty() const noexcept {
    return indices_.empty();
}

void IndexList::clear() noexcept {
    indices_.clear();
}

std::vector<std::size_t> IndexList::get_all() const {
    return std::vector<std::size_t>(indices_.begin(), indices_.end());
}

IndexList::const_iterator IndexList::begin() const noexcept {
    return indices_.begin();
}

IndexList::const_iterator IndexList::end() const noexcept {
    return indices_.end();
}

std::string IndexList::toStr() const {
    const std::vector<std::size_t> indices = get_all();
    if (indices.empty()) {
        return "";
    }

    std::ostringstream output;
    std::size_t range_start = indices.front();
    std::size_t range_end = range_start;

    const auto append_range = [&output](std::size_t start, std::size_t end) {
        if (output.tellp() > 0) {
            output << ',';
        }
        output << start;
        if (end != start) {
            output << '-' << end;
        }
    };

    for (std::size_t position = 1; position < indices.size(); ++position) {
        const std::size_t index = indices[position];
        if (range_end != std::numeric_limits<std::size_t>::max()
            && index == range_end + 1) {
            range_end = index;
        } else {
            append_range(range_start, range_end);
            range_start = index;
            range_end = index;
        }
    }
    append_range(range_start, range_end);
    return output.str();
}

void IndexList::fromStr(const std::string& str) {
    std::string normalized = str;
    std::replace(normalized.begin(), normalized.end(), ',', ' ');
    std::istringstream input(normalized);

    std::set<std::size_t> parsed_indices;
    std::string token;

    const auto parse_index = [](const std::string& value) {
        if (value.empty() || value.front() == '-' || value.front() == '+') {
            throw std::invalid_argument("Invalid index: " + value);
        }

        try {
            std::size_t parsed_characters = 0;
            const unsigned long long parsed =
                std::stoull(value, &parsed_characters);
            if (parsed_characters != value.size()
                || parsed > std::numeric_limits<std::size_t>::max()) {
                throw std::invalid_argument("Invalid index: " + value);
            }
            return static_cast<std::size_t>(parsed);
        } catch (const std::exception&) {
            throw std::invalid_argument("Invalid index: " + value);
        }
    };

    while (input >> token) {
        const std::size_t separator = token.find('-');
        if (separator == std::string::npos) {
            parsed_indices.insert(parse_index(token));
            continue;
        }

        if (separator == 0 || separator == token.size() - 1
            || token.find('-', separator + 1) != std::string::npos) {
            throw std::invalid_argument("Invalid index range: " + token);
        }

        const std::size_t range_start =
            parse_index(token.substr(0, separator));
        const std::size_t range_end =
            parse_index(token.substr(separator + 1));
        if (range_start > range_end) {
            throw std::invalid_argument("Invalid index range: " + token);
        }

        for (std::size_t index = range_start;; ++index) {
            parsed_indices.insert(index);
            if (index == range_end) {
                break;
            }
        }
    }

    indices_.swap(parsed_indices);
}

// ------------------------ F-Test (ANOVA) implementation ------------------------

namespace detail {

FTest::FTest(double sse_full, double sse_reduced, size_t df_num, size_t df_den) {
    // Guard against degenerate inputs: no test can be performed.
    if (df_num == 0 || df_den == 0 || sse_full <= 0.0) {
        f_value_ = 0.0;
        p_value_ = 1.0;
        return;
    }

    // F = [(SSE_reduced - SSE_full) / df_num] / [SSE_full / df_den]
    const double numerator = (sse_reduced - sse_full) / static_cast<double>(df_num);
    const double denominator = sse_full / static_cast<double>(df_den);

    if (denominator <= 0.0) {
        f_value_ = 0.0;
        p_value_ = 1.0;
        return;
    }

    f_value_ = numerator / denominator;
    if (f_value_ < 0.0) {
        // Numerical noise; treat a slightly negative F as zero.
        f_value_ = 0.0;
    }

    // P-value = P(F_{df_num, df_den} >= f_value)
    boost::math::fisher_f_distribution<double> dist(
        static_cast<double>(df_num), static_cast<double>(df_den));
    p_value_ = boost::math::cdf(boost::math::complement(dist, f_value_));
}

double FTest::f_value() const {
    return f_value_;
}

double FTest::p_value() const {
    return p_value_;
}

// ------------------------ Likelihood-ratio test implementation ------------------------

LikelihoodRatioTest::LikelihoodRatioTest(double logLik_full,
                                          double logLik_reduced,
                                          size_t df) {
    // Guard against degenerate inputs: no test can be performed.
    if (df == 0) {
        statistic_ = 0.0;
        p_value_ = 1.0;
        return;
    }

    // LR = 2 * (logLik_full - logLik_reduced)
    statistic_ = 2.0 * (logLik_full - logLik_reduced);
    if (statistic_ < 0.0) {
        // Numerical noise; treat a slightly negative LR as zero.
        statistic_ = 0.0;
    }

    if (!std::isfinite(statistic_)) {
        statistic_ = 0.0;
        p_value_ = 1.0;
        return;
    }

    // P-value = P(Chi2_df >= LR)
    boost::math::chi_squared_distribution<double> dist(
        static_cast<double>(df));
    p_value_ = boost::math::cdf(boost::math::complement(dist, statistic_));
}

double LikelihoodRatioTest::statistic() const {
    return statistic_;
}

double LikelihoodRatioTest::p_value() const {
    return p_value_;
}

} // namespace detail

} // namespace stoat
