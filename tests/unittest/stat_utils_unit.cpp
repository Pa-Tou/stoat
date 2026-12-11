#include <catch.hpp>

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "../../src/stat_utils.hpp"

using stoat::DataInfo;
using stoat::DataInfoMismatch;
using stoat::IndexList;
using stoat::NbSampleMismatch;
using stoat::Penalize;
using stoat::PenalizeMismatch;
using stoat::detail::FTest;
using stoat::detail::LikelihoodRatioTest;

TEST_CASE("IndexList is empty by default", "[stat_utils.index_list]") {
    IndexList indices;

    REQUIRE(indices.empty());
    REQUIRE(indices.size() == 0);
    REQUIRE(indices.get_all().empty());
}

TEST_CASE("IndexList adds a single index without duplicates",
          "[stat_utils.index_list]") {
    IndexList indices;
    indices.add(4);
    indices.add(4);

    REQUIRE(indices.size() == 1);
    REQUIRE(indices.contains(4));
    REQUIRE(!indices.contains(5));
    REQUIRE(indices.get_all() == std::vector<std::size_t>{4});
}

TEST_CASE("IndexList adds several indices at once",
          "[stat_utils.index_list]") {
    IndexList indices;
    indices.add({1, 4, 8, 1});

    REQUIRE(indices.size() == 3);
    REQUIRE(indices.contains(1));
    REQUIRE(indices.contains(4));
    REQUIRE(indices.contains(8));
    REQUIRE(!indices.contains(2));
    REQUIRE(indices.get_all() == std::vector<std::size_t>{1, 4, 8});
}

TEST_CASE("IndexList can add another IndexList",
          "[stat_utils.index_list]") {
    IndexList indices;
    indices.add({1, 2});

    IndexList more;
    more.add({2, 3});
    indices.add(more);

    REQUIRE(indices.size() == 3);
    REQUIRE(indices.get_all() == std::vector<std::size_t>{1, 2, 3});
}

TEST_CASE("IndexList removes indices without errors when absent",
          "[stat_utils.index_list]") {
    IndexList indices;
    indices.add({1, 4, 8});

    indices.remove(42);
    indices.remove({4, 42});

    REQUIRE(indices.size() == 2);
    REQUIRE(indices.get_all() == std::vector<std::size_t>{1, 8});

    IndexList to_remove;
    to_remove.add(1);
    indices.remove(to_remove);

    REQUIRE(indices.size() == 1);
    REQUIRE(indices.get_all() == std::vector<std::size_t>{8});

    indices.remove(8);
    REQUIRE(indices.empty());
}

TEST_CASE("IndexList tests membership and inclusion",
          "[stat_utils.index_list]") {
    IndexList indices;
    indices.add({1, 2, 3});

    REQUIRE(indices.contains(1));
    REQUIRE(indices.contains(2));
    REQUIRE(indices.contains(3));
    REQUIRE(!indices.contains(0));
    REQUIRE(!indices.contains(4));

    REQUIRE(indices.contains({1, 3}));
    REQUIRE(indices.contains(std::vector<std::size_t>{}));
    REQUIRE(!indices.contains({1, 4}));

    IndexList subset;
    subset.add(2);
    subset.add(3);
    REQUIRE(indices.contains(subset));

    IndexList not_subset;
    not_subset.add(2);
    not_subset.add(4);
    REQUIRE(!indices.contains(not_subset));
}

TEST_CASE("IndexList clears its contents", "[stat_utils.index_list]") {
    IndexList indices;
    indices.add({1, 2, 3});

    indices.clear();

    REQUIRE(indices.empty());
    REQUIRE(indices.size() == 0);
    REQUIRE(indices.get_all().empty());
}

TEST_CASE("IndexList returns indices sorted", "[stat_utils.index_list]") {
    IndexList indices;
    indices.add({8, 3, 4, 5, 1, 10, 11});

    REQUIRE(indices.get_all() ==
            std::vector<std::size_t>{1, 3, 4, 5, 8, 10, 11});

    std::vector<std::size_t> iterated(indices.begin(), indices.end());
    REQUIRE(iterated == std::vector<std::size_t>{1, 3, 4, 5, 8, 10, 11});
}

TEST_CASE("IndexList serializes consecutive indices as ranges",
          "[stat_utils.index_list]") {
    IndexList indices;
    REQUIRE(indices.toStr().empty());

    indices.add({8, 3, 4, 5, 1, 10, 11});
    REQUIRE(indices.toStr() == "1,3-5,8,10-11");

    IndexList single;
    single.add(7);
    REQUIRE(single.toStr() == "7");

    IndexList maximal;
    maximal.add({std::numeric_limits<std::size_t>::max() - 1,
                 std::numeric_limits<std::size_t>::max()});
    REQUIRE(maximal.toStr() ==
            std::to_string(std::numeric_limits<std::size_t>::max() - 1) +
                "-" + std::to_string(std::numeric_limits<std::size_t>::max()));
}

TEST_CASE("IndexList deserializes unordered and repeated indices and ranges",
          "[stat_utils.index_list]") {
    IndexList indices;
    indices.fromStr("8,3-5,1,4,10-11 8");
    REQUIRE(indices.get_all() ==
            std::vector<std::size_t>{1, 3, 4, 5, 8, 10, 11});
    REQUIRE(indices.toStr() == "1,3-5,8,10-11");

    indices.fromStr("  ");
    REQUIRE(indices.empty());

    indices.fromStr("5-5,5");
    REQUIRE(indices.get_all() == std::vector<std::size_t>{5});
}

TEST_CASE("IndexList rejects malformed serializations without changing contents",
          "[stat_utils.index_list]") {
    IndexList indices;
    indices.add({1, 2});

    REQUIRE_THROWS_AS(indices.fromStr("1,x,3"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("4-2"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("1-2-3"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("-1"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("+1"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("1-2a"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("1-"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("-2"), std::invalid_argument);
    REQUIRE_THROWS_AS(indices.fromStr("99999999999999999999999"),
                      std::invalid_argument);

    REQUIRE(indices.get_all() == std::vector<std::size_t>{1, 2});
}

TEST_CASE("IndexList round-trips through serialization",
          "[stat_utils.index_list]") {
    IndexList original;
    original.add({100, 1, 2, 3, 50, 51, 52, 7});

    IndexList parsed;
    parsed.fromStr(original.toStr());

    REQUIRE(parsed.get_all() == original.get_all());
}

// R command used to generate each expected value below:
//   rss1 <- <sse_reduced>; df1 <- <df_den + df_num>; rss2 <- <sse_full>;
//   df2 <- <df_den>; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2);
//   pf(f_val, df1 - df2, df2, lower.tail = FALSE)
TEST_CASE("FTest matches R pf() on 20 random cases",
          "[stat_utils.f_test]") {
    struct Case {
        double sse_full;
        double sse_reduced;
        size_t df_num;
        size_t df_den;
        double f_expected;
        double p_expected;
        const char* r_command;
    };

    const Case cases[] = {
        {1314.91, 1337.17, 5, 20, 0.0677156611, 0.996355165126051,
         "rss1 <- 1337.17; df1 <- 25; rss2 <- 1314.91; df2 <- 20; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {524.10, 894.97, 9, 10, 0.7862579236, 0.635986049894590,
         "rss1 <- 894.97; df1 <- 19; rss2 <- 524.10; df2 <- 10; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1221.94, 1247.51, 2, 18, 0.1883316693, 0.829951308456509,
         "rss1 <- 1247.51; df1 <- 20; rss2 <- 1221.94; df2 <- 18; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {542.06, 847.05, 9, 17, 1.0627831277, 0.435207760835115,
         "rss1 <- 847.05; df1 <- 26; rss2 <- 542.06; df2 <- 17; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1460.44, 1814.09, 7, 19, 0.6572725637, 0.704598208511201,
         "rss1 <- 1814.09; df1 <- 26; rss2 <- 1460.44; df2 <- 19; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {953.50, 1099.81, 1, 15, 2.3016780283, 0.150024981494287,
         "rss1 <- 1099.81; df1 <- 16; rss2 <- 953.50; df2 <- 15; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1426.46, 1603.18, 3, 18, 0.7433226308, 0.540110214036547,
         "rss1 <- 1603.18; df1 <- 21; rss2 <- 1426.46; df2 <- 18; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1918.70, 2093.63, 2, 29, 1.3219810288, 0.282197765442090,
         "rss1 <- 2093.63; df1 <- 31; rss2 <- 1918.70; df2 <- 29; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {283.76, 709.03, 10, 21, 3.1472617705, 0.012881564193474,
         "rss1 <- 709.03; df1 <- 31; rss2 <- 283.76; df2 <- 21; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1633.54, 2001.11, 9, 12, 0.3000191812, 0.960575023179188,
         "rss1 <- 2001.11; df1 <- 21; rss2 <- 1633.54; df2 <- 12; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1948.92, 2144.40, 9, 23, 0.2563265809, 0.980376718233131,
         "rss1 <- 2144.40; df1 <- 32; rss2 <- 1948.92; df2 <- 23; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1675.87, 1988.94, 6, 41, 1.2765379574, 0.289313217566340,
         "rss1 <- 1988.94; df1 <- 47; rss2 <- 1675.87; df2 <- 41; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {465.35, 509.43, 4, 23, 0.5446653057, 0.704617771656416,
         "rss1 <- 509.43; df1 <- 27; rss2 <- 465.35; df2 <- 23; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1971.92, 2401.03, 2, 29, 3.1553485943, 0.057561185230581,
         "rss1 <- 2401.03; df1 <- 31; rss2 <- 1971.92; df2 <- 29; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {628.15, 949.64, 6, 15, 1.2795112632, 0.324073683357371,
         "rss1 <- 949.64; df1 <- 21; rss2 <- 628.15; df2 <- 15; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {803.34, 916.00, 5, 49, 1.3743471009, 0.250212375448684,
         "rss1 <- 916.00; df1 <- 54; rss2 <- 803.34; df2 <- 49; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1879.64, 2207.18, 10, 45, 0.7841554766, 0.643544807578366,
         "rss1 <- 2207.18; df1 <- 55; rss2 <- 1879.64; df2 <- 45; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {425.16, 792.43, 3, 34, 9.7901809515, 0.000084432185480,
         "rss1 <- 792.43; df1 <- 37; rss2 <- 425.16; df2 <- 34; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {820.97, 1315.84, 9, 19, 1.2725502218, 0.312907523285420,
         "rss1 <- 1315.84; df1 <- 28; rss2 <- 820.97; df2 <- 19; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
        {1400.77, 1823.77, 1, 19, 5.7375586285, 0.027067156125997,
         "rss1 <- 1823.77; df1 <- 20; rss2 <- 1400.77; df2 <- 19; f_val <- ((rss1 - rss2) / (df1 - df2)) / (rss2 / df2); pf(f_val, df1 - df2, df2, lower.tail = FALSE)"},
    };

    for (const auto& c : cases) {
        INFO("R: " << c.r_command);
        INFO("sse_full=" << c.sse_full << ", sse_reduced=" << c.sse_reduced
             << ", df_num=" << c.df_num << ", df_den=" << c.df_den);
        FTest ft(c.sse_full, c.sse_reduced, c.df_num, c.df_den);
        INFO("F=" << ft.f_value() << " (expected " << c.f_expected << ")");
        INFO("p=" << ft.p_value() << " (expected " << c.p_expected << ")");
        REQUIRE(std::abs(ft.f_value() - c.f_expected) < 1e-6);
        REQUIRE(std::abs(ft.p_value() - c.p_expected) < 1e-6);
    }
}

// R command used to generate each expected value below:
//   lr <- 2 * (ll_full - ll_reduced)
//   p_val <- pchisq(lr, df, lower.tail = FALSE)
TEST_CASE("LikelihoodRatioTest matches R pchisq() on several cases",
          "[stat_utils.lrt]") {
    struct Case {
        double ll_full;
        double ll_reduced;
        size_t df;
        double lr_expected;
        double p_expected;
        const char* r_command;
    };

    const Case cases[] = {
        {-100.5, -105.2, 1, 9.4, 0.002169854427,
         "lr <- 2 * (-100.5 - (-105.2)); pchisq(lr, 1, lower.tail = FALSE)"},
        {-50.0, -55.0, 2, 10.0, 0.006737946999,
         "lr <- 2 * (-50 - (-55)); pchisq(lr, 2, lower.tail = FALSE)"},
        {-200.3, -210.7, 3, 20.8, 0.000115839469,
         "lr <- 2 * (-200.3 - (-210.7)); pchisq(lr, 3, lower.tail = FALSE)"},
        {-10.0, -10.0, 1, 0.0, 1.0,
         "lr <- 2 * (-10 - (-10)); pchisq(lr, 1, lower.tail = FALSE)"},
        {-150.0, -160.0, 5, 20.0, 0.001249730563,
         "lr <- 2 * (-150 - (-160)); pchisq(lr, 5, lower.tail = FALSE)"},
        {-80.0, -90.0, 4, 20.0, 0.000499399227,
         "lr <- 2 * (-80 - (-90)); pchisq(lr, 4, lower.tail = FALSE)"},
        {-300.0, -300.5, 2, 1.0, 0.606530659713,
         "lr <- 2 * (-300 - (-300.5)); pchisq(lr, 2, lower.tail = FALSE)"},
    };

    for (const auto& c : cases) {
        INFO("R: " << c.r_command);
        INFO("ll_full=" << c.ll_full << ", ll_reduced=" << c.ll_reduced
             << ", df=" << c.df);
        LikelihoodRatioTest lrt(c.ll_full, c.ll_reduced, c.df);
        INFO("LR=" << lrt.statistic() << " (expected " << c.lr_expected << ")");
        INFO("p=" << lrt.p_value() << " (expected " << c.p_expected << ")");
        REQUIRE(std::abs(lrt.statistic() - c.lr_expected) < 1e-9);
        REQUIRE(std::abs(lrt.p_value() - c.p_expected) < 1e-9);
    }
}

// ===========================================================================
// Penalize enum and DataInfo struct
// ===========================================================================

TEST_CASE("Penalize enum has None and Firth values",
          "[stat_utils.penalize]") {
    REQUIRE(static_cast<int>(Penalize::None) == 0);
    REQUIRE(static_cast<int>(Penalize::Firth) == 1);
    REQUIRE(Penalize::None != Penalize::Firth);
}

TEST_CASE("DataInfo is empty and equality-comparable",
          "[stat_utils.data_info]") {
    DataInfo a;
    DataInfo b;

    REQUIRE(a == b);
    REQUIRE(!(a != b));
}

TEST_CASE("Custom exceptions derive from std::invalid_argument",
          "[stat_utils.exceptions]") {
    bool caught_data_info = false;
    bool caught_nb_sample = false;
    bool caught_penalize = false;

    // Default messages (no argument).
    try {
        throw DataInfoMismatch();
    } catch (const std::invalid_argument& e) {
        caught_data_info = true;
        REQUIRE(std::string(e.what()) == "DataInfo differs between models");
    }

    try {
        throw NbSampleMismatch();
    } catch (const std::invalid_argument& e) {
        caught_nb_sample = true;
        REQUIRE(std::string(e.what()) == "nb_sample differs between models");
    }

    try {
        throw PenalizeMismatch();
    } catch (const std::invalid_argument& e) {
        caught_penalize = true;
        REQUIRE(std::string(e.what()) == "Penalize differs between models");
    }

    REQUIRE(caught_data_info);
    REQUIRE(caught_nb_sample);
    REQUIRE(caught_penalize);

    // Supplementary message appended to the default.
    try {
        throw DataInfoMismatch("supplementary info");
    } catch (const std::invalid_argument& e) {
        REQUIRE(std::string(e.what()) ==
                "DataInfo differs between models: supplementary info");
    }

    try {
        throw NbSampleMismatch("supplementary info");
    } catch (const std::invalid_argument& e) {
        REQUIRE(std::string(e.what()) ==
                "nb_sample differs between models: supplementary info");
    }

    try {
        throw PenalizeMismatch("supplementary info");
    } catch (const std::invalid_argument& e) {
        REQUIRE(std::string(e.what()) ==
                "Penalize differs between models: supplementary info");
    }
}
