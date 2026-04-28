#include <fstream>
#include <catch2/catch_all.hpp>
#include <hexed/read_csv.hpp>
#include <hexed/Mpi.hpp>

TEST_CASE("read_csv") {
  if (hexed::world_rank() == 0) {
    SECTION("normal input") {
      for (std::string begin_str : {"", "a, b, c\n"}) {
        for (std::string end_str : {"\n", "", "\n\n"}) {
          std::ofstream csv("test_csv.csv");
          csv << begin_str << "0.1, 1e3,\t10\n  -.3   ,4,1.\n\n1, 2, 3\n4, 5, 6" << end_str;
          csv.close();
          auto data = hexed::read_csv("test_csv.csv");
          REQUIRE_THAT(data.shape(), Catch::Matchers::RangeEquals(std::vector<int>{4, 3}));
          std::vector<double> correct {0.1, 1e3, 10., -.3, 4., 1., 1, 2, 3, 4, 5, 6};
          REQUIRE_THAT(data, Catch::Matchers::RangeEquals(correct, hexed::math::Approx_equal()));
        }
      }
    }
    SECTION("erroneous input") {
      std::vector<std::string> bad {
        "0.0, 0.1, 0.2\nfoo, 2, 3\n",
        "0.1 0.2, 0.3\n1, 2, 3\n",
        "0.1 0.2\n1, 2\n",
        "0.1, 0.2\n1 2\n",
        "0.0, 0.1, 0.2\n1, 2\n",
        "0.0, 0.1, 0.2\n1, 2, 3, 4\n",
        "0.0, 0.1,\n1, 2,\n",
      };
      for (std::string s : bad) {
        std::ofstream csv("test_csv.csv");
        csv << s;
        csv.close();
        REQUIRE_THROWS(hexed::read_csv("test_csv.csv"));
      }
    }
    SECTION("one column") {
      std::ofstream csv("test_csv.csv");
      csv << "0.1\n0.2\n0.3";
      csv.close();
      auto data = hexed::read_csv("test_csv.csv");
      REQUIRE_THAT(data.shape(), Catch::Matchers::RangeEquals(std::vector<int>{3, 1}));
      REQUIRE_THAT(data, Catch::Matchers::RangeEquals(std::vector<double>{.1, .2, .3}, hexed::math::Approx_equal()));
    }
    SECTION("empty input") {
      for (std::string empty_table : {"", " ", "\n", "\n\n"}) {
        std::ofstream csv("test_csv.csv");
        csv << empty_table;
        csv.close();
        auto data = hexed::read_csv("test_csv.csv");
        REQUIRE_THAT(data.shape(), Catch::Matchers::RangeEquals(std::vector<int>{0, 1}));
      }
      std::ofstream csv("test_csv.csv");
      csv << "a, b, c\n";
      csv.close();
      auto data = hexed::read_csv("test_csv.csv");
      REQUIRE_THAT(data.shape(), Catch::Matchers::RangeEquals(std::vector<int>{0, 3}));
    }
  }
}
