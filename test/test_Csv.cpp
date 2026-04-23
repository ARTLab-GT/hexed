#include <catch2/catch_all.hpp>
#include <hexed/Csv.hpp>
#include <hexed/read_csv.hpp>
#include <hexed/Mpi.hpp>

TEST_CASE("Csv") {
  hexed::Array<double> test_data({2, 4});
  test_data = {
    0.1, 0.2, 0.3, 0.4,
    4., 5, 6., 7.,
  };
  hexed::Array<double> full_test({7, 2});
  full_test = {
    0.001, 0.002, // pos0
    .01, .02, // pos1
    .1, .2, // pos2
    1., 2., // a
    3., 4., // b
    5., 6., // c
    7., 8., // d
  };
  hexed::Array<double> transposed({2, 7});
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 7; ++j) {
      transposed(i)[j] = full_test(j)[i];
    }
  }
  SECTION("write") {
    {
      hexed::Csv csv(hexed::str_cat("test_csv0_rank", hexed::world_rank()), {"a", "b", "c", "d"});
      csv.write(test_data);
    }
    auto read_back = hexed::read_csv(hexed::str_cat("test_csv0_rank", hexed::world_rank(), ".csv"));
    REQUIRE_THAT(read_back.shape(), Catch::Matchers::RangeEquals(test_data.shape()));
    REQUIRE_THAT(read_back, Catch::Matchers::RangeEquals(test_data, hexed::math::Approx_equal()));
  }
  SECTION("write_block") {
    {
      hexed::Csv csv(hexed::str_cat("test_csv1_rank", hexed::world_rank()), {"x", "y", "z", "a", "b", "c", "d"});
      csv.write_block(full_test(0, 3), full_test(3, 7));
    }
    auto read_back = hexed::read_csv(hexed::str_cat("test_csv1_rank", hexed::world_rank(), ".csv"));
    REQUIRE_THAT(read_back.shape(), Catch::Matchers::RangeEquals(transposed.shape()));
    REQUIRE_THAT(read_back, Catch::Matchers::RangeEquals(transposed, hexed::math::Approx_equal()));
  }
  SECTION("write_unstruct") {
    {
      hexed::Csv csv(hexed::str_cat("test_csv2_rank", hexed::world_rank()), {"x", "y", "z", "a", "b", "c", "d"});
      hexed::Array<hexed::Int> elements({3, 3});
      elements = {
        0, 1, 0,
        1, 0, 0,
        0, 0, 0,
      };
      csv.write_unstruct(elements, full_test(0, 3), full_test(3, 7));
    }
    auto read_back = hexed::read_csv(hexed::str_cat("test_csv2_rank", hexed::world_rank(), ".csv"));
    REQUIRE_THAT(read_back.shape(), Catch::Matchers::RangeEquals(transposed.shape()));
    REQUIRE_THAT(read_back, Catch::Matchers::RangeEquals(transposed, hexed::math::Approx_equal()));
  }
}
