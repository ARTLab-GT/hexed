#include <catch2/catch_all.hpp>
#include <hexed/Csv.hpp>
#include <hexed/read_csv.hpp>

TEST_CASE("Csv") {
  hexed::Array<double> test_data({2, 4});
  test_data = {
    0.1, 0.2, 0.3, 0.4,
    4., 5, 6., 7.,
  };
  hexed::Array<double> test_pos({2, 3});
  test_pos = {
    .001, .002, .003,
    .01, .02, .03,
  };
  hexed::Array<double> full_test({2, 7});
  for (int row = 0; row < 2; ++row) {
    full_test(row)(0, 3) = test_pos(row);
    full_test(row)(3, hexed::end) = test_data(row);
  }
  SECTION("write") {
    {
      hexed::Csv csv("test_csv0", {"a", "b", "c", "d"});
      csv.write(test_data);
    }
    auto read_back = hexed::read_csv("test_csv0.csv");
    REQUIRE_THAT(read_back.shape(), Catch::Matchers::RangeEquals(test_data.shape()));
    REQUIRE_THAT(read_back, Catch::Matchers::RangeEquals(test_data, hexed::math::Approx_equal()));
  }
  SECTION("write_block") {
    {
      hexed::Csv csv("test_csv1", {"x", "y", "z", "a", "b", "c", "d"});
      csv.write_block(test_pos, test_data);
    }
    auto read_back = hexed::read_csv("test_csv1.csv");
    REQUIRE_THAT(read_back.shape(), Catch::Matchers::RangeEquals(full_test.shape()));
    REQUIRE_THAT(read_back, Catch::Matchers::RangeEquals(full_test, hexed::math::Approx_equal()));
  }
  SECTION("write_unstruct") {
    {
      hexed::Csv csv("test_csv2", {"x", "y", "z", "a", "b", "c", "d"});
      hexed::Array<hexed::Int> elements({3, 3});
      elements = {
        0, 1, 0,
        1, 0, 0,
        0, 0, 0,
      };
      csv.write_unstruct(elements, test_pos, test_data);
    }
    auto read_back = hexed::read_csv("test_csv2.csv");
    REQUIRE_THAT(read_back.shape(), Catch::Matchers::RangeEquals(full_test.shape()));
    REQUIRE_THAT(read_back, Catch::Matchers::RangeEquals(full_test, hexed::math::Approx_equal()));
  }
}
