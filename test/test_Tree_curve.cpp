#include <catch2/catch_all.hpp>
#include <hexed/Tree_curve.hpp>

TEST_CASE("Tree_curve") {
  REQUIRE_THROWS(hexed::Tree_curve(hexed::Array<double>({66, 3})));
  hexed::Array<double> nodes({65, 3});
  for (int i = 0; i < 65; ++i) nodes(i).vector() << i/64., i*i/64./64., 3.;
  hexed::Tree_curve curve(nodes(), 2);
  REQUIRE(curve.skip_levels() == 2);
  REQUIRE(curve.nodes().shape()[0] == 65);
  REQUIRE(curve.nodes().shape()[1] == 3);
  REQUIRE(curve.segments(3)[0].nodes.shape()[0] == 9);
  REQUIRE(curve.segments(3)[0].nodes.shape()[1] == 3);
  REQUIRE(curve.segments(3)[7].nodes.shape()[0] == 9);
  REQUIRE(curve.segments(3)[0].nodes(0).data() == curve.root().nodes(0).data());
  REQUIRE(curve.segments(3)[7].nodes(8).data() == curve.root().nodes(64).data());
  REQUIRE(curve.root().segments[0].segments[1].nodes(0).data() == nodes(16).data());
  for (int level = 0; level < 4; ++level) {
    for (int i_segment = 0; i_segment < hexed::math::pow(2, level); ++i_segment) {
      auto& seg = curve.segments(level)[i_segment];
      for (int i_node = 0; i_node < hexed::math::pow(2, 6 - level) + 1; ++i_node) {
        REQUIRE((seg.nodes(i_node).vector() - seg.center).norm() < seg.radius + 1e-8);
      }
    }
  }
  REQUIRE(curve.segments(3)[0].segments.size() == 0);
  // note x_2 coordinate ignored
  std::vector<double> sects = curve.intersections_2d(hexed::Mat<3>{.2, 0., 2.}, hexed::Mat<3>{.2, 1., 1.});
  REQUIRE_THAT(sects, Catch::Matchers::UnorderedRangeEquals(std::vector<double>{.04},
                                                            hexed::math::Approx_equal(1e-3)));
  sects = curve.intersections_2d(hexed::Mat<3>{.2, 0., 2.}, hexed::Mat<3>{.2, 1., 1.}, .05, 1.);
  REQUIRE(sects.empty());
  sects = curve.intersections_2d(hexed::Mat<3>{.2, 0., 2.}, hexed::Mat<3>{.2, 1., 1.}, 0., .05);
  REQUIRE_THAT(sects, Catch::Matchers::RangeEquals(std::vector<double>{.04}, hexed::math::Approx_equal(1e-3)));

  hexed::Array<double> circle_nodes({1025, 3});
  for (int i = 0; i < 1025; ++i) {
    double angle = i*2.*M_PI/1025;
    circle_nodes(i)[0] = std::cos(angle);
    circle_nodes(i)[1] = std::sin(angle);
    circle_nodes(i)[2] = 1.;
  }
  hexed::Tree_curve circle(circle_nodes.copy());
  REQUIRE(circle.arc_length()[0] == Catch::Approx(0.).margin(1e-2));
  REQUIRE(circle.arc_length()[1024] == Catch::Approx(2*M_PI).margin(1e-2));
  hexed::Mat<3> point {std::sqrt(.5) + .1, std::sqrt(.5) + .1, 1.1};
  auto n = circle.nearest_point(point, .3);
  REQUIRE(n.index >= 0);
  REQUIRE(n.distance == Catch::Approx(.1*std::sqrt(3.)).margin(1e-3));
  REQUIRE_THAT(circle.nodes()(n.index).vector(),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{std::sqrt(.5), std::sqrt(.5), 1.},
                                            hexed::math::Approx_equal(0., 2e-3)));
  REQUIRE(circle.nearest_point(point, .1).index == -1);
  // note x_2 coordinate ignored
  sects = circle.intersections_2d(hexed::Mat<3>{.5, 0., 2.}, hexed::Mat<3>{.5, 1., 1.});
  REQUIRE_THAT(sects, Catch::Matchers::UnorderedRangeEquals(std::vector<double>{-std::sqrt(.75), std::sqrt(.75)},
                                                            hexed::math::Approx_equal(1e-3)));

  hexed::Array<double> nodes2({2, 3});
  nodes2.vector() << 0., 0., 0., 1., 0., 0.;
  hexed::Tree_curve curve2(nodes2.copy(), 3);
  REQUIRE(curve2.nearest_point({-1., 0., 0.}).index == 0);
  REQUIRE(curve2.nearest_point({ 2., 0., 0.}).index == 1);

  SECTION("intersects_cube") {
    // straight diagonal line from (0, 0, .5) to (1, 1, .5)
    hexed::Array<double> line_nodes({33, 3});
    for (int i = 0; i < 33; ++i) line_nodes(i).vector() << i/32., i/32., .5;
    hexed::Tree_curve line(line_nodes.copy());
    // cube straddling the middle of the line definitely intersects
    REQUIRE(line.intersects_cube(hexed::Mat<3>{.5, .5, .5}, .2));
    // cube containing an endpoint node intersects
    REQUIRE(line.intersects_cube(hexed::Mat<3>{0., 0., .5}, .1));
    // cube far away in the plane does not intersect
    REQUIRE(!line.intersects_cube(hexed::Mat<3>{5., 5., .5}, .2));
    // cube on the correct (x, y) but wrong side of the diagonal does not intersect
    // the line passes through (.9, .9); a cube at (.1, .9) is well off the line
    REQUIRE(!line.intersects_cube(hexed::Mat<3>{.1, .9, .5}, .2));
    // the line lies in the z = .5 plane, so a cube offset in z beyond size/2 must not intersect
    REQUIRE(!line.intersects_cube(hexed::Mat<3>{.5, .5, 1.5}, .2));
    // ...but a cube whose z-extent reaches the plane does intersect
    REQUIRE(line.intersects_cube(hexed::Mat<3>{.5, .5, .59}, .2));
    // a cube whose faces the diagonal passes through (edge crosses a face plane) intersects,
    // even though no node lies inside it: line crosses x = .35 at y = .35, inside [.3, .4] in y
    REQUIRE(line.intersects_cube(hexed::Mat<3>{.35, .35, .5}, .1));
    // a single long segment (much longer than the cube) that passes through the cube intersects,
    // even though neither of its nodes is anywhere near the cube
    hexed::Array<double> long_nodes({2, 3});
    long_nodes.vector() << -10., .5, .5, 10., .5, .5;
    hexed::Tree_curve long_seg(long_nodes.copy());
    REQUIRE(long_seg.intersects_cube(hexed::Mat<3>{.5, .5, .5}, .1));
    // ...but a small cube off that long line does not intersect
    REQUIRE(!long_seg.intersects_cube(hexed::Mat<3>{.5, -.5, .5}, .1));
    // regression: a long diagonal passing exactly through the cube center grazes the perpendicular
    // faces at their boundary; this must still count as an intersection
    hexed::Array<double> diag_nodes({2, 3});
    diag_nodes.vector() << -10., -10., .5, 10., 10., .5;
    hexed::Tree_curve diag(diag_nodes.copy());
    REQUIRE(diag.intersects_cube(hexed::Mat<3>{.5, .5, .5}, .1));
  }
}
