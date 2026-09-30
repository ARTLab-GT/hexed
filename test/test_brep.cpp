#include <catch2/catch_all.hpp>
#include <hexed/brep.hpp>
#include <hexed/Stopwatch.hpp>
#include <hexed/Printer.hpp>

TEST_CASE("Line_segment") {
  hexed::Mat<3, 2> endpoints;
  endpoints << 0, 1,
               0, 1,
               1, 1;
  hexed::brep::Line_segment seg(endpoints);
  REQUIRE_THAT(seg.point(hexed::Mat<1>{.1}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{0.1, 0.1, 1.}, hexed::math::Approx_equal(0., 1e-12)));
}

TEST_CASE("Circular_arc") {
  hexed::brep::Circular_arc arc({.1, .1, .1}, 10., hexed::constants::pi/2, hexed::constants::pi);
  REQUIRE_THAT(
    arc.point(hexed::Mat<1>{.5}),
    Catch::Matchers::RangeEquals(hexed::Mat<3>{.1 - 10*std::sqrt(.5), .1 + 10*std::sqrt(.5), .1},
    hexed::math::Approx_equal())
  );
}

TEST_CASE("Plane") {
  hexed::Mat<3> origin {.1, .1, .1};
  hexed::Mat<3, 2> coords;
  coords <<
    1., 0.,
    0., 1.,
    0., 1.;
  hexed::brep::Plane plane(origin, coords);
  REQUIRE_THAT(plane.point(hexed::Mat<2>{.1, .2}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{.2, .3, .3}, hexed::math::Approx_equal()));
  hexed::Mat<2, 2> bounds;
  bounds << .4, .8,
            .4, 1.;
  plane.reparameterize(bounds);
  REQUIRE_THAT(plane.point(hexed::Mat<2>{.5, .5}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{.7, .8, .8}, hexed::math::Approx_equal()));
}

TEST_CASE("Revolution_surface") {
  hexed::Mat<3, 2> axis_endpoints;
  axis_endpoints <<
    0.01, 0.01,
    0.01, 0.01,
    0.01, 1.01;
  hexed::Mat<3, 2> generatrix_endpoints;
  generatrix_endpoints <<
    1.01, 1.01,
    0.01, 0.01,
    0.01, 1.01;
  hexed::brep::Revolution_surface surf(new hexed::brep::Line_segment(generatrix_endpoints),
                                       hexed::brep::Line_segment(axis_endpoints), 0., hexed::constants::pi);
  REQUIRE_THAT(surf.rotate(hexed::Mat<3>{.01 + std::sqrt(.5), .01 + std::sqrt(.5), .9}, 1.25*hexed::constants::pi),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{0.01, -.99, .9}, hexed::math::Approx_equal()));
  REQUIRE_THAT(
    surf.point(hexed::Mat<2>{.5, .5}),
    Catch::Matchers::RangeEquals(hexed::Mat<3>{0.01, 1.01, .51}, hexed::math::Approx_equal(0, 1e-3))
  );
}

TEST_CASE("Trimmed_surface") {
  auto plane = std::make_unique<hexed::brep::Plane>(hexed::Mat<3>{4., 4., .0}, hexed::Mat<3, 2>::Identity());
  hexed::Mat<3, 2> endpoints;
  std::vector<hexed::brep::Composite_curve> curves;
  curves.emplace_back();
  endpoints << 0., 3.,
               0., 0.,
               0., 0.;
  curves.back().push_back(std::make_unique<hexed::brep::Line_segment>(endpoints));
  endpoints << 3., 0.,
               0., 3.,
               0., 0.;
  curves.back().push_back(std::make_unique<hexed::brep::Line_segment>(endpoints));
  endpoints << 0., 0.,
               3., 0.,
               0., 0.;
  curves.back().push_back(std::make_unique<hexed::brep::Line_segment>(endpoints));
  curves.emplace_back();
  endpoints << 1., 1.5,
               1., 1.,
               0., 0.;
  curves.back().push_back(std::make_unique<hexed::brep::Line_segment>(endpoints));
  endpoints << 1.5, 1.,
               1., 1.5,
               0., 0.;
  curves.back().push_back(std::make_unique<hexed::brep::Line_segment>(endpoints));
  endpoints << 1., 1.,
               1.5, 1.,
               0., 0.;
  curves.back().push_back(std::make_unique<hexed::brep::Line_segment>(endpoints));
  std::vector<bool> model_space(curves.size(), true);
  hexed::brep::Trimmed_surface trim(plane.release(), std::move(curves), std::move(model_space), 256, 1024);
  // test reparameterization
  REQUIRE_THAT(trim.surface().point(hexed::Mat<2>{0., 0.}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{0., 0., .0}, hexed::math::Approx_equal(0, 1e-6)));
  REQUIRE_THAT(trim.surface().point(hexed::Mat<2>{1., 1.}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{3., 3., .0}, hexed::math::Approx_equal(0, 1e-6)));
  // test is_inside
  CHECK( trim.is_inside(hexed::Mat<2>{.10, .10}));
  CHECK(!trim.is_inside(hexed::Mat<2>{.35, .35}));
  CHECK( trim.is_inside(hexed::Mat<2>{.49, .49}));
  CHECK( trim.is_inside(hexed::Mat<2>{.50, .10}));
  CHECK( trim.is_inside(hexed::Mat<2>{.10, .50}));
  CHECK(!trim.is_inside(hexed::Mat<2>{.55, .55}));
  CHECK(!trim.is_inside(hexed::Mat<2>{-.1, .50}));
  CHECK(!trim.is_inside(hexed::Mat<2>{.50, -.1}));
  // bounding_box
  REQUIRE_THAT(trim.bounding_box()(Eigen::all, 0),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{0., 0., 0.}, hexed::math::Approx_equal(0, 1e-3)));
  REQUIRE_THAT(trim.bounding_box()(Eigen::all, 1),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{3., 3., 0.}, hexed::math::Approx_equal(0, 1e-3)));

  // test nearest_point
  REQUIRE_THAT(trim.nearest_point(hexed::Mat<3>{.1, .1, .1}, .2).point(),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{.1, .1, .0}, hexed::math::Approx_equal(0, 1e-2)));
  REQUIRE_THAT(trim.nearest_point(hexed::Mat<3>{1.1, 1.2, .1}, 1.).point(),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{1., 1.2, .0}, hexed::math::Approx_equal(0, 1e-2)));
  REQUIRE_THAT(trim.nearest_point(hexed::Mat<3>{-.1, -.1, .1}, .2).point(),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{0., 0., .0}, hexed::math::Approx_equal(0, 1e-2)));
  REQUIRE(trim.nearest_point(hexed::Mat<3>{.1, .1, .1}, .01).empty());

  // test intersections and bounded panel search
  endpoints << .1, .1,
               .2, .2,
                1., -1.;
  auto sects = trim.intersections(endpoints);
  REQUIRE_FALSE(sects.empty());
  for (double sect : sects) REQUIRE(sect == Catch::Approx(.5).margin(1e-3));
  REQUIRE(trim.intersections(endpoints, true, 0., .4).empty());
  sects = trim.intersections(endpoints, true, .4, .6);
  REQUIRE_FALSE(sects.empty());
  for (double sect : sects) REQUIRE(sect == Catch::Approx(.5).margin(1e-3));

  // test trimming curves
  const auto& trim_curve = trim.trimming_curves()[1];
  REQUIRE(trim_curve.parameters(0)[0] == Catch::Approx(1.).margin(1e-4));
  REQUIRE(trim_curve.parameters(0)[1] == Catch::Approx(0.).margin(1e-4));
  REQUIRE(trim_curve.parameters(512)[0] == Catch::Approx(.5).margin(1e-4));
  REQUIRE(trim_curve.parameters(512)[1] == Catch::Approx(.5).margin(1e-4));
  REQUIRE(trim_curve.parameters(1024)[0] == Catch::Approx(0.).margin(1e-4));
  REQUIRE(trim_curve.parameters(1024)[1] == Catch::Approx(1.).margin(1e-4));
  CHECK(trim_curve.tangents(0)[0] == Catch::Approx(-std::sqrt(.5)).margin(1e-4));
  CHECK(trim_curve.tangents(0)[1] == Catch::Approx(-std::sqrt(.5)).margin(1e-4));
  CHECK(trim_curve.tangents(0)[2] == Catch::Approx(0.).margin(1e-4));
  CHECK(trim_curve.tangents(512)[0] == Catch::Approx(-std::sqrt(.5)).margin(1e-4));
  CHECK(trim_curve.tangents(512)[1] == Catch::Approx(-std::sqrt(.5)).margin(1e-4));
  CHECK(trim_curve.tangents(512)[2] == Catch::Approx(0.).margin(1e-4));
  CHECK(trim_curve.tangents(1023)[0] == Catch::Approx(-std::sqrt(.5)).margin(1e-4));
  CHECK(trim_curve.tangents(1023)[1] == Catch::Approx(-std::sqrt(.5)).margin(1e-4));
  CHECK(trim_curve.tangents(1023)[2] == Catch::Approx(0.).margin(1e-4));
}

TEST_CASE("Geom_3d", "[.slow]") {
  #ifdef DEBUG
  hexed::Int n_div_min = 8;
  hexed::Int n_div_max = 128;
  bool vis_volume = false;
  #else
  hexed::Int n_div_min = 128;
  hexed::Int n_div_max = 1024;
  bool vis_volume = true;
  #endif
  SECTION("cylinder_extruded") {
    hexed::brep::Geom_3d geom("../test_assets/cylinder_extruded.iges", n_div_min, n_div_max, 0, 0, 1., 0, 10.);
    geom.visualize("default", "cylinder_extruded", 100, vis_volume);
  }
  SECTION("prism_twisted") {
    hexed::brep::Geom_3d geom("../test_assets/prism_twisted.iges", n_div_min, n_div_max, 0, 0, 1., 0, 10.);
    geom.visualize("default", "prism_twisted", 30, vis_volume);
  }
  SECTION("weird_surface") {
    hexed::brep::Geom_3d geom("../test_assets/weird_surface.iges", n_div_min, n_div_max, 0, 0, 1., 0, 10.);
    hexed::Mat<3, 2> bounds;
    bounds <<
      -.1, .1,
      -.1, .1,
       0., .2;
    geom.visualize("default", "weird_surface", 30, vis_volume, bounds);
  }
  SECTION("misleading_normal") {
    hexed::Stopwatch sw;
    sw.start();
    hexed::brep::Geom_3d geom("../test_assets/misleading_normal.iges", n_div_min, n_div_max, 0, 0, 1., 0, 10.);
    sw.pause();
    std::cout << "startup time: " << sw.time() << std::endl;
    sw.reset();
    sw.start();
    auto& surf = geom.surfaces()[0];
    hexed::Int n = hexed::math::pow(10, 5);
    #pragma omp parallel for
    for (hexed::Int i = 0; i < n; ++i) {
      // we're going to do something with the results just to make sure the calculation isn't optimized away
      HEXED_ASSERT(std::isfinite(surf.point((hexed::Mat<2>::Random() + hexed::Mat<2>::Ones())/2).squaredNorm()), "")
    }
    sw.pause();
    std::cout << "point evaluation time: " << sw.time()/n << "s/point" << std::endl;
    sw.reset();
    hexed::Mat<3, 2> bounds;
    bounds <<
      -.2, .2,
      -.1, .3,
      -.2, .2;
    sw.start();
    geom.visualize("default", "misleading_normal", 30, vis_volume, bounds);
    sw.pause();
    std::cout << "visualization time: " << sw.time() << std::endl;
    sw.reset();
  }
}

// Helper: builds a `hexed::Array` of the given shape from a flat initializer list of values.
namespace {
hexed::Array<double> make_array(std::vector<hexed::Int> shape, std::initializer_list<double> values) {
  hexed::Array<double> arr(shape);
  hexed::Int i = 0;
  for (double v : values) arr.initialize(i++, v);
  return arr;
}
} // namespace

TEST_CASE("Nurbs<1> degree 3") {
  // Cubic Bezier curve: knot vector [0,0,0,0,1,1,1,1], 4 control points, degree = 8 - 4 - 1 = 3.
  std::vector<hexed::Array<double>> knots;
  knots.push_back(hexed::Array<double>::make(0., 0., 0., 0., 1., 1., 1., 1.));

  // control points, shape {n_basis, 3}
  hexed::Array<double> control_points = make_array({4, 3}, {
    0.,  0., 0.,
    1.,  2., 0.,
    2., -1., 0.,
    3.,  0., 0.,
  });

  hexed::Mat<2, 1> param_bounds;
  param_bounds << 0.,
                  1.;

  SECTION("uniform weights (polynomial Bezier)") {
    hexed::Array<double> weights = hexed::Array<double>::make(1., 1., 1., 1.);
    hexed::brep::Nurbs<1> curve(std::move(knots), std::move(weights), std::move(control_points), param_bounds);
    // endpoints coincide with first/last control points
    REQUIRE_THAT(curve.point(hexed::Mat<1>{0.}),
                 Catch::Matchers::RangeEquals(hexed::Mat<3>{0., 0., 0.}, hexed::math::Approx_equal(0., 1e-12)));
    REQUIRE_THAT(curve.point(hexed::Mat<1>{1.}),
                 Catch::Matchers::RangeEquals(hexed::Mat<3>{3., 0., 0.}, hexed::math::Approx_equal(0., 1e-12)));
    // interior points match the analytic cubic Bernstein evaluation
    REQUIRE_THAT(curve.point(hexed::Mat<1>{.5}),
                 Catch::Matchers::RangeEquals(hexed::Mat<3>{1.5, .375, 0.}, hexed::math::Approx_equal(0., 1e-12)));
    REQUIRE_THAT(curve.point(hexed::Mat<1>{.25}),
                 Catch::Matchers::RangeEquals(hexed::Mat<3>{.75, .703125, 0.}, hexed::math::Approx_equal(0., 1e-12)));
    // parameter bounds reported as given
    REQUIRE_THAT(curve.orig_param_bounds()(Eigen::all, 0),
                 Catch::Matchers::RangeEquals(hexed::Mat<2>{0., 1.}, hexed::math::Approx_equal(0., 1e-12)));
  }

  SECTION("non-uniform weights (rational)") {
    // weighting the second control point pulls the midpoint toward it
    hexed::Array<double> weights = hexed::Array<double>::make(1., 2., 1., 1.);
    hexed::brep::Nurbs<1> curve(std::move(knots), std::move(weights), std::move(control_points), param_bounds);
    REQUIRE_THAT(
      curve.point(hexed::Mat<1>{.5}),
      Catch::Matchers::RangeEquals(hexed::Mat<3>{15. / 11., 9. / 11., 0.}, hexed::math::Approx_equal(0., 1e-12))
    );
    // endpoints are unaffected by interior weights
    REQUIRE_THAT(curve.point(hexed::Mat<1>{0.}),
                 Catch::Matchers::RangeEquals(hexed::Mat<3>{0., 0., 0.}, hexed::math::Approx_equal(0., 1e-12)));
    REQUIRE_THAT(curve.point(hexed::Mat<1>{1.}),
                 Catch::Matchers::RangeEquals(hexed::Mat<3>{3., 0., 0.}, hexed::math::Approx_equal(0., 1e-12)));
  }

  SECTION("reparameterized knots") {
    // knots defined on [2, 6]; the constructor normalizes them to [0, 1]
    std::vector<hexed::Array<double>> shifted_knots;
    shifted_knots.push_back(hexed::Array<double>::make(2., 2., 2., 2., 6., 6., 6., 6.));
    hexed::Array<double> weights = hexed::Array<double>::make(1., 1., 1., 1.);
    hexed::Mat<2, 1> shifted_bounds;
    shifted_bounds << 2.,
                      6.;
    hexed::brep::Nurbs<1> curve(std::move(shifted_knots), std::move(weights),
                                std::move(control_points), shifted_bounds);
    // param 0.5 in normalized space is the curve midpoint, same as the uniform-weight Bezier
    REQUIRE_THAT(curve.point(hexed::Mat<1>{.5}),
                 Catch::Matchers::RangeEquals(hexed::Mat<3>{1.5, .375, 0.}, hexed::math::Approx_equal(0., 1e-12)));
    REQUIRE_THAT(curve.orig_param_bounds()(Eigen::all, 0),
                 Catch::Matchers::RangeEquals(hexed::Mat<2>{2., 6.}, hexed::math::Approx_equal(0., 1e-12)));
  }
}

TEST_CASE("Nurbs<2> degree 3") {
  // Bicubic Bezier surface: cubic in each parameter direction.
  // Both knot vectors are [0,0,0,0,1,1,1,1] => degree 3 with 4 basis functions per direction.
  std::vector<hexed::Array<double>> knots;
  knots.push_back(hexed::Array<double>::make(0., 0., 0., 0., 1., 1., 1., 1.));
  knots.push_back(hexed::Array<double>::make(0., 0., 0., 0., 1., 1., 1., 1.));

  // 4x4 control net, shape {n_basis_0, n_basis_1, 3}.
  // control_points(i, j) = {i, j, i*j}
  hexed::Array<double> control_points({4, 4, 3});
  for (hexed::Int i = 0; i < 4; ++i) {
    for (hexed::Int j = 0; j < 4; ++j) {
      hexed::Int base = (i * 4 + j) * 3;
      control_points.initialize(base + 0, double(i));
      control_points.initialize(base + 1, double(j));
      control_points.initialize(base + 2, double(i * j));
    }
  }

  // uniform weights, shape {n_basis_0, n_basis_1}
  hexed::Array<double> weights = make_array({4, 4}, {
    1., 1., 1., 1.,
    1., 1., 1., 1.,
    1., 1., 1., 1.,
    1., 1., 1., 1.,
  });

  hexed::Mat<2, 2> param_bounds;
  param_bounds << 0., 0.,
                  1., 1.;

  hexed::brep::Nurbs<2> surf(std::move(knots), std::move(weights), std::move(control_points), param_bounds);

  // corners coincide with the corner control points
  REQUIRE_THAT(surf.point(hexed::Mat<2>{0., 0.}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{0., 0., 0.}, hexed::math::Approx_equal(0., 1e-12)));
  REQUIRE_THAT(surf.point(hexed::Mat<2>{1., 0.}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{3., 0., 0.}, hexed::math::Approx_equal(0., 1e-12)));
  REQUIRE_THAT(surf.point(hexed::Mat<2>{0., 1.}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{0., 3., 0.}, hexed::math::Approx_equal(0., 1e-12)));
  REQUIRE_THAT(surf.point(hexed::Mat<2>{1., 1.}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{3., 3., 9.}, hexed::math::Approx_equal(0., 1e-12)));
  // interior point matches the analytic tensor-product Bernstein evaluation
  REQUIRE_THAT(surf.point(hexed::Mat<2>{.5, .5}),
               Catch::Matchers::RangeEquals(hexed::Mat<3>{1.5, 1.5, 2.25}, hexed::math::Approx_equal(0., 1e-12)));
  // parameter bounds reported as given
  REQUIRE_THAT(surf.orig_param_bounds()(Eigen::all, 0),
               Catch::Matchers::RangeEquals(hexed::Mat<2>{0., 1.}, hexed::math::Approx_equal(0., 1e-12)));
  REQUIRE_THAT(surf.orig_param_bounds()(Eigen::all, 1),
               Catch::Matchers::RangeEquals(hexed::Mat<2>{0., 1.}, hexed::math::Approx_equal(0., 1e-12)));
}

TEST_CASE("Nurbs<2> performance", "[.performance]") {
  // Build a bicubic Nurbs<2> surface (a 4x4 control net) to evaluate.
  std::vector<hexed::Array<double>> knots;
  knots.push_back(hexed::Array<double>::make(0., 0., 0., 0., 1., 1., 1., 1.));
  knots.push_back(hexed::Array<double>::make(0., 0., 0., 0., 1., 1., 1., 1.));
  hexed::Array<double> control_points({4, 4, 3});
  for (hexed::Int i = 0; i < 4; ++i) {
    for (hexed::Int j = 0; j < 4; ++j) {
      hexed::Int base = (i * 4 + j) * 3;
      control_points.initialize(base + 0, double(i));
      control_points.initialize(base + 1, double(j));
      control_points.initialize(base + 2, double(i * j));
    }
  }
  hexed::Array<double> weights = make_array({4, 4}, {
    1., 1., 1., 1.,
    1., 1., 1., 1.,
    1., 1., 1., 1.,
    1., 1., 1., 1.,
  });
  hexed::Mat<2, 2> param_bounds;
  param_bounds << 0., 0.,
                  1., 1.;
  hexed::brep::Nurbs<2> nurbs(std::move(knots), std::move(weights), std::move(control_points), param_bounds);

  // Build a cylinder as a Revolution_surface: revolve a line segment (parallel to and offset from the axis)
  // a full turn about the z-axis.
  hexed::Mat<3, 2> axis_endpoints;
  axis_endpoints <<
    0., 0.,
    0., 0.,
    0., 1.;
  hexed::Mat<3, 2> generatrix_endpoints;
  generatrix_endpoints <<
    1., 1.,
    0., 0.,
    0., 1.;
  hexed::brep::Revolution_surface cylinder(new hexed::brep::Line_segment(generatrix_endpoints),
                                           hexed::brep::Line_segment(axis_endpoints),
                                           0., 2 * hexed::constants::pi);

  const hexed::Int n = hexed::math::pow(10, 6);

  // accumulators to prevent the point evaluations from being optimized away
  double nurbs_acc = 0;
  double revolution_acc = 0;

  hexed::Stopwatch nurbs_sw;
  nurbs_sw.start();
  for (hexed::Int i = 0; i < n; ++i) {
    double u = double(i % 1000) / 1000.;
    double v = double(i % 997) / 997.;
    nurbs_acc += nurbs.point(hexed::Mat<2>{u, v}).squaredNorm();
  }
  nurbs_sw.pause();

  hexed::Stopwatch revolution_sw;
  revolution_sw.start();
  for (hexed::Int i = 0; i < n; ++i) {
    double u = double(i % 1000) / 1000.;
    double v = double(i % 997) / 997.;
    revolution_acc += cylinder.point(hexed::Mat<2>{u, v}).squaredNorm();
  }
  revolution_sw.pause();

  hexed::printers::info("Nurbs<2>::point performance over ", n, " evaluations:\n");
  hexed::printers::info("  Nurbs<2>:            ", nurbs_sw.cpu_time() / n, " CPU ticks/point\n");
  hexed::printers::info("  Revolution_surface:  ", revolution_sw.cpu_time() / n, " CPU ticks/point\n");
  hexed::printers::info("  ratio (Nurbs/Revolution): ", nurbs_sw.cpu_time() / revolution_sw.cpu_time(), "\n");
  // reference the accumulators so the compiler cannot discard the work
  hexed::printers::info("  (checksum: ", nurbs_acc, ", ", revolution_acc, ")\n");
}
