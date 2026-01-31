#include <catch2/catch_all.hpp>
#include <hexed/Element.hpp>
#include <hexed/Deformed_element.hpp>
#include <hexed/Equidistant.hpp>
#include <hexed/Tree.hpp>
#include <hexed/Gauss_lobatto.hpp>
#include <hexed/Gauss_legendre.hpp>
#include "testing_utils.hpp"

TEST_CASE("Element (Cartesian)") {
  hexed::Storage_params params {4, 5, 3, 6};
  int n_dof = params.n_dof();
  hexed::Tree tree(3, 1.);
  hexed::Element element {params, tree};
  // test that Storage_params are the same
  REQUIRE(element.storage_params().n_stage == params.n_stage);
  REQUIRE(element.storage_params().n_var == params.n_var);
  REQUIRE(element.storage_params().n_dim == params.n_dim);
  REQUIRE(element.storage_params().row_size == params.row_size);
  // sometimes we will write to and read from some data just
  // to be sure the storage is there and doesn't overlap
  for (int i_stage = 0; i_stage < 4; ++i_stage) {
    for (int i_dof = 0; i_dof < n_dof; ++i_dof) {
      element.stage(i_stage)[i_dof] = 0.;
    }
  }
  for (int i_face = 0; i_face < 6; ++i_face) {
    REQUIRE(element.face_record[i_face] == 0);
    REQUIRE(!element.is_connected(i_face));
  }
  for (int i_dof = 0; i_dof < n_dof; ++i_dof) element.stage(0)[i_dof] = 1.2;
  for (int i_dof = 0; i_dof < n_dof; ++i_dof) REQUIRE(element.stage(3)[i_dof] == 0.);
  for (int i_dof = 0; i_dof < n_dof; ++i_dof) element.stage(3)[i_dof] = 1.3;
  for (int i_dof = 0; i_dof < n_dof; ++i_dof) {
    REQUIRE(element.stage(0)[i_dof] == 1.2);
    REQUIRE(element.stage(1)[i_dof] == 0.);
    REQUIRE(element.stage(2)[i_dof] == 0.);
    REQUIRE(element.stage(3)[i_dof] == 1.3);
  }
  // time step scale exists and should be initialized to 1.
  REQUIRE(element.time_step_scale()[0] == 1.);
  REQUIRE(element.time_step_scale()[params.n_qpoint() - 1] == 1.);
  // artificial viscosity coefficient exists and should be initialized to 0.
  REQUIRE(element.bulk_av_coef()[0] == 0.);
  REQUIRE(element.bulk_av_coef()[params.n_qpoint() - 1] == 0.);
  REQUIRE(element.art_visc_forcing()[0] == 0.);
  REQUIRE(element.art_visc_forcing()[4*params.n_qpoint() - 1] == 0.);
  REQUIRE(element.advection_state()[0] == 0.);
  REQUIRE(element.advection_state()[6*params.n_qpoint() - 1] == 0.);
  // test that vertex time step scale is initialized to the nominal cell size divided by the number of dimensions
  for (int i_vert = 0; i_vert < 8; ++i_vert) {
    REQUIRE(element.vertex_time_step_scale(i_vert) == 1./3.);
  }
  for (int i_qpoint = 0; i_qpoint < params.n_qpoint(); ++i_qpoint) {
    REQUIRE(element.jacobian(0, 0, i_qpoint) == 1.);
    REQUIRE(element.jacobian(1, 0, i_qpoint) == 0.);
    REQUIRE(element.jacobian(0, 2, i_qpoint) == 0.);
    REQUIRE(element.jacobian(2, 2, i_qpoint) == 1.);
    REQUIRE(element.jacobian_determinant(i_qpoint) == 1.);
  }
  for (int i_dim = 0; i_dim < 3; ++i_dim) REQUIRE(element.desired_refinement(i_dim) == 0);

  SECTION("is_sharp") {
    hexed::Gauss_lobatto basis(params.row_size);
    SECTION("3d") {
      hexed::next::Mesh_blocks blocks(3, basis);
      element.create_shape(blocks, 3);
      element.create_fake(blocks);
      // coordinates of this tree are irrelevant, we just need a grafted tree so elem1.is_extruded() will be true
      hexed::Tree& tree1 = *tree.graft(hexed::Array<int>::make(0, 0, 0), hexed::Array<hexed::Int>::make(0, 1, 0));
      hexed::Element elem1(params, tree1);
      elem1.create_shape(blocks);
      elem1.create_fake(blocks);
      elem1.glue_shape(element, {std::vector<double>{0., .5, .5}, std::vector<double>{.5, 1., 1.}});
      REQUIRE(elem1.is_extruded());
      REQUIRE(elem1.has_wall());
      SECTION("snapped edge") {
        element.active_shape().boundary_face_3d()->edge(3).snapped_edge = 0;
        REQUIRE(elem1.is_sharp(0) == false);
        REQUIRE(elem1.is_sharp(1) == false);
        REQUIRE(elem1.is_sharp(2) == true);
        element.active_shape().boundary_face_3d()->edge(1).snapped_edge = 2;
        REQUIRE(elem1.is_sharp(0) == false);
        REQUIRE(elem1.is_sharp(1) == false);
        REQUIRE(elem1.is_sharp(2) == true);
        element.active_shape().boundary_face_3d()->edge(0).snapped_edge = 2;
        REQUIRE(elem1.is_sharp(0) == true);
        REQUIRE(elem1.is_sharp(1) == false);
        REQUIRE(elem1.is_sharp(2) == true);
      }
      SECTION("snapped endpoint") {
        element.active_shape().boundary_block()->vertices()[2]->snapped_endpoint = 1;
        REQUIRE(elem1.is_sharp(0) == false);
        REQUIRE(elem1.is_sharp(1) == false);
        REQUIRE(elem1.is_sharp(2) == false);
        element.active_shape().boundary_block()->vertices()[1]->snapped_endpoint = 1;
        REQUIRE(elem1.is_sharp(0) == true);
        REQUIRE(elem1.is_sharp(1) == false);
        REQUIRE(elem1.is_sharp(2) == true);
      }
    }
    SECTION("2d") {
      hexed::Storage_params par2(1, 4, 2, 6);
      hexed::next::Mesh_blocks blocks(2, basis);
      hexed::Tree tree_2d(2, 1.);
      hexed::Element elem(par2, tree);
      hexed::Tree& tree1 = *tree_2d.graft(hexed::Array<int>::make(0, 0), hexed::Array<hexed::Int>::make(1, 0));
      hexed::Element elem1(par2, tree1);
      elem.create_shape(blocks, 1);
      elem.create_fake(blocks);
      elem1.create_shape(blocks);
      elem1.create_fake(blocks);
      elem1.glue_shape(elem, {std::vector<double>{.5, .5}, std::vector<double>{1., 1.}});
      REQUIRE(elem1.is_extruded());
      REQUIRE(elem1.has_wall());
      elem.active_shape().vertex(2).snapped_point = 0;
      REQUIRE(elem1.is_sharp(0) == false);
      REQUIRE(elem1.is_sharp(1) == false);
      elem.active_shape().vertex(3).snapped_point = 0;
      REQUIRE(elem1.is_sharp(0) == false);
      REQUIRE(elem1.is_sharp(1) == true);
    }
  }
}

TEST_CASE("Element (deformed)") {
  hexed::Storage_params params {2, 2, 2, 4};
  hexed::Tree tree(2, 1.);
  hexed::Deformed_element element(params, tree);

  // test that accessing the data doesn't segfault
  element.reference_level_normals()[0] = 0.;
  element.reference_level_normals()[4*16 - 1] = 0.;
  dynamic_cast<hexed::Element&>(element).jacobian_determinant()[0] = 0.;
  dynamic_cast<hexed::Element&>(element).jacobian_determinant()[16 - 1] = 0.;

  const int row_size = 3;
  static_assert (row_size <= hexed::config::max_row_size);
  hexed::Gauss_lobatto block_basis(row_size);
  hexed::Equidistant basis {row_size};
  hexed::next::Mesh_blocks blocks2d(2, block_basis);
  hexed::next::Mesh_blocks blocks3d(3, block_basis);
  hexed::Storage_params params2 {2, 4, 2, row_size};
  hexed::Storage_params params3 {2, 5, 3, row_size};

  SECTION("position calculation") {
    hexed::Tree tree0(2, 1., hexed::Mat<2>{.03, .02});
    hexed::Deformed_element elem(params2, tree0);
    elem.create_shape(blocks2d);
    auto p = elem.shape().vertex(3).point({});
    p[0] = 0.63;
    elem.shape().vertex(3).set_pos(p);
    auto pos = elem.position(basis);
    REQUIRE(pos(0)[0] == Catch::Approx(0.03));
    REQUIRE(pos(0)[7] == Catch::Approx(0.83));
    REQUIRE(pos(0)[8] == Catch::Approx(0.63));
    REQUIRE(pos(1)[7] == Catch::Approx(0.52));

    // check that the face quadrature points are the same as the interior quadrature points
    // that happen to lie on the faces (true for equidistant and Lobatto bases but not Legendre)
    auto face_pos = elem.face_position(basis);
    REQUIRE(face_pos(0)(0)(1)[2] == pos(1)[2]);
    REQUIRE(face_pos(1)(0)(0)[1] == pos(0)[3]);
    REQUIRE(face_pos(1)(1)(1)[1] == pos(1)[5]);

    hexed::Gauss_legendre leg_basis {row_size};
    hexed::Tree tree1(3, .2);
    hexed::Deformed_element elem1(params3, tree1);
    SECTION("dimensionality must match") {
      REQUIRE_THROWS(elem1.create_shape(blocks2d));
    }
    elem1.create_shape(blocks3d);
    auto pos1 = elem1.position(leg_basis);
    REQUIRE(pos1(2)[0] == Catch::Approx(.2*leg_basis.node(0)));
    REQUIRE(pos1(2)[2] == Catch::Approx(.2*leg_basis.node(2)));
    REQUIRE(pos1(2)[3] == Catch::Approx(.2*leg_basis.node(0)));
    REQUIRE(pos1(1)[3] == Catch::Approx(.1));
  }

  SECTION("splitting") {
    hexed::Tree tree0(2, 1., hexed::Mat<2>{.01, .02});
    hexed::Tree tree1(2, 1., hexed::Mat<2>{.01, .02});
    hexed::Deformed_element elem0(params2, tree0);
    hexed::Deformed_element elem1(params2, tree1);
    elem0.create_shape(blocks2d, hexed::next::Mesh_blocks::no_face);
    elem1.create_shape(blocks2d, hexed::next::Mesh_blocks::no_face);
    elem0.create_fake(blocks2d);
    elem1.split_shape(elem0, .1, 3);
    auto pos0 {elem0.position(basis)};
    auto pos1 {elem1.position(basis)};
    REQUIRE(pos0(0)[0] == Catch::Approx(0.01));
    REQUIRE(pos0(0)[8] == Catch::Approx(1.01));
    REQUIRE(pos0(1)[0] == Catch::Approx(0.02));
    REQUIRE(pos0(1)[8] == Catch::Approx(0.92));
    REQUIRE(pos1(0)[0] == Catch::Approx(0.01));
    REQUIRE(pos1(0)[8] == Catch::Approx(1.01));
    REQUIRE(pos1(1)[0] == Catch::Approx(0.92));
    REQUIRE(pos1(1)[8] == Catch::Approx(1.02));
  }

  SECTION("jacobian calculation") {
    hexed::Tree tree0(2, .2);
    hexed::Tree& tree1 = *tree0.graft(hexed::Array<int>::make_uniform({2}, 0), hexed::Array<hexed::Int>::make(1, 1));
    hexed::Deformed_element elem0(params2, tree0);
    hexed::Deformed_element elem1(params2, tree1);
    elem0.create_shape(blocks2d);
    elem0.shape().vertex(3).set_pos(hexed::Mat<3>{0.8*0.2, 0.8*0.2, 0.});
    elem1.create_shape(blocks2d, 2);
    blocks2d.edges_2d()[0].interior()(0)[1] += .1*.2;
    // jacobian is correct
    elem0.set_jacobian(basis);
    REQUIRE(elem0.jacobian(0, 0, 0) == Catch::Approx(1.));
    REQUIRE(elem0.jacobian(0, 1, 0) == Catch::Approx(0.));
    REQUIRE(elem0.jacobian(1, 0, 0) == Catch::Approx(0.));
    REQUIRE(elem0.jacobian(1, 1, 0) == Catch::Approx(1.));
    REQUIRE(elem0.jacobian(0, 0, 6) == Catch::Approx(1.));
    REQUIRE(elem0.jacobian(0, 1, 6) == Catch::Approx(-0.2));
    REQUIRE(elem0.jacobian(1, 0, 6) == Catch::Approx(0.));
    REQUIRE(elem0.jacobian(1, 1, 6) == Catch::Approx(0.8));
    REQUIRE(elem0.jacobian(0, 0, 8) == Catch::Approx(0.8));
    REQUIRE(elem0.jacobian(0, 1, 8) == Catch::Approx(-0.2));
    REQUIRE(elem0.jacobian(1, 0, 8) == Catch::Approx(-0.2));
    REQUIRE(elem0.jacobian(1, 1, 8) == Catch::Approx(0.8));
    REQUIRE(elem0.jacobian_determinant(6) == Catch::Approx(.8));
    elem1.set_jacobian(basis);
    REQUIRE(elem1.jacobian(0, 0, 5) == Catch::Approx(1.));
    REQUIRE(elem1.jacobian(0, 1, 5) == Catch::Approx(0.));
    REQUIRE(elem1.jacobian(1, 0, 5) == Catch::Approx(0.));
    REQUIRE(elem1.jacobian(1, 1, 5) == Catch::Approx(0.9));
    // surface normal is written to face data
    elem0.set_jacobian(basis);
    REQUIRE(elem0.face(0).normal()[0] == Catch::Approx(1.));
    REQUIRE(elem0.face(0).normal()[row_size] == Catch::Approx(0.));
    REQUIRE(elem0.face(3).normal()[2] == Catch::Approx(.2));
    REQUIRE(elem0.face(3).normal()[row_size + 2] == Catch::Approx(.8));
    // check time step scale
    REQUIRE(elem0.vertex_time_step_scale(0) == .2/2);
    REQUIRE(elem0.vertex_time_step_scale(3) == Catch::Approx(.2/2*(.8*.8 - .2*.2)/std::sqrt(.8*.8 + .2*.2)));

    hexed::Tree tree2(3, .2);
    hexed::Deformed_element elem2(params3, tree2);
    elem2.create_shape(blocks3d);
    elem2.shape().vertex(7).set_pos(hexed::Mat<3>{0.8*0.2, 0.8*0.2, 0.8*0.2});
    elem2.set_jacobian(basis);
    REQUIRE(elem2.jacobian(0, 0,  0) == 1.);
    REQUIRE(elem2.jacobian(0, 0, 26) == Catch::Approx( 0.8));
    REQUIRE(elem2.jacobian(0, 1, 26) == Catch::Approx(-0.2));
    REQUIRE(elem2.jacobian(0, 2, 26) == Catch::Approx(-0.2));
    REQUIRE(elem2.jacobian(2, 1, 26) == Catch::Approx(-0.2));
    REQUIRE(elem2.jacobian(2, 2, 26) == Catch::Approx( 0.8));
  }

  SECTION("mean_shape") {
    hexed::Tree tree0(2, .1);
    hexed::Deformed_element elem0(params2, tree0);
    elem0.create_shape(blocks2d);
    elem0.shape().vertex(1).set_pos(hexed::Mat<3>{.04, .03, 0.});
    elem0.shape().vertex(2).set_pos(hexed::Mat<3>{.07, 0., 0.});
    elem0.shape().vertex(3).set_pos(hexed::Mat<3>{.07 + .04, .03, 0.});
    hexed::Gauss_legendre basis(params2.row_size);
    elem0.set_jacobian(basis);
    hexed::Array<double> ms = elem0.mean_shape(basis);
    REQUIRE_THAT(ms, Catch::Matchers::RangeEquals(std::vector<double>{.07, .05}, hexed::math::Approx_equal()));
    elem0.shape().vertex(2).set_pos(hexed::Mat<3>{.1, 0., 0.});
    elem0.set_jacobian(basis);
    REQUIRE(elem0.mean_shape(basis)[0] == Catch::Approx(0.085));
  }
}
