#include <catch2/catch_all.hpp>
#include <hexed/config.hpp>
#include <hexed/Accessible_mesh.hpp>
#include <hexed/Simplex_geom.hpp>
#include <hexed/Gauss_legendre.hpp>
#include <hexed/Printer.hpp>
#include <hexed/brep.hpp>

TEST_CASE("Tree meshing", "[.slow]") {
  hexed::Accessible_mesh mesh({1, 5, 3, hexed::config::max_row_size}, hexed::laminar);
  REQUIRE_THROWS(mesh.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;}));
  SECTION("wrong number of BCs") {
    std::vector<std::shared_ptr<hexed::Flow_bc>> bcs;
    for (int i = 0; i < 4; ++i) bcs.emplace_back(new hexed::Copy);
    REQUIRE_THROWS(mesh.add_tree(bcs, .7));
  }
  {
    std::vector<std::shared_ptr<hexed::Flow_bc>> bcs;
    for (int i = 0; i < 6; ++i) bcs.emplace_back(new hexed::Copy);
    mesh.add_tree(bcs, .7);
  }
  SECTION("multiple `add_tree` calls") {
    std::vector<std::shared_ptr<hexed::Flow_bc>> bcs;
    for (int i = 0; i < 6; ++i) bcs.emplace_back(new hexed::Copy);
    REQUIRE_THROWS(mesh.add_tree(bcs, .7));
  }
  REQUIRE(mesh.elements().size() == 1);
  SECTION("refinement") {
    mesh.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
    REQUIRE(mesh.elements().size() == 8);
    mesh.update([](hexed::Element& elem, int){
      auto np = elem.nominal_position();
      return np[0] == 0 && np[1] == 0 && np[2] == 0;
    }, [](hexed::Element&, int){return false;});
    REQUIRE(mesh.elements().size() == 15);
    // refining this element should refine 3 face neighbors and 3 edge neighbors
    mesh.update([](hexed::Element& elem, int){
      auto np = elem.nominal_position();
      return elem.refinement_level() == 2 && np[0] == 1 && np[1] == 1 && np[2] == 1;
    }, [](hexed::Element&, int){return false;});
    REQUIRE(mesh.elements().size() == 64);
    mesh.update([](hexed::Element& elem, int){
      auto np = elem.nominal_position();
      return elem.refinement_level() == 1 && np[0] == 1 && np[1] == 1 && np[2] == 1;
    }, [](hexed::Element&, int){return false;});
    mesh.update([](hexed::Element& elem, int){
      auto np = elem.nominal_position();
      return elem.refinement_level() == 2 && np[0] == 2 && np[1] == 2 && np[2] == 2;
    }, [](hexed::Element&, int){return false;});
    REQUIRE(mesh.elements().size() == 78);
  }
  SECTION("unrefinement") {
    for (int i = 0; i < 3; ++i) {
      mesh.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
    }
    REQUIRE(mesh.elements().size() == 512);
    auto predicate = [](hexed::Element& elem, int) {
      auto np = elem.nominal_position();
      int thresh = hexed::math::pow(2, elem.refinement_level())/2;
      return    (np[0] <  thresh && np[1] <  thresh && np[2] <  thresh)
             || (np[0] >= thresh && np[1] >= thresh && np[2] >= thresh);
    };
    mesh.update([](hexed::Element&, int){return false;}, predicate);
    REQUIRE(mesh.elements().size() == 6*64 + 2*8);
    // this should do nothing because of ref level smoothing
    mesh.update([](hexed::Element&, int){return false;}, predicate);
    REQUIRE(mesh.elements().size() == 6*64 + 2*8);
    // simultaneous refinement and unrefinement
    mesh.update([](hexed::Element& elem, int){return elem.refinement_level() == 2;},
                [](hexed::Element& elem, int){return elem.refinement_level() == 3;});
    REQUIRE(mesh.elements().size() == 6*8 + 2*64);
    SECTION("neighbors with different ref levels") {
      hexed::Accessible_mesh mesh1({1, 5, 3, hexed::config::max_row_size}, hexed::laminar);
      std::vector<std::shared_ptr<hexed::Flow_bc>> bcs;
      for (int i = 0; i < 6; ++i) bcs.push_back(std::make_shared<hexed::Copy>());
      mesh1.add_tree(bcs, .7);
      mesh1.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
      mesh1.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
      mesh1.update([](hexed::Element& elem, int){return elem.nominal_position()[0] < 2;},
                   [](hexed::Element&, int){return false;});
      REQUIRE(mesh1.elements().size() == 4*8 + 4*64);
      mesh1.update([](hexed::Element&, int){return false;}, [](hexed::Element&, int){return true;});
      REQUIRE(mesh1.elements().size() == 4*1 + 4*8);
    }
  }
  SECTION("no diagonally-connected elements") {
    mesh.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
    mesh.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
    std::vector<hexed::Mat<3, 3>> triangles(2);
    triangles[0] << .7/8, .7/8, .7/8,
                    .7/8, .7/8, .7/8,
                      0.,   0.,   .7;
    triangles[1] << 2.1/8, 2.1/8, 2.1/8,
                    2.1/8, 2.1/8, 2.1/8,
                       0.,    0.,    .7;
    mesh.set_geometry(std::make_shared<hexed::Simplex_geom<3>>(triangles));
    mesh.set_surface(std::make_shared<hexed::Copy>(), hexed::Mat<3>{.6, .6, .6});
    // count number of non-extruded elements
    int count = 0;
    auto& elems = mesh.elements();
    for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
      if (elems[i_elem].tree) ++count;
    }
    // number should indicate that the diagonally-connected elements have been deleted
    REQUIRE(count == 48);
  }
}

TEST_CASE("mesh I/O") {
  hexed::world_barrier();
  int row_size = hexed::config::max_row_size - 1;
  hexed::Storage_params params {1, 4, 2, row_size};
  std::shared_ptr<hexed::Surface_geom> geom = std::make_shared<hexed::brep::Geom_2d>("../test_assets/arc.iges", 1024);
  if (hexed::world_rank() == 0) {
    hexed::printers::info.printers.clear();
    hexed::Mat<3> correct_sum_vertices = hexed::Mat<3>::Zero();
    int correct_n_car_after = 0;
    int correct_n_def_after = 0;
    hexed::Gauss_legendre basis(row_size);
    hexed::Mat<> weights = hexed::math::pow_outer(basis.node_weights(), 2);
    { // create a mesh and write it to a file
      hexed::Accessible_mesh mesh(params, hexed::laminar);
      std::vector<std::shared_ptr<hexed::Flow_bc>> bcs;
      for (int i = 0; i < 4; ++i) bcs.push_back(std::make_shared<hexed::Copy>());
      mesh.add_tree(bcs, .8, hexed::Mat<2>{0.1, 0.2});
      mesh.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
      mesh.update([](hexed::Element& elem, int){return elem.nominal_position()[0] != elem.nominal_position()[1];},
                  [](hexed::Element&, int){return false;});
      mesh.set_geometry(geom);
      mesh.set_surface(std::make_shared<hexed::Nonpenetration>(), hexed::Mat<2>{0.101, 0.201});
      mesh.plan_adaptation([](hexed::Element& elem, int i_dim){return elem.has_wall();},
                           [](hexed::Element&, int){return false;}, false);
      mesh.execute_adaptation();
      REQUIRE(mesh.categorized_elements(0).size() == 6);
      REQUIRE(mesh.categorized_elements(1).size() == 13);
      mesh.write("io_test");
      mesh.visualize("default", "io_test_orig");
      // compute the sum of the vertex coordinates of all elements (counting each vertex once for each element using it)
      // to check vertex position
      // also check that the area of the mesh adds up to a .8 by .8 square
      // with a quarter disk of radius .1 taken out of it.
      double area = 0;
      auto& elems = mesh.elements();
      for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
        for (int i_vert = 0; i_vert < 4; ++i_vert) {
          correct_sum_vertices += elems[i_elem].shape().vertex(i_vert).point({});
        }
        elems[i_elem].set_jacobian(basis);
        for (int i_qpoint = 0; i_qpoint < mesh.storage_params().n_qpoint(); ++i_qpoint) {
          area += elems[i_elem].jacobian_determinant(i_qpoint)*weights(i_qpoint)*elems[i_elem].nominal_volume();
        }
      }
      REQUIRE(area == Catch::Approx(.8*.8 - hexed::constants::pi*.1*.1/4).margin(1e-5));
      // refine the mesh again and count the number of Cartesian and deformed elements
      // to make sure the recreated mesh behaves the same way
      mesh.update([](hexed::Element& elem, int){return elem.tree->center()(0) > .5;}, [](hexed::Element&, int){return false;});
      mesh.visualize("default", "io_test_refined_orig");
      for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
        if (elems[i_elem].deformed()) ++correct_n_def_after;
        else                          ++correct_n_car_after;
      }
    }
    { // read the above mesh from the file and check that it's the same
      std::vector<std::shared_ptr<hexed::Flow_bc>> extr_bcs;
      for (int i = 0; i < 4; ++i) extr_bcs.push_back(std::make_shared<hexed::Copy>());
      auto surf_bc = std::make_shared<hexed::Nonpenetration>();
      hexed::Accessible_mesh mesh(params, "io_test", extr_bcs, hexed::laminar, geom, surf_bc);
      mesh.visualize("default", "io_test_reconstructed");
      REQUIRE(mesh.root_size() == Catch::Approx(0.8));
      REQUIRE(mesh.categorized_elements(0).size() == 6);
      REQUIRE(mesh.categorized_elements(1).size() == 13);
      auto& elems = mesh.elements();
      int rl1 = 0;
      int rl2 = 0;
      int rl3 = 0;
      hexed::Mat<3> sum_vertices = hexed::Mat<3>::Zero();
      double area = 0;
      for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
        rl1 += elems[i_elem].refinement_level() == 1;
        rl2 += elems[i_elem].refinement_level() == 2;
        rl3 += elems[i_elem].refinement_level() == 3;
        REQUIRE(elems[i_elem].tree);
        for (int i_vert = 0; i_vert < 4; ++i_vert) {
          sum_vertices += elems[i_elem].shape().vertex(i_vert).point({});
        }
        elems[i_elem].set_jacobian(basis);
        for (int i_qpoint = 0; i_qpoint < mesh.storage_params().n_qpoint(); ++i_qpoint) {
          area += elems[i_elem].jacobian_determinant(i_qpoint)*weights(i_qpoint)*elems[i_elem].nominal_volume();
        }
      }
      REQUIRE(rl1 == 2);
      REQUIRE(rl2 == 9);
      REQUIRE(rl3 == 8);
      REQUIRE(sum_vertices(0) == Catch::Approx(correct_sum_vertices(0)));
      REQUIRE(sum_vertices(1) == Catch::Approx(correct_sum_vertices(1)));
      REQUIRE(area == Catch::Approx(.8*.8 - hexed::constants::pi*.1*.1/4).margin(1e-5));
      // refine the mesh and check that it's the same as refining the original mesh
      mesh.update([](hexed::Element& elem, int){return elem.tree->center()(0) > .5;}, [](hexed::Element&, int){return false;});
      mesh.visualize("default", "io_test_refined_reconstructed");
      int n_car_after = 0;
      int n_def_after = 0;
      for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
        if (elems[i_elem].deformed()) ++n_def_after;
        else                          ++n_car_after;
      }
      REQUIRE(n_car_after == correct_n_car_after);
      REQUIRE(n_def_after == correct_n_def_after);
    }
  } else {
    std::vector<std::shared_ptr<hexed::Flow_bc>> extr_bcs;
    for (int i = 0; i < 4; ++i) extr_bcs.push_back(std::make_shared<hexed::Copy>());
    auto surf_bc = std::make_shared<hexed::Nonpenetration>();
    hexed::Accessible_mesh mesh(params, "io_test", extr_bcs, hexed::laminar, geom, surf_bc);
  }
  hexed::world_barrier();
}

TEST_CASE("masking") {
  hexed::printers::log("start masking test case\n");
  if (hexed::world_rank() == 0) {
    hexed::Accessible_mesh mesh({2, 4, 2, 2}, hexed::laminar);
    hexed::Gauss_legendre basis(2);
    std::vector<std::shared_ptr<hexed::Flow_bc>> bcs;
    for (int i = 0; i < 4; ++i) bcs.emplace_back(new hexed::Copy);
    mesh.add_tree(bcs, 1.);
    mesh.update([](hexed::Element&, int){return true;}, [](hexed::Element&, int){return false;});
    mesh.update([](hexed::Element& elem, int){return elem.nominal_position()[0] == elem.nominal_position()[1];},
                [](hexed::Element&, int){return false;});
    SECTION("initial mask") {
      mesh.reset_masks();
      hexed::Accessible_mesh::Masked_mesh(mesh, basis);
      hexed::Accessible_mesh::Masked_mesh masked(mesh, basis);
      auto& elems = mesh.elements();
      REQUIRE(masked.kernel_mesh.n_dim == 2);
      REQUIRE(masked.kernel_mesh.row_size == 2);
      int n_masked = 0;
      for (int i_elem = 0; i_elem < elems.size(); ++i_elem) n_masked += elems[i_elem].mask();
      REQUIRE(n_masked == 10);
      CHECK(masked.kernel_mesh.elems.size() == 10);
      CHECK(masked.kernel_mesh.car_connections.size() == 28);
      CHECK(masked.kernel_mesh.def_connections.size() == 0);
      CHECK(masked.kernel_mesh.face_refinements.size() == 4);
      CHECK(masked.bound_cons.size()  == 12);
    }
    SECTION("custom mask") {
      mesh.reset_masks();
      hexed::Accessible_mesh::Masked_mesh(mesh, basis);
      hexed::Accessible_mesh::Masked_mesh masked(mesh, basis, [](hexed::Element& elem){
        return elem.shape().vertex(3).point({})[1] < .501;
      });
      auto& elems = mesh.elements();
      int n_masked = 0;
      for (int i_elem = 0; i_elem < elems.size(); ++i_elem) {
        n_masked += elems[i_elem].mask();
      }
      REQUIRE(n_masked == 5);
      REQUIRE(masked.kernel_mesh.elems.size() == 5);
      REQUIRE(masked.kernel_mesh.car_elems.size() == 5);
      REQUIRE(masked.kernel_mesh.def_elems.size() == 0);
      REQUIRE(masked.kernel_mesh.car_connections.size() == 16);
      REQUIRE(masked.kernel_mesh.def_connections.size() == 0);
      REQUIRE(masked.kernel_mesh.face_refinements.size() == 3);
      REQUIRE(masked.bound_cons.size() == 6);
    }
  }
  hexed::printers::log("end masking test case\n");
}
