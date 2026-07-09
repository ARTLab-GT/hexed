#include <catch2/catch_all.hpp>
#include <hexed/Face.hpp>
#include <hexed/Tree.hpp>

TEST_CASE("Face") {
  hexed::Storage_params params {2, 5, 3, 2};
  hexed::Face f(params, 0, 1, true);
  REQUIRE(f.i_dim() == 0);
  REQUIRE(f.sign() == 1);
  REQUIRE(f.is_deformed() == true);
  REQUIRE(f.storage_params().row_size == 2);
  REQUIRE(!f.connected());
  REQUIRE(!f.associated());
  REQUIRE(f.element() == nullptr);
  REQUIRE(f.fqpoint_data().size() == params.face_size(true) - params.n_var);
  REQUIRE(f.adjoint().size() == params.n_var);
  hexed::Tree::Container container(3);
  hexed::Tree& tree = container.create(1.);
  hexed::Element elem0(params, tree, false);
  hexed::Element elem1(params, tree, false);
  f.associate(elem0);
  REQUIRE(f.element() == &elem0);
  REQUIRE(f.associated());
  REQUIRE_THROWS(f.associate(elem1));
  f.disconnect();
}
