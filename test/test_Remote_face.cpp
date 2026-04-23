#include <catch2/catch_all.hpp>
#include <hexed/Remote_face.hpp>

TEST_CASE("Remote_face") {
  hexed::Storage_params params {1, 4, 2, hexed::config::max_row_size};
  SECTION("associated") {
    if (hexed::world_size() > 2 && hexed::world_rank() == 1) {
      hexed::Int displacement = 0;
      hexed::Remote_face rf(2, params, 60, 2, nullptr, displacement);
      REQUIRE(rf.rank() == 2);
      REQUIRE(rf.element_index() == 60);
      REQUIRE(rf.face().i_face() == 2);
      REQUIRE(rf.is_associated());
      REQUIRE(rf.total_index() == 242);
      REQUIRE(rf.face().remote_face_associated() == &rf);
      REQUIRE(rf.face().associated());
      REQUIRE(rf.face().remote_face_connected() == nullptr);
      REQUIRE(!rf.face().connected());
    }
  }
  SECTION("connected") {
    if (hexed::world_size() > 2 && hexed::world_rank() == 2) {
      hexed::Tree::Container container(2);
      hexed::Tree& tree = container.create(.7);
      hexed::Element elem(params, tree, false);
      tree.set_element_index(60);
      hexed::Face& face = elem.face(2);
      hexed::Remote_face rf(1, face);
      REQUIRE(rf.rank() == 1);
      REQUIRE(rf.element_index() == 60);
      REQUIRE(rf.face().i_face() == 2);
      REQUIRE(!rf.is_associated());
      REQUIRE(rf.total_index() == 242);
      REQUIRE(rf.face().remote_face_associated() == nullptr);
      REQUIRE(rf.face().remote_face_connected() == &rf);
      REQUIRE(rf.face().connected());
      REQUIRE(rf.nominal_area() == Catch::Approx(.7));
    }
  }
}
