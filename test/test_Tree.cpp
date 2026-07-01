#include <filesystem>
#include <thread>
#include <catch2/catch_all.hpp>
#include <hexed/Tree.hpp>
#include <hexed/vertex_inds.hpp>
#include <hexed/Printer.hpp>
#include <hexed/Stopwatch.hpp>
#include "testing_utils.hpp"

TEST_CASE("Tree") {
  // root properties
  hexed::Tree::Container container2(2);
  hexed::Tree& tree2 = container2.create(7., hexed::Mat<4>{.1, .3, -.2, .5});
  REQUIRE(tree2.n_dim == 2);
  REQUIRE_THAT(tree2.origin(), Catch::Matchers::RangeEquals(hexed::Mat<2>{.1, .3}, hexed::math::Approx_equal()));
  REQUIRE_THAT(tree2.center(), Catch::Matchers::RangeEquals(hexed::Mat<2>{3.6, 3.8}, hexed::math::Approx_equal()));
  hexed::Tree::Container container3(3);
  hexed::Tree& tree3 = container3.create(.8);
  REQUIRE(tree3.n_dim == 3);
  REQUIRE_THAT(tree3.origin(), Catch::Matchers::RangeEquals(hexed::Mat<3>::Zero(),
                                                            hexed::math::Approx_equal(0., 1e-16)));
  REQUIRE(tree3.refinement_level() == 0);
  REQUIRE_THAT(tree3.anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 0, 0}));
  REQUIRE_THAT(tree3.coordinates(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, 0, 0}));
  REQUIRE(tree3.nominal_size() == Catch::Approx(.8));
  REQUIRE_THAT(tree3.nominal_shape(), Catch::Matchers::RangeEquals(std::vector<double>{.8, .8, .8}, hexed::math::Approx_equal()));
  REQUIRE_THAT(tree3.nominal_position(), Catch::Matchers::RangeEquals(hexed::Mat<3>::Zero(),
                                                                      hexed::math::Approx_equal(0., 1e-16)));
  REQUIRE(tree3.get_target_rank() == hexed::world_rank());
  SECTION("root refinement level") {
    hexed::Tree& t = container2.create(.3, hexed::Mat<>::Zero(2), hexed::Array<int>::make(3, 4));
    REQUIRE_THAT(t.anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{3, 4}));
    REQUIRE_THAT(t.nominal_shape(), Catch::Matchers::RangeEquals(std::vector<double>{.3/8., .3/16.},
                                                                 hexed::math::Approx_equal()));
  }

  SECTION("empty container write removes old tree file") {
    std::filesystem::path test_dir = "empty_container_write_test_rank" + std::to_string(hexed::world_rank());
    std::filesystem::remove_all(test_dir);
    std::filesystem::create_directory(test_dir);
    std::string base_name = (test_dir/"restart").string();
    hexed::Tree::Container populated(2);
    populated.create(1.);
    populated.write(base_name, true);
    std::vector<std::filesystem::path> created_files;
    for (auto const& entry : std::filesystem::directory_iterator(test_dir)) created_files.push_back(entry.path());
    REQUIRE_FALSE(created_files.empty());
    hexed::Tree::Container empty(2);
    empty.write(base_name, true);
    for (auto const& file : created_files) REQUIRE_FALSE(std::filesystem::exists(file));
    std::filesystem::remove_all(test_dir);
  }

  SECTION("write includes local children of fake trees") {
    if (hexed::world_size() >= 3) {
      std::filesystem::path test_dir = "fake_tree_local_child_write_test";
      if (hexed::world_rank() == 0) {
        std::filesystem::remove_all(test_dir);
        std::filesystem::create_directory(test_dir);
      }
      hexed::world_barrier();
      std::string base_name = (test_dir/"restart").string();
      hexed::Tree::Container container(2);
      if (hexed::world_rank() == 0) {
        hexed::Tree& tree = container.create(1.);
        tree.refine();
        hexed::Tree* graft = tree.graft(hexed::Array<int>::make(0, 0), hexed::Array<hexed::Int>::make(-1, -1));
        std::array<std::vector<hexed::Tree*>, 2> to_connect;
        to_connect[0] = {graft, graft};
        to_connect[1] = {tree.children()[0], tree.children()[2]};
        tree.connect(to_connect, {{0, 1}, {1, 0}});
        hexed::Tree::Address fake_parent = tree.children()[0]->info()->fake_parent(2);
        REQUIRE(fake_parent);
        REQUIRE(fake_parent.info()->is_fake());
        container.send(*tree.children()[0], 2);
        container.send(fake_parent, 2);
      } else if (hexed::world_rank() == 2) {
        container.recv(0);
        hexed::Tree& fake_parent = container.recv(0);
        REQUIRE(fake_parent.info()->is_fake());
        bool has_local_child = false;
        for (hexed::Tree::Address child : fake_parent.info().unique_children()) has_local_child |= child.is_local();
        REQUIRE(has_local_child);
        REQUIRE(container.size() == 2);
      }
      hexed::world_barrier();
      container.write(base_name, true);
      hexed::Tree::Container copy(2);
      copy.read(base_name);
      if (hexed::world_rank() == 2) {
        REQUIRE(copy.size() == 2);
        hexed::Tree* fake_parent = nullptr;
        copy.traverse([&fake_parent](hexed::Tree& tree) {if (tree.info()->is_fake()) fake_parent = &tree;},
                      [](hexed::Tree&){}, true);
        REQUIRE(fake_parent);
        bool has_local_child = false;
        for (hexed::Tree::Address child : fake_parent->info().unique_children()) has_local_child |= child.is_local();
        REQUIRE(has_local_child);
      }
      hexed::world_barrier();
      copy.write(base_name, true);
      hexed::Tree::Container copy2(2);
      copy2.read(base_name);
      if (hexed::world_rank() == 2) {
        REQUIRE(copy2.size() == 2);
        hexed::Tree* fake_parent = nullptr;
        copy2.traverse([&fake_parent](hexed::Tree& tree) {if (tree.info()->is_fake()) fake_parent = &tree;},
                       [](hexed::Tree&){}, true);
        REQUIRE(fake_parent);
        bool has_local_child = false;
        for (hexed::Tree::Address child : fake_parent->info().unique_children()) has_local_child |= child.is_local();
        REQUIRE(has_local_child);
      }
      hexed::world_barrier();
      if (hexed::world_rank() == 0) std::filesystem::remove_all(test_dir);
      hexed::world_barrier();
    }
  }

  SECTION("desired refinement level") {
    REQUIRE(tree3.info()->desired_refinement(0) == 0);
    REQUIRE(tree3.info()->desired_refinement(1) == 0);
    REQUIRE(tree3.info()->desired_refinement(2) == 0);
    tree3.set_desired_refinement(0, -1);
    tree3.set_desired_refinement(1,  1);
    tree3.set_desired_refinement(2,  1);
    REQUIRE(tree3.info()->desired_refinement(0) == -1);
    REQUIRE(tree3.info()->desired_refinement(1) ==  1);
    REQUIRE(tree3.info()->desired_refinement(2) ==  1);
    tree3.set_desired_refinement(1, -1);
    REQUIRE(tree3.info()->desired_refinement(0) == -1);
    REQUIRE(tree3.info()->desired_refinement(1) == -1);
    REQUIRE(tree3.info()->desired_refinement(2) ==  1);
    tree3.set_desired_refinement(1, 0);
    REQUIRE(tree3.info()->desired_refinement(0) == -1);
    REQUIRE(tree3.info()->desired_refinement(1) ==  0);
    REQUIRE(tree3.info()->desired_refinement(2) ==  1);
  }

  // (un)refinement
  REQUIRE(tree2.parent() == nullptr);
  REQUIRE(tree2.children().empty());
  REQUIRE(tree2.is_root());
  REQUIRE(tree2.info().is_leaf());
  tree2.refine();
  REQUIRE(!tree2.info().is_leaf());
  auto children = tree2.children();
  REQUIRE_THAT(tree2.unique_children(), Catch::Matchers::RangeEquals(children));
  REQUIRE(children.size() == 4);
  REQUIRE(!children[0]->is_root());
  REQUIRE(children[0]->info().is_leaf());
  REQUIRE(children[0]->parent() == &tree2);
  REQUIRE(children[0]->refinement_level() == 1);
  REQUIRE_THAT(children[0]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
  REQUIRE(children[0]->nominal_size() == 3.5);
  REQUIRE_THAT(children[0]->nominal_shape(), Catch::Matchers::RangeEquals(std::vector<double>{3.5, 3.5}, hexed::math::Approx_equal()));
  REQUIRE_THAT(children[0]->coordinates(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, 0}));
  REQUIRE_THAT(children[1]->coordinates(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, 1}));
  REQUIRE_THAT(children[2]->coordinates(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, 0}));
  REQUIRE_THAT(children[2]->nominal_position(), Catch::Matchers::RangeEquals(hexed::Mat<2>{3.6, 0.3},
                                                                             hexed::math::Approx_equal()));
  children[1]->refine();
  children[1]->parent()->simplify_aniso_refinement();
  REQUIRE(!children[1]->info().is_leaf());
  REQUIRE(children[1]->children()[3]->refinement_level() == 2);
  REQUIRE_THAT(children[1]->children()[3]->anisotropic_refinement_level(),
               Catch::Matchers::RangeEquals(std::vector<int>{2, 2}));
  REQUIRE_THAT(children[1]->children()[3]->coordinates(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, 3}));
  children[1]->unrefine();
  children[1]->parent()->simplify_aniso_refinement();
  REQUIRE(children[1]->info().is_leaf());
  REQUIRE(children[1]->children().empty());

  SECTION("Storage") {
    hexed::Dynamic_window win(hexed::Tree::Storage::size(2), 1, 2);
    hexed::Tree::Storage storage2(win, 2);
    // initial checks
    REQUIRE(!storage2.reader().any_parent());
    REQUIRE(!storage2.has_children());
    for (int i_child = 0; i_child < 4; ++i_child) REQUIRE(!storage2.reader().child_addr(i_child));
    REQUIRE(!storage2.reader().connection(3));
    REQUIRE(!storage2.reader().fake_parent(3));
    // peform all writes before checking any reads to make sure that the writes didn't overlap
    storage2.set_ref_level(hexed::Array<int>::make(3, 4));
    storage2.set_coords(hexed::Array<hexed::Int>::make(1309, 63));
    hexed::Tree& parent = container2.create(1.);
    hexed::Tree& graft = container2.create(1.);
    storage2.set_parent(parent);
    storage2.set_graft_child(graft);
    hexed::Tree& child0 = container2.create(1.);
    std::shared_ptr<hexed::Tree> child3 = std::make_shared<hexed::Tree>(win, 2, 1.);
    storage2.allocate_children();
    storage2.set_child(0, child0);
    storage2.set_child(3, child3);
    hexed::Connection_direction dir {{1, 1}, {0, 1}, 2};
    storage2.set_connection(3, {{child0, *child3}, dir});
    auto con = storage2.reader().connection(3);
    storage2.set_fake_parent(3, parent);
    storage2.set_is_graft(true);
    storage2.set_desired_refinement(hexed::Array<int>::make(-1, -1));
    storage2.set_elem_index(9);
    storage2.set_status(8);
    storage2.set_target_rank(2);
    storage2.set_n_total(1000);
    storage2.set_total_index(13);
    // check data is read correctly
    REQUIRE_THAT(storage2.reader().ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{3, 4}));
    REQUIRE_THAT(storage2.reader().coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1309, 63}));
    REQUIRE(storage2.has_children());
    REQUIRE(storage2.reader().any_parent() == &parent);
    REQUIRE(storage2.reader().child_addr(0) == &child0);
    REQUIRE(!storage2.reader().child_addr(1));
    REQUIRE(!storage2.reader().child_addr(2));
    REQUIRE(storage2.reader().child_addr(3) == child3.get());
    REQUIRE(storage2.reader().any_parent() == &parent); // check that the children didn't overwrite this
    REQUIRE(storage2.reader().graft_child() == &graft);
    REQUIRE(!storage2.graft_child_ptr().use_count());
    for (int i_child = 0; i_child < 3; ++i_child) REQUIRE(storage2.child_ptr(i_child).use_count() == 0);
    REQUIRE(storage2.child_ptr(3) == child3);
    REQUIRE(con);
    REQUIRE(con.trees[0] == &child0);
    REQUIRE(con.trees[1] == child3.get());
    REQUIRE(con.direction == dir);
    REQUIRE(storage2.reader().fake_parent(3) == parent);
    REQUIRE(storage2.reader().is_graft_root());
    REQUIRE(!storage2.reader().is_fake());
    REQUIRE(storage2.reader().desired_refinement(0) == -1);
    REQUIRE(storage2.reader().desired_refinement(1) == -1);
    REQUIRE(storage2.reader().element_index() == 9);
    REQUIRE(storage2.reader().status() == 8);
    REQUIRE(storage2.reader().target_rank() == 2);
    REQUIRE(storage2.reader().n_total() == 1000);
    REQUIRE(storage2.reader().total_index() == 13);
    storage2.set_is_graft(false);
    storage2.set_is_fake(true);
    REQUIRE(!storage2.reader().is_graft_root());
    REQUIRE(storage2.reader().desired_refinement(0) == -1);
    REQUIRE(storage2.reader().desired_refinement(1) == -1);
    REQUIRE(storage2.reader().is_fake());
    REQUIRE(!storage2.reader().is_graft_root());
    storage2.set_desired_refinement(0, 1);
    REQUIRE(!storage2.reader().is_graft_root());
    REQUIRE(storage2.reader().desired_refinement(0) ==  1);
    REQUIRE(storage2.reader().desired_refinement(1) == -1);
    storage2.set_graft_child(child3);
    REQUIRE(storage2.reader().graft_child() == child3.get());
    REQUIRE(storage2.graft_child_ptr() == child3);
    storage2.set_graft_child(graft);
    REQUIRE(!storage2.graft_child_ptr().use_count());
    // test modifying things
    SECTION("overwriting children with another child") {
      storage2.set_child(3, child0);
      REQUIRE(storage2.reader().child_addr(3) == &child0);
      REQUIRE(storage2.child_ptr(3).use_count() == 0);
    }
    SECTION("nullifying children") {
      storage2.set_child(3, hexed::Tree::Address());
      REQUIRE(!storage2.reader().child_addr(3));
      REQUIRE(storage2.child_ptr(3).use_count() == 0);
    }
    storage2.clear_children();
    REQUIRE(!storage2.has_children());
  }

  SECTION("local addressing") {
    tree2.set_element_index(3);
    tree2.set_status(5);
    hexed::Tree::Address addr0(tree2);
    REQUIRE(&addr0.local() == &tree2);
    auto info = addr0.info();
    REQUIRE(info->element_index() == 3);
    REQUIRE(info->status() == 5);
    REQUIRE(info.n_dim() == 2);
    REQUIRE_THAT(info->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 0}));
    REQUIRE_THAT(info->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, 0}));
    hexed::Tree::Address addr1(*tree2.children()[0]);
    hexed::Tree::Address addr2(tree2);
    hexed::Tree::Address addr3;
    REQUIRE(addr0);
    REQUIRE(addr0.is_local());
    REQUIRE(!addr3);
    REQUIRE(!addr3.info());
    REQUIRE(!addr3.is_local());
    REQUIRE_THROWS(&addr3.local());
    REQUIRE(addr0 == addr0);
    REQUIRE(addr0 != addr1);
    REQUIRE(addr0 == addr2);
    REQUIRE(addr0 != addr3);
    REQUIRE(!info.parent());
    REQUIRE_THAT(info.children(), Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Address>{
      *children[0], *children[1], *children[2], *children[3],
    }));
    auto info1 = addr1.info();
    REQUIRE(info1.parent() == addr0);
    REQUIRE(info1.children().empty());
    for (int i_face = 0; i_face < 4; ++i_face) {
      REQUIRE(!info->fake_parent(i_face));
    }
  }

  // traversal
  children[3]->refine();
  children[3]->parent()->simplify_aniso_refinement();
  children[3]->children()[0]->refine();
  children[3]->simplify_aniso_refinement();
  REQUIRE(tree2.info().find_leaf(1, hexed::Array<hexed::Int>::make(3, 0)) == nullptr);
  REQUIRE(tree2.info().find_leaf(1, hexed::Array<hexed::Int>::make(1, 1)) == children[3]->children()[0]->children()[0]);
  REQUIRE(tree2.info().find_leaf(1, hexed::Array<hexed::Int>::make(1, 1), hexed::Array<int>::make(1, 0)) == children[1]);
  REQUIRE(tree2.info().find_leaf(4, hexed::Array<hexed::Int>::make(9, 9)) == children[3]->children()[0]->children()[0]);
  REQUIRE(tree2.info().find_leaf(4, hexed::Array<hexed::Int>::make(9, 9), hexed::Array<int>::make(1, 1))
          == children[3]->children()[0]->children()[0]);
  REQUIRE(tree2.find_leaf(hexed::Mat<2>{.1 + 7.*(.5 + .125 + .01), .3 + 7.*(.5 + .01)})
          == children[3]->children()[0]->children()[2]);
  REQUIRE(children[1]->info().find_neighbor(hexed::Array<int>::make(0, 1)).address() == nullptr);
  REQUIRE(children[1]->info().find_neighbor(hexed::Array<int>::make(0, -1)).address() == children[0]);
  REQUIRE(children[1]->info().find_neighbor(hexed::Array<int>::make(1, -1)).address() == children[2]);
  REQUIRE(children[1]->info().find_neighbor(hexed::Array<int>::make(1, 0)).address()
          == children[3]->children()[0]->children()[0]);
  REQUIRE(children[3]->children()[0]->children()[0]->info().find_neighbor(hexed::Array<int>::make(-1, 0)).address()
          == children[1]);
  REQUIRE(children[3]->children()[0]->children()[0]->info().find_neighbor(hexed::Array<int>::make(0, 1)).address()
          == children[3]->children()[0]->children()[1]);
  REQUIRE(children[3]->children()[1]->info().find_neighbor(hexed::Array<int>::make(0, -1)).address()
          == children[3]->children()[0]->children()[1]);
  REQUIRE_THAT(children[3]->children()[1]->info().find_neighbors(hexed::Array<int>::make(-1, 0)), Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{children[1]}));
  REQUIRE_THAT(children[3]->children()[1]->info().find_neighbors(hexed::Array<int>::make(1, 0)), Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{children[3]->children()[3]}));
  REQUIRE(children[2]->info().find_neighbors(hexed::Array<int>::make(1, 0)).empty());
  REQUIRE_THAT(children[0]->info().find_neighbors(hexed::Array<int>::make(1, 1)), Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{children[3]->children()[0]->children()[0]}));
  REQUIRE_THAT(children[1]->info().find_neighbors(hexed::Array<int>::make(1, 0)),
               Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{children[3]->children()[0]->children()[0],
                                                                      children[3]->children()[0]->children()[1],
                                                                      children[3]->children()[1],
                                                                     }));
  REQUIRE_THAT(children[3]->children()[1]->info().find_neighbors(hexed::Array<int>::make(0, -1)),
               Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{children[3]->children()[0]->children()[1], children[3]->children()[0]->children()[3]}));
  container2.update_indices();
  REQUIRE(tree2.n_total() == 13);
  REQUIRE(children[3]->n_total() == 9);

  // flood fill
  REQUIRE(children[0]->get_status() == hexed::Tree::unprocessed);
  REQUIRE(children[3]->children()[0]->children()[1]->get_status() == hexed::Tree::unprocessed);
  children[0]->set_status(2);
  children[3]->children()[0]->children()[1]->set_status(-10);
  REQUIRE(children[0]->get_status() == 2);
  REQUIRE(children[3]->children()[0]->children()[1]->get_status() == -10);
  tree2.clear_status();
  REQUIRE(children[0]->get_status() == hexed::Tree::unprocessed);
  REQUIRE(children[3]->children()[0]->children()[1]->get_status() == hexed::Tree::unprocessed);
  children[2]->set_status(0);
  children[3]->children()[0]->children()[0]->set_status(0);
  children[3]->children()[0]->children()[3]->set_status(0);
  children[3]->children()[1]->set_status(0);
  tree2.flood_fill(1); // starts from children[0]
  REQUIRE(children[0]->get_status() == 1);
  REQUIRE(children[1]->get_status() == 1);
  REQUIRE(children[3]->children()[0]->children()[1]->get_status() == 1);
  REQUIRE(children[3]->children()[0]->children()[0]->get_status() == 0);
  REQUIRE(children[3]->children()[0]->children()[2]->get_status() == hexed::Tree::unprocessed);
  REQUIRE(children[3]->children()[3]->get_status() == hexed::Tree::unprocessed);
  tree2.flood_fill(2); // does nothing
  REQUIRE(children[0]->get_status() == 1);
  children[3]->children()[3]->flood_fill(3);
  REQUIRE(children[0]->get_status() == 1);
  REQUIRE(children[3]->children()[0]->children()[1]->get_status() == 1);
  REQUIRE(children[3]->children()[3]->get_status() == 3);
  REQUIRE(children[3]->children()[2]->get_status() == 3);
  REQUIRE(children[3]->children()[0]->children()[2]->get_status() == 3);
  REQUIRE(children[3]->children()[1]->get_status() == 0);

  SECTION("anisotropic refinement 2D") {
    hexed::Tree::Container container(2);
    hexed::Tree& tree = container.create(.7, hexed::Mat<2>{.1, .2});
    tree.refine();
    auto child = tree.children()[2];
    REQUIRE(child->unique_children().empty());
    auto ref_children = child->refine(1);
    tree.simplify_aniso_refinement();
    auto uc = child->unique_children();
    REQUIRE(uc.size() == 2);
    REQUIRE_THAT(child->children(),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{uc[0], uc[1], uc[0], uc[1]}));
    REQUIRE_THAT(ref_children, Catch::Matchers::RangeEquals(child->children()));
    for (int i_child = 0; i_child < 2; ++i_child) {
      REQUIRE(uc[i_child]->parent() == child);
      REQUIRE(uc[i_child]->refinement_level() == 1);
      REQUIRE_THAT(uc[i_child]->anisotropic_refinement_level(),
                   Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
      REQUIRE(uc[i_child]->nominal_size() == Catch::Approx(.35));
      REQUIRE_THAT(child->unique_children()[i_child]->nominal_shape(),
                   Catch::Matchers::RangeEquals(std::vector<double>{.35, .175}, hexed::math::Approx_equal()));
    }
    uc[0]->set_desired_refinement(0, -1);
    uc[0]->set_desired_refinement(1, 1);
    REQUIRE_THAT(uc[0]->info().desired_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 3}));
    REQUIRE_THAT(uc[0]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0}));
    REQUIRE_THAT(uc[1]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
    REQUIRE_THAT(uc[1]->nominal_position(),
                 Catch::Matchers::RangeEquals(std::vector<double>{.7*.5 + .1, .7*.25 + .2},
                                              hexed::math::Approx_equal()));
    REQUIRE_THAT(uc[1]->center(),
                 Catch::Matchers::RangeEquals(std::vector<double>{.7*.75 + .1, .7*.375 + .2},
                                              hexed::math::Approx_equal()));

    SECTION("send/recv") {
      if (hexed::world_size() > 1) {
        REQUIRE(hexed::world_size() >= 4); // this test involves ranks [0, 4)
        if (hexed::world_rank() == 0) {
          uc[1]->set_desired_refinement(0, -1);
          uc[1]->set_desired_refinement(1, -1);
          uc[1]->set_element_index(109);
          uc[1]->set_status(2);
          REQUIRE(uc[1]->get_target_rank() == 0);
          uc[1]->set_target_rank(1);
          REQUIRE(uc[1]->get_target_rank() == 1);
          container.send(uc[1]->info().address(), 1);
          container.send(*child, 2);
          REQUIRE(container.size() == 2); // tree and uc[0]
          REQUIRE(uc[0]->info().parent().rank() == 2);
          REQUIRE(uc[0]->info().parent());
          REQUIRE(!uc[0]->info().parent().is_local());
          container.send(*uc[0], 3);
          hexed::world_barrier();
          auto remote_uc = tree.info().children()[2].info().unique_children();
          REQUIRE(tree.children()[0]->info().find_neighbor(1) == remote_uc[0]);
          REQUIRE(remote_uc[1].info().find_neighbor(0) == tree.children()[0]);
          REQUIRE(remote_uc[1].info().find_neighbor(hexed::Array<int>::make(-1, 1)) == tree.children()[1]);
          REQUIRE_THAT(tree.children()[0]->info().find_neighbors(1), Catch::Matchers::RangeEquals(remote_uc));
          for (hexed::Tree::Connection_neighbors con : {
            tree.children()[0]->info().find_connection_neighbors(1),
            remote_uc[0].info().find_connection_neighbors(0),
            remote_uc[1].info().find_connection_neighbors(0),
          }) {
            REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>(2, tree.children()[0])));
            REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(remote_uc));
            REQUIRE(con.face_ref_level() == 3);
          }
          REQUIRE(tree.info().children()[2].info()->element_index() == -1);
          hexed::world_barrier();
          // note that the sends are automatically synchronized because they all originate from the same rank,
          // but the receives have to be separated by barriers so that two ranks don't try to send at the same time
          uc[0] = &container.recv(3);
          hexed::world_barrier();
          child = &container.recv(2);
          hexed::world_barrier();
          container.recv(1);
          child->info().unique_children()[1].local();
          auto uc = child->unique_children();
          REQUIRE(uc[1]);
          REQUIRE(uc[1]->parent() == child);
          REQUIRE(container.size() == 1);
        } else if (hexed::world_rank() == 1) {
          REQUIRE(container.size() == 1);
          auto& uc1 = container.recv(0);
          hexed::world_barrier();
          REQUIRE(container.size() == 2);
          REQUIRE_THAT(uc1.anisotropic_refinement_level(),
                       Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
          REQUIRE(uc1.nominal_size() == Catch::Approx(.35));
          REQUIRE_THAT(uc1.coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
          REQUIRE_THAT(uc1.nominal_position(),
                       Catch::Matchers::RangeEquals(std::vector<double>{.7*.5 + .1, .7*.25 + .2},
                                                    hexed::math::Approx_equal()));
          REQUIRE_THAT(uc1.center(),
                       Catch::Matchers::RangeEquals(std::vector<double>{.7*.75 + .1, .7*.375 + .2},
                                                    hexed::math::Approx_equal()));
          auto parent = uc1.info().parent();
          REQUIRE(parent);
          REQUIRE(parent.rank() == 2);
          REQUIRE_THAT(parent.info()->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
          REQUIRE_THAT(parent.info()->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, 0}));
          REQUIRE(parent.info().unique_children()[1] == &uc1);
          auto uc0 = parent.info().unique_children()[0].info();
          REQUIRE(uc0.address().rank() == 3);
          REQUIRE_THAT(uc0->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
          REQUIRE_THAT(uc0->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, 0}));
          REQUIRE(uc0.parent() == parent);
          REQUIRE(uc1.info().find_neighbor(2) == uc0);
          REQUIRE(uc0.find_neighbor(3) == uc1);
          auto child3 = uc1.info().find_neighbor(3);
          REQUIRE(child3);
          REQUIRE(child3.address().rank() == 0);
          REQUIRE_THAT(child3->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
          REQUIRE_THAT(child3->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, 1}));
          REQUIRE(!uc1.info().find_neighbor(1));
          REQUIRE(uc1.info()->desired_refinement(0) == -1);
          REQUIRE(uc1.info()->desired_refinement(1) == -1);
          REQUIRE(uc1.info()->element_index() == 109);
          REQUIRE(uc1.element_index() == 109);
          REQUIRE(uc1.info()->status() == 2);
          REQUIRE(uc1.get_target_rank() == 1);
          REQUIRE(uc1.info()->target_rank() == 1);
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
          container.send(uc1.info().address(), 0);
          REQUIRE(container.size() == 1);
        } else if (hexed::world_rank() == 2) {
          hexed::Tree& c = container.recv(0);
          hexed::world_barrier();
          auto unique_children = c.info().unique_children();
          REQUIRE(unique_children.size() == 2);
          auto uc1 = unique_children[1];
          REQUIRE(uc1);
          REQUIRE(uc1.rank() == 1);
          REQUIRE_THAT(uc1.info()->ref_level(),
                       Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
          REQUIRE_THAT(uc1.info()->coords(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
          REQUIRE(uc1.info().parent() == &c);
          uc1.info().parent().local();
          auto uc0 = unique_children[0];
          REQUIRE(uc0);
          REQUIRE(uc0.rank() == 3);
          REQUIRE_THAT(uc0.info()->ref_level(),
                       Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
          REQUIRE_THAT(uc0.info()->coords(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0}));
          REQUIRE(uc0.info().parent() == &c);
          uc0.info().parent().local();
          REQUIRE(uc1.info().find_neighbor(2) == uc0);
          REQUIRE(uc0.info().find_neighbor(3) == uc1);
          REQUIRE(c.element_index() == -1);
          hexed::world_barrier();
          hexed::world_barrier();
          container.send(c, 0);
          hexed::world_barrier();
        } else if (hexed::world_rank() == 3) {
          auto& uc0 = container.recv(0);
          hexed::world_barrier();
          REQUIRE(container.size() == 2);
          REQUIRE_THAT(uc0.anisotropic_refinement_level(),
                       Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
          REQUIRE(uc0.nominal_size() == Catch::Approx(.35));
          REQUIRE_THAT(uc0.coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0}));
          auto parent = uc0.info().parent();
          REQUIRE(parent);
          REQUIRE_THAT(parent.info()->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
          REQUIRE_THAT(parent.info()->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, 0}));
          REQUIRE(parent.info().unique_children()[0] == &uc0);
          auto uc1 = parent.info().unique_children()[1].info();
          REQUIRE_THAT(uc1->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
          REQUIRE_THAT(uc1->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, 1}));
          REQUIRE(uc1.parent() == parent);
          REQUIRE_THAT(uc1.desired_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 1}));
          REQUIRE(uc1->element_index() == 109);
          REQUIRE(uc1->status() == 2);
          REQUIRE(uc1->target_rank() == 1);
          hexed::world_barrier();
          container.send(uc0, 0);
          hexed::world_barrier();
          hexed::world_barrier();
        } else {
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
        }
      }
    }

    auto uc_addrs = child->info().unique_children();
    REQUIRE(tree.children()[0]->info().find_neighbor(3).address() == tree.children()[1]);
    REQUIRE_THAT(tree.children()[0]->info().find_neighbors(3),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[1]}));
    REQUIRE(tree.children()[0]->info().find_neighbor(1) == uc_addrs[0]);
    REQUIRE_THAT(tree.children()[0]->info().find_neighbors(1),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Address>{uc_addrs[0], uc_addrs[1]}));
    REQUIRE(uc_addrs[1].info().find_neighbor(0) == tree.children()[0]);
    REQUIRE_THAT(uc_addrs[1].info().find_neighbors(0),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Address>{*tree.children()[0]}));
    REQUIRE(uc_addrs[1].info().find_neighbor(3) == tree.children()[3]);
    REQUIRE_THAT(uc_addrs[1].info().find_neighbors(3),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Address>{*tree.children()[3]}));
    REQUIRE(uc_addrs[1].info().find_neighbor(2) == uc_addrs[0]);
    REQUIRE_THAT(uc_addrs[1].info().find_neighbors(2),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Address>{uc_addrs[0]}));
    REQUIRE(tree.children()[3]->info().find_neighbor(2).address() == uc_addrs[1]);
    REQUIRE_THAT(tree.children()[3]->info().find_neighbors(2),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Address>{uc_addrs[1]}));
    REQUIRE(uc_addrs[1].info().find_neighbor(1).address() == nullptr);
    REQUIRE_THAT(uc_addrs[1].info().find_neighbors(1),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Address>{}));
    REQUIRE(tree.find_leaf(hexed::Mat<2>{.2, .7}) == tree.unique_children()[1]);
    REQUIRE(tree.find_leaf(hexed::Mat<2>{.5, .21}) == child->unique_children()[0]);
    REQUIRE(tree.find_leaf(hexed::Mat<2>{.5, .54}) == child->unique_children()[1]);
    SECTION("leaf unrefinement") {
      child->unrefine(1);
      child->parent()->simplify_aniso_refinement();
      REQUIRE(child->info().is_leaf());
      tree.unrefine(0);
      auto children = tree.unique_children();
      REQUIRE(children.size() == 2);
      REQUIRE_THAT(children[0]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 1}));
      REQUIRE_THAT(children[1]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{0, 1}));
    }
    SECTION("non-leaf unrefinement") {
      REQUIRE( tree.is_refined(0));
      REQUIRE( tree.is_refined(1));
      REQUIRE(!tree.is_refined(2));
      tree.unrefine(0);
      REQUIRE(!tree.is_refined(0));
      REQUIRE( tree.is_refined(1));
      REQUIRE(!tree.is_refined(2));
      for (int i_child = 0; i_child < 2; ++i_child) REQUIRE(tree.unique_children()[i_child]->info().is_leaf());
    }
    SECTION("aniso collapsing") {
      uc[1]->refine(1);
      uc[1]->parent()->simplify_aniso_refinement();
      REQUIRE(child->unique_children().size() == 2);
      REQUIRE(uc[1]->unique_children().size() == 2);
      hexed::Tree* child1 = uc[1]->unique_children()[0];
      REQUIRE_THAT(child1->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 3}));
      REQUIRE_THAT(child1->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 2}));
      child1->refine(0);
      child1->parent()->simplify_aniso_refinement();
      auto old_children = child1->unique_children();
      ref_children = uc[1]->unique_children()[1]->refine(0);
      uc[1]->simplify_aniso_refinement();
      // note: uc[1]->unique_children() no longer valid
      REQUIRE(uc[1]->unique_children().size() == 4);
      auto new_children = uc[1]->unique_children();
      // note that `old_children` are unique and `ref_children` are not
      REQUIRE(new_children[0] == old_children[0]);
      REQUIRE(new_children[2] == old_children[1]);
      REQUIRE(new_children[1] == ref_children[0]);
      REQUIRE(new_children[3] == ref_children[2]);
      REQUIRE_THAT(new_children[1]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{2, 3}));
      REQUIRE_THAT(new_children[3]->anisotropic_refinement_level(),
                   Catch::Matchers::RangeEquals(std::vector<int>{2, 3}));
      for (auto& child : new_children) REQUIRE(child->parent() == uc[1]);
    }
    SECTION("aniso-iso interchange") {
      uc[1]->refine();
      uc[1]->parent()->simplify_aniso_refinement();
      for (int i_child = 0; i_child < 4; ++i_child) {
        hexed:: Tree* child0 = uc[1]->children()[i_child];
        child0->refine();
        uc[1]->simplify_aniso_refinement();
        for (int j_child = 0; j_child < 4; ++j_child) child0->children()[j_child]->refine(1);
        child0->simplify_aniso_refinement();
        REQUIRE(child0->is_refined(1));
        REQUIRE(!child0->is_refined(0));
        REQUIRE_THAT(child0->unique_children()[0]->anisotropic_refinement_level(),
                     Catch::Matchers::RangeEquals(std::vector<int>{2, 4}));
        REQUIRE(child0->unique_children()[1]->unique_children().size() == 4);
        REQUIRE(child0->unique_children()[1]->unique_children()[3]->parent()->parent() == child0);
        for (int j_child = 0; j_child < 2; ++j_child) child0->unique_children()[j_child]->unrefine(1);
        child0->simplify_aniso_refinement();
        REQUIRE(child0->unique_children().size() == 4);
        for (int j_child = 0; j_child < 4; ++j_child) REQUIRE(child0->unique_children()[j_child]->info().is_leaf());
      }
    }
    SECTION("anisotropic neighbors") {
      uc[1]->refine();
      uc[1]->parent()->simplify_aniso_refinement();
      for (int i_child = 0; i_child < 4; ++i_child) {
        hexed:: Tree* child0 = uc[1]->children()[i_child];
        child0->refine();
        uc[1]->simplify_aniso_refinement();
        for (int j_child = 0; j_child < 4; ++j_child) child0->children()[j_child]->refine(1);
        child0->simplify_aniso_refinement();
      }
      auto u3 = uc[1]->unique_children()[0]->unique_children()[1]->unique_children()[3]->info();
      REQUIRE(u3.find_neighbor(1).address() ==
              uc[1]->unique_children()[2]->unique_children()[1]->unique_children()[1]);
      REQUIRE_THAT(u3.find_neighbors(1), Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
                     uc[1]->unique_children()[2]->unique_children()[1]->unique_children()[1]
                   }));
    }
  }

  SECTION("anisotropic refinement 3D") {
    hexed::Tree& tree = container3.create(1.);
    SECTION("general") {
      tree.refine({1, 0, 1});
      auto uc = tree.unique_children();
      REQUIRE(uc.size() == 4);
      REQUIRE_THAT(uc[0]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0, 1}));
      REQUIRE(uc[1]->refinement_level() == 0);
      REQUIRE_THAT(uc[2]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0, 0}));
      REQUIRE(tree.is_refined(0));
      REQUIRE(!tree.is_refined(1));
      REQUIRE(tree.is_refined(2));
      uc[0]->refine(1);
      tree.simplify_aniso_refinement();
      REQUIRE(tree.unique_children().size() == 4);
      REQUIRE(uc[0]->unique_children().size() == 2);
      hexed::Tree* t = uc[0]->unique_children()[1];
      REQUIRE(t->refinement_level() == 1);
      REQUIRE(tree.find_leaf(hexed::Mat<3>{.1, .1, .1}) == uc[0]->unique_children()[0]);
      REQUIRE(tree.find_leaf(hexed::Mat<3>{.1, .6, .1}) == uc[0]->unique_children()[1]);
      REQUIRE(tree.find_leaf(hexed::Mat<3>{.1, .1, .6}) == uc[1]);
      REQUIRE(tree.find_leaf(hexed::Mat<3>{.6, .1, .1}) == uc[2]);
      REQUIRE(tree.info().find_leaf(1, hexed::Array<hexed::Int>::make(1, 1, 1), hexed::Array<int>::make(1, 1, 1)) == uc[0]->unique_children()[0]);
      REQUIRE(tree.info().find_leaf(1, hexed::Array<hexed::Int>::make(1, 1, 1), hexed::Array<int>::make(1, 0, 1)) == uc[0]->unique_children()[1]);
      REQUIRE(tree.info().find_leaf(1, hexed::Array<hexed::Int>::make(1, 1, 1), hexed::Array<int>::make(0, 0, 1)) == uc[2]);
      REQUIRE(tree.info().find_leaf(1, hexed::Array<hexed::Int>::make(2, 2, 2), hexed::Array<int>::make(1, 1, 1)) == uc[3]);
      REQUIRE(tree.info().find_leaf(hexed::Array<int>::make(3, 2, 4), hexed::Array<hexed::Int>::make(3, 1, 9)) == uc[1]);
      REQUIRE(tree.info().find_leaf(hexed::Array<int>::make(3, 2, 4), hexed::Array<hexed::Int>::make(9, 1, 9)) == nullptr);
      REQUIRE(uc[3]->info().find_neighbor(hexed::Array<int>::make(-1, 0, -1)).address()
              == uc[0]->unique_children()[0]);
      REQUIRE_THAT(uc[3]->info().find_neighbors(hexed::Array<int>::make(-1, 0, -1)),
                   Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
                     uc[0]->unique_children()[0],
                     uc[0]->unique_children()[1],
                   }));
      REQUIRE(uc[0]->unique_children()[0]->info().find_neighbor(hexed::Array<int>::make(1, 0, 1)).address() == uc[3]);
      REQUIRE_THAT(uc[0]->unique_children()[0]->info().find_neighbors(hexed::Array<int>::make(1, 0, 1)),
                   Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{uc[3]}));
      // test aniso ref level collapsing
      for (int i = 1; i < 4; ++i) uc[i]->refine(1);
      tree.simplify_aniso_refinement();
      uc = tree.unique_children();
      REQUIRE(uc.size() == 8);
      REQUIRE_THAT(uc[0]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1, 1}));
      REQUIRE(uc[2] == t);
      REQUIRE(tree.is_refined(1));
      tree.unrefine({1, 1, 0});
      REQUIRE(!tree.is_refined(0));
      REQUIRE(!tree.is_refined(1));
      uc = tree.unique_children();
      REQUIRE(uc.size() == 2);
      REQUIRE_THAT(uc[1]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 0, 1}));
      for (int i = 0; i < 2; ++i) uc[i]->refine(0);
      tree.simplify_aniso_refinement();
      uc = tree.unique_children();
      REQUIRE(uc.size() == 4);
      REQUIRE_THAT(uc[2]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0, 1}));
      REQUIRE_THAT(uc[3]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0, 1}));
      REQUIRE_THAT(uc[1]->nominal_position(), Catch::Matchers::RangeEquals(std::vector<double>{0., 0., .5},
                                                                           hexed::math::Approx_equal(0., 1e-8)));
      uc[3]->refine();
      for (int i = 0; i < 3; ++i) uc[i]->refine({1, 1, 0});
      tree.simplify_aniso_refinement();
      REQUIRE(tree.unique_children().size() == 4);
      uc[3]->unrefine(2);
      tree.simplify_aniso_refinement();
      uc = tree.unique_children();
      REQUIRE(uc.size() == 2);
      REQUIRE_THAT(uc[0]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0, 0}));
      REQUIRE_THAT(uc[1]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{1, 0, 0}));
      REQUIRE(uc[0]->unique_children().size() == 8);
      auto uc1 = uc[1]->unique_children();
      REQUIRE_THAT(uc1[7]->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{2, 1, 1}));
      REQUIRE_THAT(uc1[5]->coordinates(), Catch::Matchers::RangeEquals(std::vector<int>{3, 0, 1}));
      REQUIRE(uc[0]->info().find_neighbor(1).address() == uc1[0]);
      REQUIRE_THAT(uc[0]->info().find_neighbors(1),
                   Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
                     uc1[0], uc1[1], uc1[2], uc1[3],
                   }));
      REQUIRE(uc1[1]->info().find_neighbor(3).address() == uc1[3]);
      REQUIRE_THAT(uc1[1]->info().find_neighbors(3),
                   Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{uc1[3]}));
      REQUIRE(uc1[1]->info().find_neighbor(1).address() == uc1[5]);
      REQUIRE(uc1[3]->info().find_neighbor(4).address() == uc1[2]);
      REQUIRE(uc[0]->unique_children()[4]->info().find_neighbor(1).address() == uc1[0]);
      REQUIRE(uc1[1]->info().find_neighbor(0).address() == uc[0]->unique_children()[5]);
    }
    SECTION("misleading ref levels for `find_connection_neighbors`") {
      tree.refine();
      tree.children()[2]->refine();
      tree.children()[6]->refine(2);
      tree.children()[6]->children()[0]->refine(2);
      tree.children()[6]->children()[0]->children()[0]->refine({1, 1, 0});
      auto con = tree.children()[2]->children()[4]->info().find_connection_neighbors(1);
      REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*> {
        tree.children()[2]->children()[4],
        tree.children()[2]->children()[4],
        tree.children()[2]->children()[6],
        tree.children()[2]->children()[6],
      }));
      REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*> {
        tree.children()[6]->children()[0]->children()[0]->children()[0],
        tree.children()[6]->children()[0]->children()[1],
        tree.children()[6]->children()[0]->children()[0]->children()[2],
        tree.children()[6]->children()[0]->children()[1],
      }));
      con = tree.children()[2]->children()[6]->info().find_connection_neighbors(1);
      REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*> {
        tree.children()[2]->children()[4],
        tree.children()[2]->children()[4],
        tree.children()[2]->children()[6],
        tree.children()[2]->children()[6],
      }));
      REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*> {
        tree.children()[6]->children()[0]->children()[0]->children()[0],
        tree.children()[6]->children()[0]->children()[1],
        tree.children()[6]->children()[0]->children()[0]->children()[2],
        tree.children()[6]->children()[0]->children()[1],
      }));
    }
  }

  SECTION("2D grafting") {
    hexed::Tree::Container container(2);
    hexed::Tree& tree = container.create(.9, hexed::Mat<2>{.2, .1});
    REQUIRE(!tree.is_graft());
    auto graft0 = tree.graft(hexed::Array<int>::make(0, 0), hexed::Array<hexed::Int>::make(-1, -1));
    REQUIRE(graft0->is_root());
    REQUIRE(graft0->is_graft());
    REQUIRE(graft0->parent() == nullptr);
    REQUIRE(graft0->n_dim == 2);
    REQUIRE(graft0->nominal_size() == Catch::Approx(.9));
    REQUIRE(graft0->origin()(1) == Catch::Approx(.1));
    REQUIRE(graft0->coordinates()[1] == -1);
    REQUIRE(!tree.has_graft_connection());
    REQUIRE(!graft0->has_graft_connection());
    tree.connect({std::vector<hexed::Tree*>{graft0, graft0},
                  std::vector<hexed::Tree*>{&tree, &tree}}, {{0, 1}, {1, 0}});
    REQUIRE(tree.has_graft_connection());
    REQUIRE(graft0->has_graft_connection());
    REQUIRE(graft0->info().find_neighbor(0).address() == nullptr);
    REQUIRE(graft0->info().find_neighbor(1).address() == &tree);
    REQUIRE(tree.info().find_neighbor(2).address() == graft0);
    REQUIRE_THAT(tree.info().find_neighbors(2), Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0}));
    auto cn = graft0->info().find_connection_neighbors(1);
    REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0, graft0}));
    REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{&tree, &tree}));
    REQUIRE(cn.direction == hexed::Connection_direction{{0, 1}, {1, 0}});
    REQUIRE(tree.info().find_neighbor(3).address() == nullptr);
    REQUIRE_THROWS(graft0->info().find_connection_neighbors(3));
    cn = tree.info().find_connection_neighbors(2);
    REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0, graft0}));
    REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{&tree, &tree}));
    REQUIRE(cn.direction == hexed::Connection_direction{{0, 1}, {1, 0}});
    REQUIRE(tree.info().find_neighbor(3).address() == nullptr);
    SECTION("graft addressing") {
      hexed::Tree::Address graft_addr(*graft0);
      auto info = graft_addr.info();
      REQUIRE(info.parent() == hexed::Tree::Address());
      for (int i_face = 0; i_face < 4; ++i_face) {
        REQUIRE(!info->fake_parent(i_face));
      }
      REQUIRE_THAT(info->connection(1).trees,
                   Catch::Matchers::RangeEquals(std::array<hexed::Tree*, 2>{graft0, &tree}));
      REQUIRE(info->connection(1).direction == hexed::Connection_direction{{0, 1}, {1, 0}});
    }
    graft0->refine();
    REQUIRE(graft0->children()[0]->info().root() == graft0);
    REQUIRE(!graft0->children()[0]->is_root());
    REQUIRE(graft0->children()[0]->is_graft());
    REQUIRE(graft0->children()[1]->info().find_neighbor(1).address() == graft0->children()[3]);
    REQUIRE_THAT(graft0->children()[1]->info().find_neighbors(1),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[3]}));
    REQUIRE(graft0->children()[2]->info().find_neighbor(1).address() == &tree);
    REQUIRE_THAT(graft0->children()[2]->info().find_neighbors(1),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{&tree}));
    REQUIRE(graft0->children()[3]->info().find_neighbor(1).address() == &tree);
    REQUIRE(tree.info().find_neighbor(2).address() == graft0->children()[2]);
    REQUIRE_THAT(tree.info().find_neighbors(2),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
                   graft0->children()[2], graft0->children()[3]}));
    for (hexed::Tree::Connection_neighbors cn : {
      graft0->children()[2]->info().find_connection_neighbors(1),
      graft0->children()[3]->info().find_connection_neighbors(1),
      tree.info().find_connection_neighbors(2),
    }) {
      REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[2], graft0->children()[3]}));
      REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{&tree, &tree}));
      REQUIRE(cn.direction == hexed::Connection_direction{{0, 1}, {1, 0}});
      REQUIRE(cn.face_ref_level() == 1);
    }
    tree.refine();

    if (hexed::world_size() >= 4) { // this section involves ranks [0, 4)
      hexed::Storage_params params {2, 4, 2, 2};
      std::vector<std::unique_ptr<hexed::Element>> elems;
      if (hexed::world_rank() == 0) {
        hexed::Tree* gc2 = graft0->children()[2];
        hexed::Tree* gc1 = graft0->children()[1];
        container.send(*graft0->children()[3], 1);
        container.send(*tree.children()[0], 2);
        container.send(*graft0, 3);
        elems.push_back(std::make_unique<hexed::Element>(params, *tree.children()[1], false));
        elems.push_back(std::make_unique<hexed::Element>(params, *tree.children()[2], false));
        elems.push_back(std::make_unique<hexed::Element>(params, *gc1, false));
        hexed::world_barrier();
        container.update_indices();
        hexed::world_barrier();
        REQUIRE(tree.total_index() == 0);
        REQUIRE(tree.n_total() == 10);
        REQUIRE(tree.element_index() == -1);
        REQUIRE(tree.info().children()[0].info()->total_index() == 1);
        REQUIRE(tree.info().children()[0].info()->n_total() == 1);
        REQUIRE(tree.info().children()[0].info()->element_index() == 0);
        REQUIRE(tree.children()[1]->total_index() == 2);
        REQUIRE(tree.children()[1]->n_total() == 1);
        REQUIRE(tree.children()[1]->element_index() == 1);
        REQUIRE(gc2->total_index() == 8);
        REQUIRE(gc2->n_total() == 1);
        hexed::world_barrier();
        // note that the sends are automatically synchronized because they all originate from the same rank,
        // but the receives have to be separated by barriers so that two ranks don't try to send at the same time
        container.recv(1);
        hexed::world_barrier();
        container.recv(2);
        hexed::world_barrier();
        graft0 = &container.recv(3);
        REQUIRE(container.size() == 1);
        hexed::world_barrier();
      } else if (hexed::world_rank() == 1) {
        auto& gc3 = container.recv(0);
        elems.push_back(std::make_unique<hexed::Element>(params, gc3, false));
        hexed::world_barrier();
        container.update_indices();
        hexed::world_barrier();
        REQUIRE(gc3.info().parent());
        REQUIRE(gc3.is_graft());
        REQUIRE(gc3.info().is_graft());
        REQUIRE(gc3.info().root() == gc3.info().parent());
        auto par_neighbor = gc3.info().parent().info().find_neighbor(1);
        REQUIRE(par_neighbor);
        auto neighbor = gc3.info().find_neighbor(1);
        REQUIRE(neighbor);
        REQUIRE(neighbor.address().rank() == 2);
        REQUIRE_THAT(neighbor->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
        REQUIRE_THAT(neighbor->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, 0}));
        REQUIRE(gc3.total_index() == 9);
        REQUIRE(gc3.n_total() == 1);
        REQUIRE(gc3.element_index() == 4);
        hexed::world_barrier();
        container.send(gc3, 0);
        hexed::world_barrier();
        hexed::world_barrier();
        hexed::world_barrier();
      } else if (hexed::world_rank() == 2) {
        auto& tc0 = container.recv(0);
        elems.push_back(std::make_unique<hexed::Element>(params, tc0, false));
        hexed::world_barrier();
        container.update_indices();
        hexed::world_barrier();
        REQUIRE(!tc0.is_graft());
        REQUIRE(!tc0.info().is_graft());
        REQUIRE(tc0.info().root() == tc0.info().parent());
        auto neighbor = tc0.info().find_neighbor(2);
        REQUIRE(neighbor);
        REQUIRE(neighbor.address().rank() == 1);
        REQUIRE_THAT(neighbor->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
        REQUIRE_THAT(neighbor->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{-1, -1}));
        REQUIRE(tc0.total_index() == 1);
        REQUIRE(tc0.n_total() == 1);
        REQUIRE(tc0.element_index() == 0);
        hexed::world_barrier();
        hexed::world_barrier();
        container.send(tc0, 0);
        hexed::world_barrier();
        hexed::world_barrier();
      } else if (hexed::world_rank() == 3) {
        auto& g = container.recv(0);
        hexed::world_barrier();
        container.update_indices();
        hexed::world_barrier();
        REQUIRE(g.is_graft());
        REQUIRE(g.info().is_graft());
        REQUIRE(g.info().root() == &g);
        REQUIRE(!g.info().parent());
        auto neighbor = g.info().find_neighbor(1);
        REQUIRE(neighbor);
        REQUIRE(neighbor.address().rank() == 2);
        REQUIRE_THAT(neighbor->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{1, 1}));
        REQUIRE_THAT(neighbor->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, 0}));
        REQUIRE(g.total_index() == 5);
        REQUIRE(g.n_total() == 5);
        REQUIRE(g.element_index() == -1);
        hexed::world_barrier();
        hexed::world_barrier();
        hexed::world_barrier();
        container.send(g, 0);
        hexed::world_barrier();
      } else {
        hexed::world_barrier();
        container.update_indices();
        hexed::world_barrier();
        hexed::world_barrier();
        hexed::world_barrier();
        hexed::world_barrier();
        hexed::world_barrier();
      }
    }

    REQUIRE(graft0->children()[2]->info().find_neighbor(1).address() == tree.children()[2]);
    REQUIRE_THAT(graft0->children()[2]->info().find_neighbors(1),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[2]}));
    REQUIRE(graft0->children()[3]->info().find_neighbor(1).address() == tree.children()[0]);
    REQUIRE(tree.children()[2]->info().find_neighbor(2).address() == graft0->children()[2]);
    REQUIRE(tree.children()[0]->info().find_neighbor(2).address() == graft0->children()[3]);
    for (hexed::Tree::Connection_neighbors cn : {
      graft0->children()[3]->info().find_connection_neighbors(1),
      tree.children()[0]->info().find_connection_neighbors(2),
    }) {
      REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[3], graft0->children()[3]}));
      REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[0], tree.children()[0]}));
      REQUIRE(cn.direction == hexed::Connection_direction{{0, 1}, {1, 0}});
      REQUIRE(cn.face_ref_level() == 2);
    }
    for (int i_child : {2, 3}) graft0->children()[i_child]->refine(0);
    for (int i_child : {0, 2}) tree.children()[i_child]->refine(0);
    REQUIRE(graft0->children()[2]->unique_children()[0]->info().find_neighbor(1).address() ==
            graft0->children()[2]->unique_children()[1]);
    cn = graft0->children()[3]->unique_children()[0]->info().find_connection_neighbors(1);
    REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[3]->unique_children()[0], graft0->children()[3]->unique_children()[0]}));
    REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[3]->unique_children()[1], graft0->children()[3]->unique_children()[1]}));
    cn = tree.children()[2]->unique_children()[0]->info().find_connection_neighbors(0);
    REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[0]->unique_children()[1], tree.children()[0]->unique_children()[1]}));
    REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[2]->unique_children()[0], tree.children()[2]->unique_children()[0]}));
    REQUIRE(cn.direction == hexed::Connection_direction{{0, 0}, {1, 0}});
    REQUIRE(graft0->children()[2]->unique_children()[1]->info().find_neighbor(1).address() ==
            tree.children()[2]->unique_children()[0]);
    REQUIRE_THAT(graft0->children()[2]->unique_children()[1]->info().find_neighbors(1),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
                   tree.children()[2]->unique_children()[0], tree.children()[2]->unique_children()[1],
                 }));
    for (hexed::Tree::Connection_neighbors con : {
      graft0->children()[3]->unique_children()[1]->info().find_connection_neighbors(1),
      tree.children()[0]->unique_children()[0]->info().find_connection_neighbors(2),
      tree.children()[0]->unique_children()[1]->info().find_connection_neighbors(2),
    }) {
      REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[3]->unique_children()[1], graft0->children()[3]->unique_children()[1]}));
      REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[0]->unique_children()[0], tree.children()[0]->unique_children()[1]}));
      REQUIRE(con.direction == hexed::Connection_direction{{0, 1}, {1, 0}});
    }
    REQUIRE(graft0->children()[3]->unique_children()[1]->info().find_neighbor(1).address() ==
            tree.children()[0]->unique_children()[0]);
    REQUIRE(tree.children()[0]->unique_children()[1]->info().find_neighbor(2).address() ==
            graft0->children()[3]->unique_children()[1]);
    REQUIRE_THAT(tree.children()[0]->unique_children()[0]->info().find_neighbors(2),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[3]->unique_children()[1]}));
    REQUIRE_THAT(tree.children()[0]->unique_children()[1]->info().find_neighbors(2),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[3]->unique_children()[1]}));
    REQUIRE(tree.children()[2]->unique_children()[1]->info().find_neighbor(2).address() ==
            graft0->children()[2]->unique_children()[1]);
    REQUIRE(tree.children()[2]->unique_children()[0]->info().find_neighbor(2).address() ==
            graft0->children()[2]->unique_children()[1]);
    auto graft1 = tree.graft(hexed::Array<int>::make(0, 0), hexed::Array<hexed::Int>::make(-1, 0));
    tree.connect({std::vector<hexed::Tree*>{graft1, graft1},
                  std::vector<hexed::Tree*>{&tree, &tree}}, {{0, 0}, {1, 0}});
    graft1->refine();
    for (int i_child : {2, 3}) graft1->children()[i_child]->refine(1);
    tree.children()[1]->refine(0);
    REQUIRE(graft1->children()[2]->unique_children()[0]->info().find_neighbor(1).address() ==
            tree.children()[0]->unique_children()[0]);
    REQUIRE(graft1->children()[3]->unique_children()[0]->info().find_neighbor(1).address() ==
            tree.children()[1]->unique_children()[0]);
    REQUIRE_THAT(graft1->children()[3]->unique_children()[0]->info().find_neighbors(1),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
                   tree.children()[1]->unique_children()[0],
                 }));
    REQUIRE(graft1->children()[3]->unique_children()[1]->info().find_neighbor(1).address() ==
            tree.children()[1]->unique_children()[0]);
    REQUIRE(tree.children()[0]->unique_children()[0]->info().find_neighbor(0).address() ==
            graft1->children()[2]->unique_children()[0]);
    REQUIRE(tree.children()[1]->unique_children()[0]->info().find_neighbor(0).address() ==
            graft1->children()[3]->unique_children()[0]);
    REQUIRE_THAT(tree.children()[1]->unique_children()[0]->info().find_neighbors(0),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
                   graft1->children()[3]->unique_children()[0],
                   graft1->children()[3]->unique_children()[1],
                 }));
    container.delete_grafts(); // `graft0` and `graft1` now invalid
    tree.children()[1]->unrefine(0);
    REQUIRE(tree.children()[0]->info().find_neighbor(2).address() == nullptr);
    graft0 = tree.children()[1]->graft(hexed::Array<int>::make(0, 1), hexed::Array<hexed::Int>::make(-1, 1));
    REQUIRE( graft0->is_root(true));
    REQUIRE(!graft0->is_root(false));
    REQUIRE_THAT(graft0->anisotropic_refinement_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 1}));
    tree.connect({tree.children()[1], graft0}, {{0, 1}, {0, 0}});
    graft0->refine();
    REQUIRE(graft0->any_parent() == tree.children()[1]);
    REQUIRE(tree.children()[1]->info()->graft_child() == graft0);

    if (hexed::world_size() >= 3) { // this section requires ranks [0, 3)
      if (hexed::world_rank() == 0) {
        auto orig_ref_level = tree.children()[1]->info()->ref_level();
        auto orig_coords = tree.children()[1]->info()->coords();
        container.send(*tree.children()[1], 1);
        hexed::world_barrier();
        auto neighbor = graft0->children()[0]->info().find_neighbor(2);
        REQUIRE(graft0->info()->any_parent() == neighbor);
        REQUIRE(neighbor->graft_child() == graft0);
        REQUIRE(neighbor);
        REQUIRE(neighbor.address().rank() == 2);
        REQUIRE_THAT(neighbor->ref_level(), Catch::Matchers::RangeEquals(orig_ref_level()));
        REQUIRE_THAT(neighbor->coords(), Catch::Matchers::RangeEquals(orig_coords()));
        hexed::world_barrier();
        auto& child1 = container.recv(2);
        REQUIRE(child1.info()->graft_child() == graft0);
        REQUIRE(graft0->any_parent() == &child1);
        REQUIRE(tree.children()[1] == &child1);
        REQUIRE(container.size() == 1);
      } else if (hexed::world_rank() == 1) {
        auto& child1 = container.recv(0);
        container.send(child1, 2);
        hexed::world_barrier();
        hexed::world_barrier();
      } else if (hexed::world_rank() == 2) {
        auto& child1 = container.recv(1);
        hexed::world_barrier();
        auto neighbor = child1.info().find_neighbor(0);
        REQUIRE(neighbor);
        REQUIRE(neighbor.address().rank() == 0);
        REQUIRE_THAT(neighbor->ref_level(), Catch::Matchers::RangeEquals(graft0->children()[0]->info()->ref_level()));
        REQUIRE_THAT(neighbor->coords(), Catch::Matchers::RangeEquals(graft0->children()[0]->info()->coords()));
        hexed::world_barrier();
        container.send(child1, 0);
      } else {
        hexed::world_barrier();
        hexed::world_barrier();
      }
    }

    REQUIRE(!graft0->children()[1]->is_root(true));
    REQUIRE(!graft0->children()[1]->is_root(false));
    REQUIRE(graft0->children()[1]->info().root() == graft0);
    REQUIRE(tree.children()[1]->info().find_neighbor(0).address() == graft0->children()[0]);
    REQUIRE(graft0->children()[0]->info().find_neighbor(2).address() == tree.children()[1]);
    REQUIRE(graft0->children()[2]->info().find_neighbor(2).address() == tree.children()[1]);
    REQUIRE_THAT(graft0->children()[0]->info().find_neighbors(2),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[1]}));
    REQUIRE_THAT(tree.children()[1]->info().find_neighbors(0),
                 Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[0], graft0->children()[2]}));
    for (hexed::Tree::Connection_neighbors con : {
      graft0->children()[0]->info().find_connection_neighbors(2),
      graft0->children()[2]->info().find_connection_neighbors(2),
      tree.children()[1]->info().find_connection_neighbors(0),
    }) {
      REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.children()[1], tree.children()[1]}));
      REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->children()[0], graft0->children()[2]}));
      REQUIRE(con.direction == hexed::Connection_direction{{0, 1}, {0, 0}});
    }
    hexed::Tree* graft2 = tree.graft(hexed::Array<int>::make(1, 1), hexed::Array<hexed::Int>::make(1, 1));
    tree.connect({graft2, tree.children()[1]}, {{0, 0}, {0, 1}});
    REQUIRE(tree.children()[1]->info().find_neighbor(1).address() == graft2);
    REQUIRE(graft2 == tree.children()[1]->info().find_neighbor(1).address());
  }

  SECTION("delete_local_graft") {
    hexed::Tree::Container container(2);
    hexed::Tree& tree = container.create(.9, hexed::Mat<2>{.2, .1});
    SECTION("no fake parent") {
      // graft chain after grafting: tree -> graft0 -> graft1
      hexed::Tree* graft0 = tree.graft(hexed::Array<int>::make(0, 0), hexed::Array<hexed::Int>::make(-1, -1));
      hexed::Tree* graft1 = tree.graft(hexed::Array<int>::make(0, 0), hexed::Array<hexed::Int>::make(-2, -2));
      tree.connect({graft1, &tree}, {{0, 1}, {1, 0}});
      REQUIRE(tree.info()->graft_child() == graft0);
      REQUIRE(graft0->info()->graft_child() == graft1);
      REQUIRE(container.size() == 1);
      // delete graft0 (middle of graft chain)
      container.delete_local_graft(*graft0);
      REQUIRE(tree.info()->graft_child() == graft1);
      REQUIRE(graft1->graft_parent() == &tree);
      REQUIRE(!graft1->info()->graft_child()); // graft1 removed from chain
      // graft0 still connected
      REQUIRE(graft1->info().find_neighbor(1).address() == &tree);
      REQUIRE(tree.info().find_neighbor(2).address() == graft1);
      // delete graft0 (has connections, no graft child)
      container.delete_local_graft(*graft1);
      // connections nullified
      REQUIRE(tree.info().find_neighbor(2).address() == nullptr);
      // graft chain cleared
      REQUIRE(!tree.info()->graft_child());
      // exceptions: not a graft root
      REQUIRE_THROWS(container.delete_local_graft(tree));
      // exceptions: has children
      hexed::Tree* with_children = tree.graft(hexed::Array<int>::make(0, 0), hexed::Array<hexed::Int>::make(5, 5));
      with_children->refine();
      REQUIRE_THROWS(container.delete_local_graft(*with_children));
    }
    SECTION("fake parent") {
      // fake parent case: connect with different trees on one side creates a fake parent
      hexed::Tree* g0 = tree.graft(hexed::Array<int>::make(1, 1), hexed::Array<hexed::Int>::make(-1, 0));
      hexed::Tree* g1 = tree.graft(hexed::Array<int>::make(1, 1), hexed::Array<hexed::Int>::make(-1, 1));
      // connect g0 and g1 (different trees on side 0) to tree.children()[0] and tree.children()[2]
      // this creates a fake parent for g0 and g1
      tree.connect({std::vector<hexed::Tree*>{g0, g1},
                     std::vector<hexed::Tree*>{&tree, &tree}}, {{0, 1}, {1, 0}});
      hexed::Tree::Address fake_par = g0->info()->fake_parent(1);
      REQUIRE(fake_par);
      REQUIRE(fake_par.info()->is_fake());
      REQUIRE(g1->info()->fake_parent(1) == fake_par);
      // delete g0 — should also delete the fake parent
      container.delete_local_graft(*g0);
      REQUIRE(!g1->info()->fake_parent(1)); // sibling's fake_parent cleared
      bool fake_gone = !tree.info()->graft_child() || !tree.info()->graft_child().info()->is_fake();
      REQUIRE(fake_gone); // fake tree gone
      // connection to tree side is nullified
      REQUIRE(tree.info().find_neighbor(2).address() == nullptr);
    }
  }

  SECTION("3D grafting") {
    SECTION("same dim, rotated") {
      hexed::Tree& tree = container3.create(.9, hexed::Mat<3>{-.15, -.03, -.09});
      REQUIRE(!tree.is_graft());
      hexed::Tree* graft0 = tree.graft(hexed::Array<int>::make(0, 0, 0), hexed::Array<hexed::Int>::make(1, 0, 0));
      tree.connect({&tree, graft0}, {{0, 0}, {1, 0}, 1});
      REQUIRE(tree.has_graft_connection());
      REQUIRE(graft0->has_graft_connection());
      REQUIRE(graft0->info().find_neighbor(0).address() == &tree);
      REQUIRE(graft0->info().find_neighbor(1).address() == nullptr);
      REQUIRE(tree.info().find_neighbor(1).address() == graft0);
      REQUIRE_THAT(tree.info().find_neighbors(1), Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0}));
      REQUIRE_THAT(graft0->info().find_neighbors(0), Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{&tree}));
      auto cn = graft0->info().find_connection_neighbors(0);
      REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>(4, &tree)));
      REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>(4, graft0)));
      REQUIRE(cn.direction == hexed::Connection_direction{{0, 0}, {1, 0}, 1});
      tree.refine({0, 1, 1});
      REQUIRE(tree.unique_children()[1]->info().find_neighbor(1).address() == graft0);
      REQUIRE(graft0->info().find_neighbor(0).address() == tree.unique_children()[0]);
      REQUIRE_THAT(graft0->info().find_neighbors(0), Catch::Matchers::RangeEquals(tree.unique_children()));
      graft0->refine();
      std::vector<hexed::Tree*> trees0 = tree.unique_children();
      std::vector<hexed::Tree*> trees1 {
        graft0->children()[1],
        graft0->children()[3],
        graft0->children()[0],
        graft0->children()[2],
      };
      for (int i = 0; i < 4; ++i) {
        REQUIRE(trees0[i]->info().find_neighbor(1).address() == trees1[i]);
        REQUIRE(trees1[i]->info().find_neighbor(0).address() == trees0[i]);
        REQUIRE_THAT(trees0[i]->info().find_neighbors(1),
                     Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{trees1[i]}));
        REQUIRE_THAT(trees1[i]->info().find_neighbors(0),
                     Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{trees0[i]}));
        cn = trees0[i]->info().find_connection_neighbors(1);
        REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>(4, trees0[i])));
        REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>(4, trees1[i])));
      }
      tree.unrefine(2);
      SECTION("4 on 2") {
        REQUIRE(tree.unique_children()[0]->info().find_neighbor(1).address() == graft0->unique_children()[1]);
        REQUIRE(tree.unique_children()[1]->info().find_neighbor(1).address() == graft0->unique_children()[0]);
        REQUIRE_THAT(
          tree.unique_children()[0]->info().find_neighbors(1),
          Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
            graft0->unique_children()[1],
            graft0->unique_children()[3],
          })
        );
        REQUIRE_THAT(
          tree.unique_children()[1]->info().find_neighbors(1),
          Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
            graft0->unique_children()[0],
            graft0->unique_children()[2],
          })
        );
        for (int i : {1, 3}) {
          REQUIRE(graft0->unique_children()[i]->info().find_neighbor(0).address() == tree.unique_children()[0]);
          REQUIRE_THAT(graft0->unique_children()[i]->info().find_neighbors(0),
                       Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.unique_children()[0]}));
        }
        for (int i : {0, 2}) {
          REQUIRE(graft0->unique_children()[i]->info().find_neighbor(0).address() == tree.unique_children()[1]);
          REQUIRE_THAT(graft0->unique_children()[i]->info().find_neighbors(0),
                       Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.unique_children()[1]}));
        }
        trees0 = {
          tree.unique_children()[0],
          tree.unique_children()[0],
          tree.unique_children()[0],
          tree.unique_children()[0],
        };
        trees1 = {
          graft0->children()[1],
          graft0->children()[1],
          graft0->children()[3],
          graft0->children()[3],
        };
        std::vector<hexed::Tree::Connection_neighbors> cons {
          tree.unique_children()[0]->info().find_connection_neighbors(1),
        };
        for (int i : {1, 3}) cons.push_back(graft0->unique_children()[i]->info().find_connection_neighbors(0));
        for (auto con : cons) {
          REQUIRE(con.direction == hexed::Connection_direction{{0, 0}, {1, 0}, 1});
          REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(trees0));
          REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(trees1));
        }
        trees0 = {
          tree.unique_children()[1],
          tree.unique_children()[1],
          tree.unique_children()[1],
          tree.unique_children()[1],
        };
        trees1 = {
          graft0->children()[0],
          graft0->children()[0],
          graft0->children()[2],
          graft0->children()[2],
        };
        cons = std::vector<hexed::Tree::Connection_neighbors> {
          tree.unique_children()[1]->info().find_connection_neighbors(1),
        };
        for (int i : {0, 2}) cons.push_back(graft0->unique_children()[i]->info().find_connection_neighbors(0));
        for (auto con : cons) {
          REQUIRE(con.direction == hexed::Connection_direction{{0, 0}, {1, 0}, 1});
          REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(trees0));
          REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(trees1));
          REQUIRE(con.face_ref_level() == 3);
        }
      }
      SECTION("2 on 2 conformal") {
        graft0->unrefine(1);
        for (int i = 0; i < 2; ++i) {
          REQUIRE(tree.unique_children()[i]->info().find_neighbor(1).address() == graft0->unique_children()[!i]);
          REQUIRE(graft0->unique_children()[i]->info().find_neighbor(0).address() == tree.unique_children()[!i]);
          REQUIRE_THAT(tree.unique_children()[i]->info().find_neighbors(1),
                       Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0->unique_children()[!i]}));
          REQUIRE_THAT(graft0->unique_children()[i]->info().find_neighbors(0),
                       Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree.unique_children()[!i]}));
        }
      }
      SECTION("2 on 2 mismatched") {
        trees0 = {
          tree.unique_children()[0],
          tree.unique_children()[0],
          tree.unique_children()[1],
          tree.unique_children()[1],
        };
        trees1 = {
          graft0->children()[0],
          graft0->children()[1],
          graft0->children()[2],
          graft0->children()[3],
        };
        graft0->unrefine(2);
        REQUIRE(tree.unique_children()[0]->info().find_neighbor(1).address() == graft0->unique_children()[0]);
        REQUIRE(tree.unique_children()[1]->info().find_neighbor(1).address() == graft0->unique_children()[0]);
        REQUIRE(graft0->unique_children()[0]->info().find_neighbor(0).address() == tree.unique_children()[0]);
        REQUIRE(graft0->unique_children()[1]->info().find_neighbor(0).address() == tree.unique_children()[0]);
        std::vector<hexed::Tree*> graft_children {graft0->unique_children()[0], graft0->unique_children()[1]};
        for (hexed::Tree* t : tree.unique_children()) {
          REQUIRE_THAT(t->info().find_neighbors(1), Catch::Matchers::RangeEquals(graft_children));
        }
        for (hexed::Tree* t : graft_children) {
          REQUIRE_THAT(t->info().find_neighbors(0), Catch::Matchers::RangeEquals(tree.unique_children()));
        }
        std::vector<hexed::Tree::Connection_neighbors> cons {
          tree.unique_children()[0]->info().find_connection_neighbors(1),
          tree.unique_children()[1]->info().find_connection_neighbors(1),
          graft0->unique_children()[0]->info().find_connection_neighbors(0),
          graft0->unique_children()[1]->info().find_connection_neighbors(0),
        };
        trees1 = {
          graft0->unique_children()[0],
          graft0->unique_children()[0],
          graft0->unique_children()[1],
          graft0->unique_children()[1],
        };
        for (auto con : cons) {
          REQUIRE_THAT(con.trees[0], Catch::Matchers::RangeEquals(trees0));
          REQUIRE_THAT(con.trees[1], Catch::Matchers::RangeEquals(trees1));
          REQUIRE(con.face_ref_level() == 2);
        }
      }
    }
    SECTION("different dimensions, not rotated") {
      hexed::Tree& tree1 = container3.create(.9);
      hexed::Tree* graft1 = tree1.graft(hexed::Array<int>::make(1, 3, 2), hexed::Array<hexed::Int>::make(2, 4, 4));
      tree1.connect({graft1, &tree1}, {{0, 2}, {0, 1}, 0});
      tree1.refine();
      graft1->refine();
      std::vector<hexed::Tree*> trees0 {
        graft1->children()[0],
        graft1->children()[1],
        graft1->children()[2],
        graft1->children()[3],
      };
      std::vector<hexed::Tree*> trees1 {
        tree1.children()[5],
        tree1.children()[1],
        tree1.children()[7],
        tree1.children()[3],
      };
      for (int i = 0; i < 4; ++i) {
        REQUIRE(trees0[i]->info().find_neighbor(0).address() == trees1[i]);
        REQUIRE(trees1[i]->info().find_neighbor(5).address() == trees0[i]);
      }
      graft1->children()[2]->refine();
      REQUIRE(tree1.children()[7]->info().find_neighbor(5).address() == graft1->children()[2]->children()[0]);
      for (int i = 0; i < 4; ++i) {
        hexed::Tree* child = graft1->children()[2]->children()[i];
        REQUIRE(child->info().find_neighbor(0).address() == tree1.children()[7]);
      }
      graft1->children()[2]->unrefine(1);
      tree1.children()[7]->refine(1);
      REQUIRE(tree1.children()[7]->unique_children()[1]->info().find_neighbor(5).address()
              == graft1->children()[2]->unique_children()[0]);
      for (int i_child = 0; i_child < 2; ++i_child) {
        REQUIRE_THAT(tree1.children()[7]->unique_children()[i_child]->info().find_neighbors(5),
                     Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
          graft1->children()[2]->unique_children()[0],
          graft1->children()[2]->unique_children()[1],
        }));
        REQUIRE_THAT(graft1->children()[2]->unique_children()[i_child]->info().find_neighbors(0),
                     Catch::Matchers::RangeEquals(tree1.children()[7]->unique_children()));
      }
      trees0 = {
        graft1->children()[2]->unique_children()[0],
        graft1->children()[2]->unique_children()[1],
        graft1->children()[2]->unique_children()[0],
        graft1->children()[2]->unique_children()[1],
      };
      trees1 = {
        tree1.children()[7]->unique_children()[0],
        tree1.children()[7]->unique_children()[1],
        tree1.children()[7]->unique_children()[0],
        tree1.children()[7]->unique_children()[1],
      };
      std::vector<hexed::Tree::Connection_neighbors> cns {
        tree1.children()[7]->unique_children()[0]->info().find_connection_neighbors(5),
        tree1.children()[7]->unique_children()[1]->info().find_connection_neighbors(5),
        graft1->children()[2]->unique_children()[0]->info().find_connection_neighbors(0),
        graft1->children()[2]->unique_children()[1]->info().find_connection_neighbors(0),
      };
      for (auto cn : cns) {
        REQUIRE(cn.direction == hexed::Connection_direction{{0, 2}, {0, 1}});
        REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(trees0));
        REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(trees1));
      }
    }
    SECTION("different dims, rotated") {
      hexed::Tree& tree1 = container3.create(.9);
      hexed::Tree* graft1 = tree1.graft(hexed::Array<int>::make(1, 3, 2), hexed::Array<hexed::Int>::make(-1, 4, 4));
      tree1.connect({graft1, &tree1}, {{0, 2}, {1, 1}, 1});
      REQUIRE(graft1->info().find_neighbor(1).address() == &tree1);
      REQUIRE(tree1.info().find_neighbor(5).address() == graft1);
      tree1.refine();
      graft1->refine();
      std::vector<hexed::Tree*> trees0 {
        graft1->children()[4],
        graft1->children()[5],
        graft1->children()[6],
        graft1->children()[7],
      };
      std::vector<hexed::Tree*> trees1 {
        tree1.children()[5],
        tree1.children()[7],
        tree1.children()[1],
        tree1.children()[3],
      };
      for (int i = 0; i < 4; ++i) {
        REQUIRE(trees0[i]->info().find_neighbor(1).address() == trees1[i]);
        REQUIRE(trees1[i]->info().find_neighbor(5).address() == trees0[i]);
      }
      tree1.children()[3]->refine();
      graft1->children()[7]->refine(2);
      REQUIRE_THAT(graft1->children()[7]->unique_children()[0]->info().find_neighbors(1),
        Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
          tree1.children()[3]->children()[1],
          tree1.children()[3]->children()[5],
        }
      ));
    }
    SECTION("multiple graft") {
      hexed::Tree* tree = &container3.create(.9);
      hexed::Tree* graft0 = tree->graft(hexed::Array<int>::make(2, 2, 2), hexed::Array<hexed::Int>::make(0, -1, -1));
      hexed::Tree* graft1 = tree->graft(hexed::Array<int>::make(2, 2, 2), hexed::Array<hexed::Int>::make(1, -1, -1));
      std::array<std::vector<hexed::Tree*>, 2> to_connect;
      to_connect[0] = {graft0, graft0, graft1, graft1};
      to_connect[1].resize(4, tree);
      tree->connect(to_connect, {{2, 1}, {1, 0}});
      if (hexed::world_size() >= 4) {
        if (hexed::world_rank() == 0) {
          hexed::Tree::Address fake_parent = graft0->info()->fake_parent(5);
          container3.send(*graft0, 1);
          container3.send(fake_parent, 2);
          container3.send(*tree, 3);
          container3.send(*graft1, 1);
          hexed::world_barrier();
          hexed::world_barrier();
          graft0 = &container3.recv(1);
          hexed::world_barrier();
          container3.recv(2);
          hexed::world_barrier();
          tree = &container3.recv(3);
          hexed::world_barrier();
          graft1 = &container3.recv(1);
        } else if (hexed::world_rank() == 1) {
          hexed::Tree& g0 = container3.recv(0);
          hexed::Tree& g1 = container3.recv(0);
          hexed::world_barrier();
          auto t = g0.info().find_neighbor(5);
          REQUIRE(t);
          REQUIRE_THAT(t->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{0, 0, 0}));
          REQUIRE_THAT(t->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, 0, 0}));
          REQUIRE_THAT(g1.info().find_neighbors(5), Catch::Matchers::RangeEquals(std::vector<hexed::Tree::Info>{t}));
          hexed::world_barrier();
          container3.send(g0, 0);
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
          container3.send(g1, 0);
        } else if (hexed::world_rank() == 2) {
          hexed::Tree& fake_parent = container3.recv(0);
          hexed::world_barrier();
          REQUIRE(fake_parent.info().children()[0].info()->fake_parent(5) == &fake_parent);
          hexed::world_barrier();
          hexed::world_barrier();
          container3.send(fake_parent, 0);
          hexed::world_barrier();
          hexed::world_barrier();
        } else if (hexed::world_rank() == 3) {
          hexed::Tree& t = container3.recv(0);
          hexed::world_barrier();
          auto neighbors = t.info().find_neighbors(2);
          REQUIRE(neighbors.size() == 2);
          REQUIRE_THAT(neighbors[0]->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{2, 2, 2}));
          REQUIRE_THAT(neighbors[1]->ref_level(), Catch::Matchers::RangeEquals(std::vector<int>{2, 2, 2}));
          REQUIRE_THAT(neighbors[0]->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{0, -1, -1}));
          REQUIRE_THAT(neighbors[1]->coords(), Catch::Matchers::RangeEquals(std::vector<hexed::Int>{1, -1, -1}));
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
          container3.send(t, 0);
          hexed::world_barrier();
        } else {
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
          hexed::world_barrier();
        }
      }
      REQUIRE(tree->info().find_neighbor(2).address() == graft0);
      REQUIRE(graft0->info().find_neighbor(5).address() == tree);
      REQUIRE(graft1->info().find_neighbor(5).address() == tree);
      REQUIRE_THAT(tree->info().find_neighbors(2),
                   Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0, graft1}));
      SECTION("multiple graft addressing") {
        hexed::Tree::Address addr(*graft0);
        auto info = addr.info();
        REQUIRE(info->fake_parent(5));
        for (int i = 0; i < 6; ++i) if (i != 5) REQUIRE(!info->fake_parent(i));
        auto info1 = info->fake_parent(5).info();
        REQUIRE(info1->connection(5).trees[1] == tree);
        REQUIRE_THAT(info1->connection(5).trees[0].local().unique_children(),
                     Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{graft0, graft1}));
        REQUIRE(info1->connection(5).direction == hexed::Connection_direction{{2, 1}, {1, 0}});
      }
      graft1->refine();
      tree->refine();
      for (hexed::Tree* c : graft1->children()) c->refine();
      for (hexed::Tree* c : tree->children()) c->refine();
      REQUIRE_THAT(tree->children()[4]->children()[1]->info().find_neighbors(2),
                   Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{
        graft1->children()[3]->children()[1],
        graft1->children()[3]->children()[5],
      }));
      REQUIRE_THAT(graft1->children()[3]->children()[5]->info().find_neighbors(5),
                   Catch::Matchers::RangeEquals(std::vector<hexed::Tree*>{tree->children()[4]->children()[1]}));
      std::vector<hexed::Tree*> trees0 {
        graft1->children()[3]->children()[1],
        graft1->children()[3]->children()[1],
        graft1->children()[3]->children()[5],
        graft1->children()[3]->children()[5],
      };
      std::vector<hexed::Tree*> trees1(4, tree->children()[4]->children()[1]);
      auto cn = graft1->children()[3]->children()[5]->info().find_connection_neighbors(5);
      REQUIRE_THAT(cn.trees[0], Catch::Matchers::RangeEquals(trees0));
      REQUIRE_THAT(cn.trees[1], Catch::Matchers::RangeEquals(trees1));
    }

    SECTION("thorough ordering test") {
      hexed::Tree& tree = container3.create(1.);
      tree.refine();
      for (int i_dim = 0; i_dim < 3; ++i_dim) for (bool i_sign : {0, 1}) {
        for (int j_dim = 0; j_dim < 3; ++j_dim) for (bool j_sign : {0, 1}) {
          if (i_dim != j_dim || i_sign != j_sign) {
            for (int rotate = -3; rotate < 3; ++rotate) {
              hexed::Tree* graft = tree.graft(hexed::Array<int>::make(0, 0, 0),
                                              hexed::Array<hexed::Int>::make(0, 0, 0));
              graft->refine();
              hexed::Connection_direction dir {{i_dim, j_dim}, {i_sign, j_sign}, rotate};
              tree.connect({std::vector<hexed::Tree*>(4, &tree), std::vector<hexed::Tree*>(4, graft)}, dir);
              auto inds = hexed::vertex_inds(3, dir);
              for (int i = 0; i < 4; ++i) {
                REQUIRE(tree.children()[inds[0][i]]->info().find_neighbor(dir.i_face(0)).address()
                        == graft->children()[inds[1][i]]);
                REQUIRE(graft->children()[inds[1][i]]->info().find_neighbor(dir.i_face(1)).address()
                        == tree.children()[inds[0][i]]);
              }
              container3.delete_grafts();
            }
          }
        }
      }
    }
  }

  SECTION("indexing and writing") {
    hexed::Tree::Container container_orig(3);
    hexed::Tree::Container container_copy(3);
    if (hexed::world_rank() == 0) {
      hexed::Tree& tree = container_orig.create(.6, hexed::Mat<3>{-.1, -.2, -.3});
      container_orig.update_indices();
      tree.refine();
      tree.children()[1]->refine(1);
      tree.children()[1]->unique_children()[0]->refine(2);
      container_orig.update_indices();
      REQUIRE(tree.total_index() == 0);
      REQUIRE(tree.n_total() == 13);
      REQUIRE(tree.children()[0]->total_index() == 1);
      REQUIRE(tree.children()[0]->n_total() == 1);
      REQUIRE(tree.children()[1]->total_index() == 2);
      REQUIRE(tree.children()[1]->n_total() == 5);
      REQUIRE(tree.children()[1]->unique_children()[0]->total_index() == 3);
      REQUIRE(tree.children()[1]->unique_children()[0]->n_total() == 3);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[0]->total_index() == 4);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[0]->n_total() == 1);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[1]->total_index() == 5);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[1]->n_total() == 1);
      REQUIRE(tree.children()[1]->unique_children()[1]->total_index() == 6);
      REQUIRE(tree.children()[1]->unique_children()[1]->n_total() == 1);
      REQUIRE(tree.children()[2]->total_index() == 7);
      REQUIRE(tree.children()[2]->n_total() == 1);
      REQUIRE(tree.children()[3]->total_index() == 8);
      REQUIRE(tree.children()[3]->n_total() == 1);
      REQUIRE(tree.children()[7]->total_index() == 12);
      REQUIRE(tree.children()[7]->n_total() == 1);
      hexed::Tree* graft0 = tree.children()[1]->unique_children()[0]->graft(hexed::Array<int>::make(1, 1, 2),
                                                                            hexed::Array<hexed::Int>::make(-2, 0, 2));
      hexed::Tree* graft1 = tree.children()[1]->unique_children()[0]->graft(hexed::Array<int>::make(1, 1, 2),
                                                                            hexed::Array<hexed::Int>::make(-2, 0, 3));
      hexed::Tree* graft2 = graft0->graft(hexed::Array<int>::make(1, 3, 1), hexed::Array<hexed::Int>::make(-4, 0, 1));
      hexed::Tree* child = tree.children()[1]->unique_children()[0];
      std::array<std::vector<hexed::Tree*>, 2> trees;
      trees[0] = {graft0, graft1, graft0, graft1};
      trees[1] = std::vector<hexed::Tree*>(4, child);
      tree.connect(trees, {{0, 0}, {1, 0}});
      tree.connect({graft2, graft0}, {{0, 0}, {1, 0}});
      tree.connect({graft1, graft0}, {{2, 2}, {0, 1}});
      graft2->refine();
      trees[0] = {graft2->children()[2], graft2->children()[3], graft2->children()[6], graft2->children()[7]};
      trees[1] = {tree.children()[2], tree.children()[3], tree.children()[2], tree.children()[3]};
      tree.connect(trees, {{1, 0}, {1, 0}, -1});
      container_orig.update_indices();
      REQUIRE(graft0->is_root());
      REQUIRE(graft2->children()[2]->info().find_neighbor(3).address() == tree.children()[3]);
      REQUIRE(graft2->children()[3]->info().find_neighbor(3).address() == tree.children()[3]);
      REQUIRE(graft2->children()[6]->info().find_neighbor(3).address() == tree.children()[2]);
      REQUIRE(graft2->children()[7]->info().find_neighbor(3).address() == tree.children()[2]);
      container_orig.visualize("default", "original_tree");

      REQUIRE(tree.total_index() == 0);
      REQUIRE(tree.n_total() == 24);
      REQUIRE(tree.children()[0]->total_index() == 1);
      REQUIRE(tree.children()[0]->n_total() == 1);
      REQUIRE(tree.children()[1]->total_index() == 2);
      REQUIRE(tree.children()[1]->n_total() == 16);
      REQUIRE(tree.children()[1]->unique_children()[0]->total_index() == 3);
      REQUIRE(tree.children()[1]->unique_children()[0]->n_total() == 14);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[0]->total_index() == 4);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[0]->n_total() == 1);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[1]->total_index() == 5);
      REQUIRE(tree.children()[1]->unique_children()[0]->unique_children()[1]->n_total() == 1);
      REQUIRE(graft0->total_index() == 6);
      REQUIRE(graft0->n_total() == 11);
      REQUIRE(graft1->total_index() == 7);
      REQUIRE(graft1->n_total() == 10);
      REQUIRE(graft2->total_index() == 8);
      REQUIRE(graft2->n_total() == 9);
      REQUIRE(graft2->children()[5]->total_index() == 14);
      REQUIRE(graft2->children()[5]->n_total() == 1);
      REQUIRE(tree.children()[1]->unique_children()[1]->total_index() == 17);
      REQUIRE(tree.children()[1]->unique_children()[1]->n_total() == 1);
      REQUIRE(tree.children()[2]->total_index() == 18);
      REQUIRE(tree.children()[2]->n_total() == 1);
      REQUIRE(tree.children()[3]->total_index() == 19);
      REQUIRE(tree.children()[3]->n_total() == 1);
      REQUIRE(tree.children()[7]->total_index() == 23);
      REQUIRE(tree.children()[7]->n_total() == 1);
      REQUIRE(container_orig.find_index(0) == &tree);
      REQUIRE(container_orig.find_index(5) == tree.children()[1]->unique_children()[0]->unique_children()[1]);
      REQUIRE(container_orig.find_index(2) == tree.children()[1]);
      REQUIRE(container_orig.find_index(5) == tree.children()[1]->unique_children()[0]->unique_children()[1]);
      REQUIRE(container_orig.find_index(7) == graft1);
      REQUIRE(container_orig.find_index(24) == nullptr);
      tree.children()[2]->set_status(3);

      if (hexed::world_size() > 0) container_orig.send(*tree.children()[1], 1);
      container_orig.write("test");
      hexed::Tree::Container container_copy(3);
      container_copy.read("test");
      if (hexed::world_size() > 0) container_copy.recv(1);
      hexed::Tree& tree_copy = container_copy.front();
      container_copy.visualize("default", "reconstructed_tree");
      REQUIRE(tree_copy.n_dim == 3);
      REQUIRE(tree_copy.nominal_size() == Catch::Approx(.6));
      REQUIRE_THAT(tree_copy.origin(), Catch::Matchers::RangeEquals(hexed::Mat<3>{-.1, -.2, -.3},
                                                                    hexed::math::Approx_equal()));
      auto graft_copy0 = tree_copy.children()[1]->unique_children()[0]->info().find_neighbor(0);
      REQUIRE(graft_copy0);
      auto graft_copy1 = graft_copy0.find_neighbor(5);
      REQUIRE(graft_copy1);
      auto graft_copy2 = graft_copy0.find_neighbor(0).parent().info();
      REQUIRE(graft_copy2);
      REQUIRE(graft_copy0->ref_level().equal(graft0->anisotropic_refinement_level()));
      REQUIRE(graft_copy1->ref_level().equal(graft1->anisotropic_refinement_level()));
      REQUIRE(graft_copy2->ref_level().equal(graft2->anisotropic_refinement_level()));
      REQUIRE(graft_copy0->coords().equal(graft0->coordinates()));
      REQUIRE(graft_copy1->coords().equal(graft1->coordinates()));
      REQUIRE(graft_copy2->coords().equal(graft2->coordinates()));
      REQUIRE(graft_copy0.address().local().is_root());
      REQUIRE(graft_copy2.children()[2].info().find_neighbor(3).address() == tree_copy.children()[3]);
      REQUIRE(graft_copy2.children()[3].info().find_neighbor(3).address() == tree_copy.children()[3]);
      REQUIRE(graft_copy2.children()[6].info().find_neighbor(3).address() == tree_copy.children()[2]);
      REQUIRE(graft_copy2.children()[7].info().find_neighbor(3).address() == tree_copy.children()[2]);

      REQUIRE(tree_copy.total_index() == 0);
      REQUIRE(tree_copy.n_total() == 24);
      REQUIRE(tree_copy.children()[0]->total_index() == 1);
      REQUIRE(tree_copy.children()[0]->n_total() == 1);
      REQUIRE(tree_copy.children()[1]->total_index() == 2);
      REQUIRE(tree_copy.children()[1]->n_total() == 16);
      REQUIRE(tree_copy.children()[1]->unique_children()[0]->total_index() == 3);
      REQUIRE(tree_copy.children()[1]->unique_children()[0]->n_total() == 14);
      REQUIRE(tree_copy.children()[1]->unique_children()[0]->unique_children()[0]->total_index() == 4);
      REQUIRE(tree_copy.children()[1]->unique_children()[0]->unique_children()[0]->n_total() == 1);
      REQUIRE(tree_copy.children()[1]->unique_children()[0]->unique_children()[1]->total_index() == 5);
      REQUIRE(tree_copy.children()[1]->unique_children()[0]->unique_children()[1]->n_total() == 1);
      REQUIRE(graft_copy0->total_index() == 6);
      REQUIRE(graft_copy0->n_total() == 11);
      REQUIRE(graft_copy1->total_index() == 7);
      REQUIRE(graft_copy1->n_total() == 10);
      REQUIRE(graft_copy2->total_index() == 8);
      REQUIRE(graft_copy2->n_total() == 9);
      REQUIRE(graft_copy2.children()[5].info()->total_index() == 14);
      REQUIRE(graft_copy2.children()[5].info()->n_total() == 1);
      REQUIRE(tree_copy.children()[1]->unique_children()[1]->total_index() == 17);
      REQUIRE(tree_copy.children()[1]->unique_children()[1]->n_total() == 1);
      REQUIRE(tree_copy.children()[2]->total_index() == 18);
      REQUIRE(tree_copy.children()[2]->n_total() == 1);
      REQUIRE(tree_copy.children()[3]->total_index() == 19);
      REQUIRE(tree_copy.children()[3]->n_total() == 1);
      REQUIRE(tree_copy.children()[7]->total_index() == 23);
      REQUIRE(tree_copy.children()[7]->n_total() == 1);
      REQUIRE(tree_copy.children()[2]->get_status() == 3);
      REQUIRE(tree_copy.children()[3]->get_status() == hexed::Tree::unprocessed);
    } else if (hexed::world_rank() == 1) {
      container_orig.recv(0);
      container_orig.write("test");
      container_copy.read("test");
      container_copy.send(container_copy.front(), 0);
    } else {
      container_orig.write("test");
      container_copy.read("test");
    }
  }
}
