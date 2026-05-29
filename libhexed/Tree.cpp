#include <queue>
#include <hexed/Tree.hpp>
#include <hexed/Row_index.hpp>
#include <hexed/Printer.hpp>
#include <hexed/hdf5_utils.hpp>

namespace hexed {

typedef Tree* Treestar;
typedef signed char Schar;
typedef unsigned char Uchar;

auto lock_maybe_shared = MPI_LOCK_EXCLUSIVE;

int rma_size(int n_dim) {
  return sizeof(Treestar) // local address
         + (2 + math::pow(2, n_dim) + 6*n_dim)*(sizeof(int) + sizeof(Mpi_ptr)) // parent, child, connection addresses
         + n_dim*(sizeof(int) + sizeof(Int)) // ref level and coords
         + 2*sizeof(int) // status and target rank
         + 3*sizeof(Int) // element index, total index, and n total
         + 5*2*n_dim*sizeof(Schar) // connection directions
         + sizeof(Uchar) // desired refinement and graft status
  ;
}

int n_Mpi_ptr(int n_dim) {
  return (2 + math::pow(2, n_dim) + 6*n_dim);
}

int start_Treestar(int n_dim) {
  return 0;
}

int start_Mpi_ptr(int n_dim) {
  return sizeof(Tree*);
}

int start_Int(int n_dim) {
  return start_Mpi_ptr(n_dim) + n_Mpi_ptr(n_dim)*sizeof(Mpi_ptr);
}

int start_int(int n_dim) {
  return start_Int(n_dim) + (n_dim + 3)*sizeof(Int);
}

int start_Schar(int n_dim) {
  return start_int(n_dim) + (4 + math::pow(2, n_dim) + 7*n_dim)*sizeof(int);
}

int start_Uchar(int n_dim) {
  return start_Schar(n_dim) + 2*n_dim*5*sizeof(Schar);
}

#define DEFINE_PACKING(data_t) \
  data_t get_packed_##data_t(const std::byte* data, int n_dim, int index) { \
    data_t result; \
    std::memcpy(&result, data + start_##data_t(n_dim) + index*sizeof(data_t), sizeof(data_t)); \
    return result; \
  } \
  void put_packed_##data_t(std::byte* data, int n_dim, int index, data_t value) { \
    std::memcpy(data + start_##data_t(n_dim) + index*sizeof(data_t), &value, sizeof(data_t)); \
  }
DEFINE_PACKING(Treestar)
DEFINE_PACKING(Mpi_ptr)
DEFINE_PACKING(Int)
DEFINE_PACKING(int)
DEFINE_PACKING(Schar);
DEFINE_PACKING(Uchar);
#undef DEFINE_PACKING

Tree::Connection read_connection(int n_dim, std::byte* data, int i_face) {
  Tree::Connection con;
  for (int i_side = 0; i_side < 2; ++i_side) {
    int rank = get_packed_int(data, n_dim, n_dim + 2 + math::pow(2, n_dim) + 2*i_face + i_side);
    Mpi_ptr ptr = get_packed_Mpi_ptr(data, n_dim, 2 + math::pow(2, n_dim) + 2*i_face + i_side);
    con.trees[i_side] = Tree::Address(n_dim, rank, ptr);
    con.direction.i_dim[i_side] = get_packed_Schar(data, n_dim, 5*i_face + i_side);
    con.direction.face_sign[i_side] = get_packed_Schar(data, n_dim, 5*i_face + 2 + i_side);
    con.direction.rotate = get_packed_Schar(data, n_dim, 5*i_face + 4);
  }
  return con;
}

void write_connection(int n_dim, std::byte* data, int i_face, Tree::Connection con) {
  for (int i_side = 0; i_side < 2; ++i_side) {
    put_packed_int(data, n_dim, n_dim + 2 + math::pow(2, n_dim) + 2*i_face + i_side,
                   con.trees[i_side].rank());
    put_packed_Mpi_ptr(data, n_dim, 2 + math::pow(2, n_dim) + 2*i_face + i_side, con.trees[i_side].remote());
    put_packed_Schar(data, n_dim, 5*i_face + i_side, con.direction.i_dim[i_side]);
    put_packed_Schar(data, n_dim, 5*i_face + 2 + i_side, con.direction.face_sign[i_side]);
    put_packed_Schar(data, n_dim, 5*i_face + 4, con.direction.rotate);
  }
}

Tree::Address::Address() : _n_dim{0}, _rank{world_rank()}, _local{nullptr}, _remote{mpi_nullptr} {}
Tree::Address::Address(Tree& t) : _n_dim{t.n_dim}, _rank{world_rank()}, _local{&t}, _remote{t._mpi_ptr} {}

Tree::Address::Address(int n_dim, int rank, Mpi_ptr ptr) : _n_dim{n_dim}, _rank{rank}, _local{nullptr}, _remote{ptr} {
  if (_rank == world_rank() && _remote != mpi_nullptr) {
    int sz = sizeof(Tree*);
    std::vector<std::byte> data(sz);
    #if HEXED_USE_MPI
    #pragma omp critical(hexed_tree)
    {
      MPI_Win_lock(lock_maybe_shared, _rank, 0, Mpi::dynamic_window());
      MPI_Get(data.data(), sz, MPI_BYTE, _rank, _remote, sz, MPI_BYTE, Mpi::dynamic_window());
      MPI_Win_unlock(_rank, Mpi::dynamic_window());
    }
    #else
    std::memcpy(data.data(), reinterpret_cast<std::byte*>(_remote), sz);
    #endif
    _local = get_packed_Treestar(data.data(), n_dim, 0);
  }
}

Tree::Info Tree::Address::info() {
  Info i;
  i._address = *this;
  if (_remote == mpi_nullptr) return i;
  if (_rank == world_rank()) {
    HEXED_ASSERT(_local, "Local pointer should be available.")
    i._reader = Reader(_n_dim, _local->_storage.data());
  } else {
    #if HEXED_USE_MPI
    int sz = rma_size(_n_dim);
    i._reader = Reader(_n_dim, new std::byte [sz]);
    i._owns = true;
    #pragma omp critical(hexed_tree)
    {
      MPI_Win_lock(lock_maybe_shared, _rank, 0, Mpi::dynamic_window());
      MPI_Get(i._reader.data(), sz, MPI_BYTE, _rank, _remote, sz, MPI_BYTE, Mpi::dynamic_window());
      MPI_Win_unlock(_rank, Mpi::dynamic_window());
    }
    #else
    HEXED_THROW("Remote addresses require MPI.")
    #endif
  }
  return i;
}

Tree::Info::Info(const Tree::Info& that) {
  *this = that;
}

Tree::Info::Info(Tree::Info&& that) {
  *this = std::move(that);
}

Tree::Info& Tree::Info::operator=(const Info& that) {
  _address = that._address;
  _free();
  if (that._owns) {
    int nd = that._reader.n_dim();
    int sz = rma_size(nd);
    _reader = Reader(nd, new std::byte [sz]);
    std::memcpy(_reader.data(), that._reader.data(), sz);
  } else {
    _reader = that._reader;
  }
  _owns = that._owns;
  return *this;
}

Tree::Info& Tree::Info::operator=(Info&& that) {
  _address = that._address;
  _free();
  _reader = that._reader;
  _owns = that._owns;
  that._owns = false;
  return *this;
}

Tree::Info::~Info() {
  _free();
}

Tree::Info Tree::Info::real_parent() {
  Info p = _reader.any_parent().info();
  if (p) if (p->is_fake()) return p.real_parent();
  return p;
}

Tree::Info Tree::Info::real_graft_child() {
  Info c = _reader.graft_child().info();
  if (c) if (c->is_fake()) return c.real_graft_child();
  return c;
}

Tree& Tree::Address::local() {
  HEXED_ASSERT(_remote, "`Address` is null.")
  HEXED_ASSERT(_local, "`Address` is remote.")
  return *_local;
}

bool Tree::Address::is_local() const {
  return _remote != mpi_nullptr && _rank == world_rank();
}

Tree::Address::operator bool() const {
  return _remote != mpi_nullptr;
}

bool operator==(const Tree::Address addr0, const Tree::Address addr1) {
  return addr0._rank == addr1._rank && addr0._local == addr1._local && addr0._remote == addr1._remote;
}

bool operator==(const Tree::Address addr, const Tree* ptr) {return addr._local == ptr;}
bool operator==(const Tree* ptr, const Tree::Address addr) {return addr == ptr;}
bool operator==(const Tree::Info& info0, const Tree::Info& info1) {return info0.address() == info1.address();}
bool operator==(const Tree::Info& info, const Tree* ptr) {return info.address() == ptr;}
bool operator==(const Tree* ptr, const Tree::Info& info) {return info == ptr;}
bool operator==(const Tree::Info& info, const Tree::Address addr) {return info.address() == addr;}
bool operator==(const Tree::Address addr, const Tree::Info& info) {return info == addr;}
bool operator!=(const Tree::Address addr0, const Tree::Address addr1) {return !(addr0 == addr1);}
bool operator!=(const Tree::Address addr, const Tree* ptr) {return !(addr == ptr);}
bool operator!=(const Tree* ptr, const Tree::Address addr) {return !(ptr == addr);}
bool operator!=(const Tree::Info& info0, const Tree::Info& info1) {return !(info0 == info1);}
bool operator!=(const Tree::Info& info, const Tree* ptr) {return !(info == ptr);}
bool operator!=(const Tree* ptr, const Tree::Info& info) {return !(ptr == info);}
bool operator!=(const Tree::Info& info, const Tree::Address addr) {return !(info == addr);}
bool operator!=(const Tree::Address addr, const Tree::Info& info) {return !(addr == info);}

bool Tree::Info::is_leaf() {
  return !_reader.child_addr(0);
}

std::vector<Tree::Address> Tree::Info::children() {
  std::vector<Address> c;
  if (!is_leaf()) {
    for (int i_child = 0; i_child < math::pow(2, _reader.n_dim()); ++i_child) {
      c.push_back(_reader.child_addr(i_child));
    }
  }
  return c;
}

std::vector<Tree::Address> Tree::Info::unique_children() {
  std::vector<Address> uc;
  for (int i_child = 0; i_child < math::pow(2, _reader.n_dim()); ++i_child) {
    Address child = _reader.child_addr(i_child);
    if (child && std::none_of(uc.begin(), uc.end(), [child](Address c){return c == child;})) uc.push_back(child);
  }
  return uc;
}

bool Tree::Info::is_graft() {
  return root()->is_graft_root();
}

Tree::Info Tree::Info::root() {
  if (parent() && !_reader.is_graft_root()) return parent().info().root();
  return *this;
}

bool Tree::Info::is_refined(int i_dim) {
  return _reader.child_addr(0) != _reader.child_addr(math::stride(_reader.n_dim(), 2, i_dim));
}

Tree::Info Tree::Info::find_neighbor(Array<int> direction) {
  HEXED_ASSERT(direction.size() >= n_dim(), "`direction` has too few elements")
  return _neighbor(direction).neighbor;
}

Tree::Info Tree::Info::find_neighbor(int i_face) {
  return find_neighbor(get_direction(i_face, n_dim()));
}

std::vector<Tree::Info> Tree::Info::find_neighbors(Array<int> direction) {
  HEXED_ASSERT(direction.size() >= n_dim(), "`direction` has too few elements.")
  std::vector<Info> neighbs;
  // start by finding some leaf neighbor
  auto result = _neighbor(direction);
  if (result.neighbor) {
    int i_face = (direction.abs().sum() == 1) ? result.trans.dir.i_face(!result.trans.i_side) : -1;
    // find a neighbor, not necessarily a leaf, with refinement level not exceeding that of this
    while (_compare_ref_level(*this, result.neighbor, result.trans) == 0) {
      result.neighbor = result.neighbor._find_parent(i_face);
    }
    HEXED_ASSERT(result.neighbor, "Root appears not to satisfy ref level bounds.")
    // find all the leaf descendents of that neighbor which are neighbors of this
    Array<int> bias({n_dim()});
    for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
      bias[i_dim] = result.direction[i_dim] == 0 ? -1 : result.direction[i_dim] < 0;
    }
    result.neighbor._add_extremal_levels(neighbs, result.ref_level, result.coords, bias);
    // if neighbor is of lower ref level, add the one neighbor
    if (neighbs.empty()) neighbs.push_back(result.neighbor);
  }
  return neighbs;
}

std::vector<Tree::Info> Tree::Info::find_neighbors(int i_face) {
  return find_neighbors(get_direction(i_face, n_dim()));
}

Tree::Connection_neighbors Tree::Info::find_connection_neighbors(int i_face) {
  Connection_neighbors neighbors;
  auto result = _neighbor(get_direction(i_face, n_dim()));
  HEXED_ASSERT(result.neighbor, "No neighbors on requested face.")
  Tree::Info search_roots [2] {*this, result.neighbor};
  Array<int> rl({2, n_dim()});
  Array<Int> c({2, n_dim()});
  for (int i_side = 0; i_side < 2; ++i_side) {
    rl(i_side) = search_roots[i_side]->ref_level();
    c(i_side) = search_roots[i_side]->coords();
  }
  int compare;
  while ((compare = _compare_ref_level(search_roots[0], search_roots[1],
                                       result.trans)) != 2) {
    int i_fake_face = result.trans.dir.i_face(result.trans.i_side == compare);
    search_roots[!compare] = search_roots[!compare]._find_parent(i_fake_face);
  }
  for (bool decrease_rl = true; decrease_rl;) {
    HEXED_ASSERT(rl.extreme(0) >= 0, "negative refinement level")
    // equalize refinement levels so that they are equivalent on both sides of the connection
    for (int i_side = 0; i_side < 2; ++i_side) {
      _Transformation trans = result.trans;
      Array<int> that_rl = rl(!i_side).copy();
      if (trans.used) {
        if (!i_side) trans.reverse();
        that_rl = trans.transform(that_rl);
      }
      for (int i_dim = 0; i_dim < n_dim(); ++i_dim) if (i_dim != trans.dir.i_dim[!trans.i_side]) {
        int diff = rl(i_side)[i_dim] - that_rl[i_dim];
        HEXED_ASSERT(diff < 2, "Ref level difference is too large.")
        if (diff == 1) {
          --rl(i_side)[i_dim];
          c(i_side)[i_dim] -= math::mod<Int>(c(i_side)[i_dim], 2);
          c(i_side)[i_dim] /= 2;
        }
      }
    }
    decrease_rl = false;
    // populate neighbors
    for (int i_side = 0; i_side < 2; ++i_side) {
      neighbors.trees[i_side].clear();
      neighbors.trees[i_side].resize(math::pow(2, n_dim() - 1), Address().info());
      int j_side = i_side != result.trans.i_side;
      int i_dim = result.trans.dir.i_dim[i_side];
      rl(j_side)[i_dim] = search_roots[j_side]->ref_level()[i_dim];
      c(j_side)[i_dim] = search_roots[j_side]->coords()[i_dim];
      search_roots[j_side]._assign_leaves(neighbors.trees[i_side], rl(j_side), c(j_side),
                                          i_dim, result.trans.dir.face_sign[i_side]);
      // if one of the neighbors is larger than the specified refinement level,
      // we need to try again with a lower refinement level
      for (Info n : neighbors.trees[i_side]) if (n) {
        for (int j_dim = 0; j_dim < n_dim(); ++j_dim) {
          if (n->ref_level()[j_dim] < rl(j_side)[j_dim]) {
            decrease_rl = true;
            --rl(j_side)[j_dim];
            c(j_side)[j_dim] -= math::mod<Int>(c(j_side)[j_dim], 2);
            c(j_side)[j_dim] /= 2;
          }
        }
      }
    }
  }
  for (int i_side = 0; i_side < 2; ++i_side) {
    for (Info n : neighbors.trees[i_side]) {
      HEXED_ASSERT(n, "Connection neighbor is null.")
      HEXED_ASSERT(n->element_index() >= -1, "Invalid element index\n")
    }
  }
  neighbors.direction = result.trans.dir;
  return neighbors;
}

Tree::Info Tree::Info::find_leaf(Array<int> rl, Array<Int> c, Array<int> b) {
  if (!_contains(rl, c, b)) return Address().info();
  // recursive case: if this element contains the point and has children, one of them should have the element we want
  for (Address child : unique_children()) {
    Info leaf = child.info().find_leaf(rl, c, b);
    if (leaf) return leaf;
  }
  // second base case: if the coordinates are in this element, but there are no children,
  // then this is the element we want
  return *this;
}

Tree::Info Tree::Info::find_leaf(int rl, Array<Int> c, Array<int> bias) {
  HEXED_ASSERT(c.size() >= n_dim(), "coords has too few elements")
  HEXED_ASSERT(bias.size() >= n_dim(), "`bias` has too few elements")
  return find_leaf(Array<int>::make_uniform({n_dim()}, rl), c, bias);
}

Array<int> Tree::Info::desired_refinement_level() const {
  Array<int> des_ref = _reader.ref_level();
  for (int i_dim = 0; i_dim < _reader.n_dim(); ++i_dim) des_ref[i_dim] += _reader.desired_refinement(i_dim);
  return des_ref;
}

Array<int> Tree::Info::needs_refine(bool only_elems) {
  Array<int> needs({n_dim()});
  needs = 0;
  for (int i_face = 0; i_face < 2*n_dim(); ++i_face) {
    bool check_con_neighbors = true;
    auto result = _neighbor(get_direction(i_face, n_dim()));
    int i_side = result.trans.i_side;
    result.trans.reverse();
    auto neighbors = find_neighbors(i_face);
    auto check_neighbor = [&](Info i) {
      Array<int> desired_rl_diff = result.trans.transform(i.desired_refinement_level()) - desired_refinement_level();
      Array<int> actual_rl_diff = result.trans.transform(i->ref_level()) - _reader.ref_level();
      if (!only_elems || i->element_index() >= 0) {
        for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
          needs[i_dim] = needs[i_dim] || desired_rl_diff[i_dim] > 1;
          check_con_neighbors = check_con_neighbors && (i_dim == i_face/2 || std::abs(actual_rl_diff[i_dim]) < 2);
        }
      } else {
        check_con_neighbors = false;
      }
    };
    for (auto n : neighbors) check_neighbor(n);
    if (check_con_neighbors && neighbors.size()) {
      auto con_neighbors = find_connection_neighbors(i_face);
      for (Info n : con_neighbors.trees[!i_side]) check_neighbor(n);
    }
  }
  return needs;
}

void Tree::Info::visualize(std::string format, std::string name) {
  int nd = n_dim();
  auto vis = Visualizer::create(format, nd, nd, name, {}, 0., Visualizer::block, false, 1, 2, 0, 0);
  std::vector<Int> shape(nd, 2);
  shape.insert(shape.begin(), nd);
  Array<double> pos(shape);
  for (int i_point = 0; i_point < math::pow(2, nd); ++i_point) {
    Array<Int> c = _reader.coords();
    Array<int> rl = _reader.ref_level();
    for (int i_dim = 0; i_dim < nd; ++i_dim) {
      int rc = math::row_coordinate(nd, 2, i_dim, i_point);
      pos(i_dim)[i_point] = (c[i_dim] + rc)*math::pow(.5, rl[i_dim]);
    }
  }
  vis->write_block(pos, Array<double>({}));
}

void Tree::Info::_add_extremal_levels(std::vector<Tree::Info>& add_to, Array<int> rl, Array<Int> c, Array<int> bias) {
  if (is_leaf()) {
    add_to.emplace_back(*this);
  } else {
    std::vector<Info> added;
    for (int i_child = 0; i_child < math::pow(2, n_dim()); ++i_child) {
      Info child = _reader.child_addr(i_child).info();
      bool add = true;
      for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
        Int scale0 = math::pow<Int>(2, rl[i_dim]);
        Int scale1 = math::pow<Int>(2, child->ref_level()[i_dim]);
        bool overlap = scale0*child->coords()[i_dim] < scale1*(c[i_dim] + 1)
                       && scale0*(child->coords()[i_dim] + 1) > scale1*c[i_dim];
        add = add && (bias[i_dim] == -1 || bias[i_dim] == math::row_coordinate(n_dim(), 2, i_dim, i_child))
                  && (bias[i_dim] != -1 || overlap);
      }
      add = add && std::none_of(added.begin(), added.end(), [&child](Info t){return t == child;});
      if (add) {
        added.push_back(child);
        child._add_extremal_levels(add_to, rl, c, bias);
      }
    }
  }
}

void Tree::Info::_assign_leaves(std::vector<Tree::Info>& assign_to, Array<int> rl, Array<Int> c, int i_dim, int sign) {
  for (Row_index index(n_dim(), 2, i_dim); index; ++index) {
    int i_child = index.i_qpoint(sign);
    if (is_leaf()) {
      bool assign = true;
      for (int j_dim = 0; j_dim < n_dim(); ++j_dim) {
        int row = math::row_coordinate(n_dim(), 2, j_dim, i_child);
        Int scale0 = math::pow<Int>(2, rl[j_dim]);
        Int scale1 = math::pow<Int>(2, _reader.ref_level()[j_dim]);
        assign = assign && ((_reader.coords()[j_dim] + row)*scale0 == (c[j_dim] + row)*scale1);
      }
      if (assign) assign_to[index.i_face_qpoint()] = *this;
    } else {
      _reader.child_addr(i_child).info()._assign_leaves(assign_to, rl, c, i_dim, sign);
    }
  }
}

Tree::Info Tree::Info::_find_parent(int i_face) {
  if (i_face >= 0) {
    Address fp = _reader.fake_parent(i_face);
    if (fp) return fp.info();
  }
  if (parent()) return parent().info();
  HEXED_THROW("No (real or fake) parents.") throw;
}

bool Tree::Info::_contains(Array<int> rl, Array<Int> c, Array<int> b) {
  if (!_address) return false;
  HEXED_ASSERT(rl.size() == n_dim(), "`rev_level` has wrong size")
  HEXED_ASSERT(c.size() == n_dim(), "`coords` has wrong size")
  HEXED_ASSERT(b.size() >= n_dim(), "`bias` has too few entries")
  for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
    int max_level = std::max(_reader.ref_level()[i_dim], rl[i_dim]);
    Int cell_size = math::pow<Int>(2, max_level - _reader.ref_level()[i_dim]);
    Int relative_coord = c[i_dim]*math::pow<Int>(2, max_level - rl[i_dim])
                         - b[i_dim] - _reader.coords()[i_dim]*cell_size;
    if (relative_coord < 0 || relative_coord >= cell_size) return false;
  }
  return true;
}

Tree::_Neighbor_result Tree::Info::_neighbor(Array<int> dir_arg) {
  Array<int> direction = dir_arg.copy();
  // compute the coordinates and bias which will identify the neighbor
  Array<int> bias({n_dim()});
  Array<Int> plain_coords({n_dim()});
  for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
    plain_coords[i_dim] = _reader.coords()[i_dim] + (direction[i_dim] > 0);
    bias[i_dim] = (direction[i_dim] < 0);
  }
  Tree::Info n = Address().info();
  int i_face = -1;
  for (int i_dim = 0; i_dim < n_dim(); ++i_dim) {
    if (direction[i_dim]) {
      if (i_face == -1) i_face = 2*i_dim + (direction[i_dim] > 0);
      else i_face = -2;
    }
  }
  _Transformation trans {
    .used = i_face >= 0,
    .this_root = n,
    .that_root = n,
    .dir{{i_face/2, i_face/2}, {1, 0}},
    .i_side = !(i_face%2),
  };
  Array<int> search_ref_level = _reader.ref_level();
  Array<Int> search_coords = _reader.coords();
  if (i_face >= 0) {
    Tree::Info this_root = *this;
    Tree::Info search_root = Address().info();
    Array<int> search_bias({n_dim()});
    Array<int> search_direction({n_dim()});
    while (this_root) {
      Address fp_addr = this_root->fake_parent(i_face);
      Connection face_con = this_root->connection(i_face);
      if (fp_addr) {
        this_root = fp_addr.info();
      } else if (face_con) {
        Int scale = math::pow<Int>(2, _reader.ref_level()[i_face/2] - this_root->ref_level()[i_face/2]);
        if (_reader.coords()[i_face/2] + i_face%2 != (this_root->coords()[i_face/2] + i_face%2)*scale) {
          this_root = Address().info();
          break;
        }
        auto trees = face_con.trees;
        trans.i_side = trees[1] == this_root;
        search_root = trees[!trans.i_side].info();
        trans.this_root = this_root;
        trans.that_root = search_root;
        search_coords = plain_coords;
        for (int k_dim = 0; k_dim < n_dim(); ++k_dim) {
          int rl_diff = _reader.ref_level()[k_dim] - this_root->ref_level()[k_dim];
          search_coords[k_dim] -= this_root->coords()[k_dim]*math::pow<Int>(2, rl_diff);
        }
        trans.dir = face_con.direction;
        int i_dim = trans.dir.i_dim[!trans.i_side];
        int j_dim = trans.dir.i_dim[trans.i_side];
        search_coords[j_dim] = search_coords[i_dim];
        search_coords[i_dim] = trans.dir.face_sign[!trans.i_side];
        search_ref_level = _reader.ref_level() - this_root->ref_level();
        search_ref_level[j_dim] = search_ref_level[i_dim];
        search_ref_level[i_dim] = 0;
        search_bias = 0;
        search_bias[i_dim] = trans.dir.face_sign[!trans.i_side];
        search_direction = direction;
        search_direction[j_dim] = 0;
        search_direction[i_dim] = math::sign(!trans.dir.face_sign[!trans.i_side]);
        if (trans.dir.flip_tangential()) { // implies different dims
          search_coords[j_dim] = math::pow<Int>(2, search_ref_level[j_dim]) - search_coords[j_dim] - 1;
        }
        if (n_dim() == 3) {
          int dim0 = (i_dim + 1)%3;
          int dim1 = (i_dim + 2)%3;
          int rotation_sign = math::sign(trans.dir.face_sign[!trans.i_side] != trans.dir.face_sign[0]);
          int n_rot = math::mod(trans.dir.rotate*rotation_sign, 4);
          for (int rot = 0; rot < n_rot; ++rot) {
            // achieve rotation by transposing dimensions and then inverting one of them
            // first transpose
            std::swap(search_coords[dim0], search_coords[dim1]);
            std::swap(search_bias[dim0], search_bias[dim1]);
            std::swap(search_ref_level[dim0], search_ref_level[dim1]);
            // now flip
            search_coords[dim1] = math::pow<Int>(2, search_ref_level[dim1]) - search_coords[dim1] - 1;
          }
        }
        for (int k_dim = 0; k_dim < n_dim(); ++k_dim) {
          search_coords[k_dim] += search_root->coords()[k_dim]*math::pow<Int>(2, search_ref_level[k_dim]);
        }
        search_ref_level += search_root->ref_level();
        break;
      } else {
        this_root = this_root.parent().info();
      }
    }
    if (search_root) {
      n = search_root.find_leaf(search_ref_level, search_coords, search_bias);
      if (n) {
        direction = search_direction;
        trans.used = true;
      }
    }
  }
  if (!n) {
    Tree::Info r = *this;
    do {
      r = r.parent().info();
    } while (r && !r._contains(_reader.ref_level(), plain_coords, bias));
    trans.this_root = r;
    trans.that_root = r;
    n = r.find_leaf(_reader.ref_level(), plain_coords, bias);
  }
  return {n, direction, trans, search_ref_level, search_coords};
}

// the return value can be 0, 1, or 2, indicating the following:
// 0: there is at least one dimension in which `tree0` has smaller refinement level than `tree1`
// 1: previous condition is false
//    and there is at least one dimension in which `tree1` has smaller refinement level than `tree0`
// 2: the refinement levels are equal
int Tree::Info::_compare_ref_level(Tree::Info tree0, Tree::Info tree1, Tree::_Transformation trans) {
  Array<int> rl({2, tree0.n_dim()});
  rl(0) = tree0->ref_level();
  rl(1) = tree1->ref_level();
  if (trans.used) rl(0) = trans.transform(rl(0));
  Array<int> diff = rl(0) - rl(1);
  if (trans.used) diff[trans.dir.i_dim[!trans.i_side]] = 0; //! \todo make this work for diagonal anisotropic
  if (diff.extreme(0) < 0) return 0;
  if (diff.extreme(1) > 0) return 1;
  return 2;
}

void Tree::Info::_free() {
  if (_owns) delete [] _reader.data();
  _owns = false;
}

Tree::Container::Container(int n_dim)
: _n_dim{n_dim}
, _dyn_win(rma_size(n_dim), 100*rma_size(n_dim), 10)
{}

Tree& Tree::Container::front() {
  HEXED_ASSERT(_trees.size(), "Container is empty.")
  return *_trees.begin()->second;
}

void Tree::Container::write(std::string file_name) {
  if (!_trees.empty()) {
    // create file and write global data
    hid_t file = H5Fcreate(str_cat(file_name, ".", world_rank(), ".tree.h5").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT,
                           H5P_DEFAULT);
    hdf5_utils::add_attr(file, "world_size", world_size());
    Tree& reference_tree = front();
    hdf5_utils::add_attr(file, "n_dim", _n_dim);
    hdf5_utils::add_attr(file, "root_size", reference_tree._root_sz);
    for (int i_dim = 0; i_dim < 3; ++i_dim) {
      hdf5_utils::add_attr(file, str_cat("origin", i_dim), i_dim < _n_dim ? reference_tree._orig(i_dim) : 0.);
    }
    hsize_t n_trees = 0;
    traverse([&n_trees](Tree&){++n_trees;}, [](Tree&){}, true);
    hsize_t cols = sizeof(Mpi_ptr) + rma_size(_n_dim);
    hsize_t dims [2] {n_trees, cols};
    hid_t dsp = H5Screate_simple(2, dims, nullptr);
    hid_t dset = H5Dcreate(file, "trees", H5T_NATIVE_B8, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    // write data for individual tree
    hsize_t space_dims [2] {1, cols};
    hid_t memory_space = H5Screate_simple(2, space_dims, nullptr);
    hid_t file_space = H5Dget_space(dset);
    hsize_t stride[2] {1, 1};
    hsize_t i_tree = 0;
    std::vector<std::byte> buffer(cols);
    auto write_tree = [&](Tree& tree) {
      std::memcpy(buffer.data(), &tree._mpi_ptr, sizeof(Mpi_ptr));
      std::memcpy(buffer.data() + sizeof(Mpi_ptr), tree._storage.data(), tree._storage.size());
      hsize_t offset[2] {i_tree++, 0};
      H5Sselect_hyperslab(file_space, H5S_SELECT_SET, offset, stride, space_dims, nullptr);
      H5Dwrite(dset, H5T_NATIVE_B8, memory_space, file_space, H5P_DEFAULT, buffer.data());
    };
    traverse(write_tree, [](Tree&){}, true);
    H5Sclose(dsp);
    H5Sclose(file_space);
    H5Sclose(memory_space);
    H5Dclose(dset);
    H5Fclose(file);
  }
}

void Tree::Container::read(std::string file_name) {
  file_name = str_cat(file_name, ".", world_rank(), ".tree.h5");
  int exists = std::filesystem::exists(file_name);
  int any_exists = 0;
  MPI_Reduce(&exists, &any_exists, 1, MPI_INT, MPI_LOR, 0, MPI_COMM_WORLD);
  if (world_rank() == 0) HEXED_ASSERT(any_exists, "Tree files not found.")
  if (exists) {
    // read global data
    HEXED_ASSERT(hdf5_utils::get_attr<int>(file_name, "n_dim") == _n_dim, "dimensionality mismatch")
    int ws = hdf5_utils::get_attr<int>(file_name, "world_size");
    HEXED_ASSERT(ws <= world_size(), str_cat("Not enough MPI ranks to read file (", ws, " required)."))
    double root_size = hdf5_utils::get_attr<double>(file_name, "root_size");
    Mat<3> origin {
      hdf5_utils::get_attr<double>(file_name, "origin0"),
      hdf5_utils::get_attr<double>(file_name, "origin1"),
      hdf5_utils::get_attr<double>(file_name, "origin2"),
    };
    // read tree data as it was originally represented in memory
    // (including addresses of trees when the file was written)
    hid_t file = H5Fopen((file_name).c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t dset = H5Dopen(file, "/trees", H5P_DEFAULT);
    hid_t file_space = H5Dget_space(dset);
    hsize_t dims [2];
    H5Sget_simple_extent_dims(file_space, dims, nullptr);
    hsize_t space_dims [2] {1, dims[1]};
    hid_t memory_space = H5Screate_simple(2, space_dims, nullptr);
    hsize_t stride[2] {1, 1};
    std::map<Mpi_ptr, Mpi_ptr> address_update;
    std::vector<std::byte> buffer(dims[1]);
    for (hsize_t i_tree = 0; i_tree < dims[0]; ++i_tree) {
      hsize_t offset[2] {i_tree, 0};
      H5Sselect_hyperslab(file_space, H5S_SELECT_SET, offset, stride, space_dims, nullptr);
      H5Dread(dset, H5T_NATIVE_B8, memory_space, file_space, H5P_DEFAULT, buffer.data());
      Tree& tree = create(root_size, origin);
      Mpi_ptr old_addr;
      std::memcpy(&old_addr, buffer.data(), sizeof(Mpi_ptr));
      address_update[old_addr] = tree._mpi_ptr;
      Int sz = tree._storage.size() - sizeof(Tree*);
      std::memcpy(tree._storage.data() + sizeof(Tree*), buffer.data() + sizeof(Mpi_ptr) + sizeof(Tree*), sz);
    }
    // update addresses of old trees before write to point to newly created trees
    auto process_query = [&address_update]()->bool {
      int flag;
      MPI_Status status;
      MPI_Iprobe(MPI_ANY_SOURCE, tag::container_read_query, MPI_COMM_WORLD, &flag, &status);
      if (flag) {
        Mpi_ptr addr;
        MPI_Recv(&addr, 1, MPI_AINT, status.MPI_SOURCE, tag::container_read_query, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        addr = address_update[addr];
        MPI_Send(&addr, 1, MPI_AINT, status.MPI_SOURCE, tag::container_read_reply, MPI_COMM_WORLD);
      }
      return flag;
    };
    auto send_query = [&address_update, process_query](int rank, Mpi_ptr ptr)->Mpi_ptr {
      MPI_Request req [2];
      Mpi_ptr answer;
      MPI_Isend(   &ptr, 1, MPI_AINT, rank, tag::container_read_query, MPI_COMM_WORLD, req);
      MPI_Irecv(&answer, 1, MPI_AINT, rank, tag::container_read_reply, MPI_COMM_WORLD, req + 1);
      while (process_query()) {}
      for (int flag = 0; !flag; MPI_Testall(2, req, &flag, MPI_STATUSES_IGNORE)) process_query();
      return answer;
    };
    for (auto& pair : _trees) {
      Tree& tree = *pair.second;
      // update `Address` objects
      for (int i_ptr = 0; i_ptr < n_Mpi_ptr(_n_dim); ++i_ptr) {
        Mpi_ptr ptr = get_packed_Mpi_ptr(tree._storage.data(), _n_dim, i_ptr);
        if (ptr == mpi_nullptr) continue;
        int rank = get_packed_int(tree._storage.data(), _n_dim, _n_dim + i_ptr);
        if (rank == world_rank()) {
          ptr = address_update[ptr];
        } else {
          ptr = send_query(rank, ptr);
        }
        put_packed_Mpi_ptr(tree._storage.data(), _n_dim, i_ptr, ptr);
      }
      // take ownership of `shared_ptr`s to children and grafts
      for (int i_child = 0; i_child < math::pow(2, _n_dim); ++i_child) {
        Address child_addr = tree._storage.reader().child_addr(i_child);
        if (child_addr.is_local()) {
          tree._storage.allocate_children();
          tree._storage.set_child(i_child, _trees[child_addr.remote()]);
        }
      }
      Address graft_addr = tree._storage.reader().graft_child();
      if (graft_addr.is_local()) tree._storage.set_graft_child(_trees[graft_addr.remote()]);
    }
    MPI_Request barrier_req;
    MPI_Ibarrier(MPI_COMM_WORLD, &barrier_req);
    for (int flag = 0; !flag; MPI_Test(&barrier_req, &flag, MPI_STATUS_IGNORE)) process_query();
    // delete `shared_ptr`s to trees that are owned by their (graft) parents
    for (auto it = _trees.begin(); it != _trees.end();) {
      if (it->second.use_count() > 1) it = _trees.erase(it);
      else ++it;
    }
    H5Sclose(file_space);
    H5Dclose(dset);
    H5Fclose(file);
  } else {
    MPI_Request barrier_req;
    MPI_Ibarrier(MPI_COMM_WORLD, &barrier_req);
    MPI_Wait(&barrier_req, MPI_STATUS_IGNORE);
  }
}

void Tree::Container::send(Tree::Address addr, int rank) {
  #if HEXED_USE_MPI
  auto& tree = addr.local();
  int n_dim = tree.n_dim;
  #pragma omp critical(hexed_tree)
  MPI_Send(&n_dim, 1, MPI_INT, rank, tag::container_send, MPI_COMM_WORLD);
  Array<double> data0({n_dim + 1});
  data0(0, n_dim).vector() = tree.origin();
  data0[n_dim] = tree.root_size();
  #pragma omp critical(hexed_tree)
  MPI_Send(data0.data(), data0.size(), MPI_DOUBLE, rank, tag::container_send, MPI_COMM_WORLD);
  #pragma omp critical(hexed_tree)
  MPI_Send(tree._storage.data(), tree._storage.size(), MPI_BYTE, rank, tag::container_send, MPI_COMM_WORLD);
  auto parent = tree._storage.reader().any_parent();
  for (int i_child = 0; i_child < tree._n_vert(); ++i_child) {
    auto addr = tree._storage.reader().child_addr(i_child);
    if (addr.is_local()) _trees[addr.remote()] = tree._storage.child_ptr(i_child);
  }
  std::shared_ptr<Tree> tree_ptr;
  std::vector<Address> parent_addrs {parent};
  for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
    Address addr = tree._storage.reader().fake_parent(i_face);
    if (addr != parent) parent_addrs.push_back(addr);
  }
  for (Address parent_addr : parent_addrs) if (parent_addr.is_local()) {
    auto& par = parent_addr.local();
    for (int i_child = 0; i_child < par._n_vert(); ++i_child) {
      if (par._storage.reader().child_addr(i_child) == &tree) {
        HEXED_ASSERT(par._storage.child_ptr(i_child).use_count(), "empty pointer for local child")
        tree_ptr = par._storage.child_ptr(i_child);
        par._storage.set_child(i_child, Address(tree));
      }
    }
    std::shared_ptr<Tree> gcp = par._storage.graft_child_ptr();
    if (gcp.use_count()) if (gcp.get() == &tree) {
      tree_ptr = gcp;
      par._storage.set_graft_child(tree);
    }
  }
  std::shared_ptr<Tree> gcp = tree._storage.graft_child_ptr();
  if (gcp.use_count()) {
    _trees[gcp->_mpi_ptr] = gcp;
    tree._storage.set_graft_child(Address());
    gcp.reset();
  }
  #pragma omp critical(hexed_tree)
  MPI_Send(&tree._mpi_ptr, 1, MPI_AINT, rank, tag::container_send, MPI_COMM_WORLD);
  // make sure the corresponding `Container::recv` has completed before deleting `tree`.
  #pragma omp critical(hexed_tree)
  MPI_Recv(nullptr, 0, MPI_INT, rank, tag::container_send, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  if (_trees.count(tree._mpi_ptr)) tree_ptr = _trees[tree._mpi_ptr];
  _trees.erase(tree._mpi_ptr);
  HEXED_ASSERT(tree_ptr.use_count() == 1,
               str_cat(tree_ptr.use_count() - 1, " dangling `shared_ptr`s to tree after sending."))
  #else
  HEXED_THROW("Sending trees requires MPI.")
  #endif
}

Tree& Tree::Container::recv(int rank) {
  #if HEXED_USE_MPI
  int n_dim;
  #pragma omp critical(hexed_tree)
  MPI_Recv(&n_dim, 1, MPI_INT, rank, tag::container_send, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  Array<double> data0({n_dim + 1});
  #pragma omp critical(hexed_tree)
  MPI_Recv(data0.data(), data0.size(), MPI_DOUBLE, rank, tag::container_send, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  Tree& tree = create(data0[n_dim], data0(0, n_dim).vector());
  #pragma omp critical(hexed_tree)
  MPI_Recv(tree._storage.data(), tree._storage.size(), MPI_BYTE, rank, tag::container_send, MPI_COMM_WORLD,
           MPI_STATUS_IGNORE);
  put_packed_Treestar(tree._storage.data(), n_dim, 0, &tree);
  Window_t win = Mpi::dynamic_window();
  Mpi_ptr old_addr;
  #pragma omp critical(hexed_tree)
  MPI_Recv(&old_addr, 1, MPI_AINT, rank, tag::container_send, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  Address new_addr(tree);
  int r = world_rank();
  std::vector<Mpi_ptr> to_erase;
  for (int i_child = 0; i_child < tree._n_vert(); ++i_child) {
    Address child = tree._storage.reader().child_addr(i_child);
    if (child) {
      tree._storage.allocate_children();
      if (child.is_local()) {
        std::shared_ptr<Tree> child_ptr;
        if (_trees.count(child.remote())) {
          child_ptr = _trees[child.remote()];
          to_erase.push_back(child.remote());
        } else {
          auto& child_par = child.info()->any_parent().local();
          if (child_par._storage.reader().graft_child() == child) {
            child_ptr = child_par._storage.graft_child_ptr();
          } else {
            for (int i_child = 0; i_child < tree._n_vert(); ++i_child) {
              if (child_par._storage.reader().child_addr(i_child) == child) {
                child_ptr = child_par._storage.child_ptr(i_child);
              }
            }
          }
        }
        if (tree._storage.reader().is_fake()) {
          for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
            if (child_ptr->_storage.reader().fake_parent(i_face) == Address(n_dim, rank, old_addr)) {
              child_ptr->_storage.set_fake_parent(i_face, tree);
            }
          }
        } else {
          child_ptr->_storage.set_parent(tree);
        }
        tree._storage.set_child(i_child, child_ptr);
      } else {
        #pragma omp critical(hexed_tree)
        {
          if (tree._storage.reader().is_fake()) {
            for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
              MPI_Win_lock(lock_maybe_shared, child.rank(), 0, win);
              Mpi_ptr fake_rank_addr = child.remote() + start_int(n_dim)
                                       + (n_dim + 2 + math::pow(2, n_dim) + 4*n_dim + i_face)*sizeof(int);
              Mpi_ptr fake_remote_addr = child.remote() + start_Mpi_ptr(n_dim)
                                         + (2 + math::pow(2, n_dim) + 4*n_dim + i_face)*sizeof(Mpi_ptr);
              int fake_rank;
              Mpi_ptr fake_remote;
              MPI_Get(&fake_rank, sizeof(int), MPI_BYTE, child.rank(), fake_rank_addr, sizeof(int), MPI_BYTE, win);
              MPI_Get(&fake_remote, sizeof(Mpi_ptr), MPI_BYTE, child.rank(), fake_remote_addr, sizeof(Mpi_ptr),
                      MPI_BYTE, win);
              MPI_Win_unlock(child.rank(), win);
              MPI_Win_lock(MPI_LOCK_EXCLUSIVE, child.rank(), 0, win);
              if (fake_rank == rank && fake_remote == old_addr) {
                MPI_Put(&r, sizeof(int), MPI_BYTE, child.rank(), fake_rank_addr, sizeof(int), MPI_BYTE, win);
                MPI_Put(&tree._mpi_ptr, sizeof(Mpi_ptr), MPI_BYTE, child.rank(), fake_remote_addr, sizeof(Mpi_ptr),
                        MPI_BYTE, win);
              }
              MPI_Win_unlock(child.rank(), win);
            }
          } else {
            MPI_Win_lock(MPI_LOCK_EXCLUSIVE, child.rank(), 0, win);
            Mpi_ptr target_addr = child.remote() + start_int(n_dim) + n_dim*sizeof(int);
            MPI_Put(&r, sizeof(int), MPI_BYTE, child.rank(), target_addr, sizeof(int), MPI_BYTE, win);
            target_addr = child.remote() + start_Mpi_ptr(n_dim);
            MPI_Put(&tree._mpi_ptr, sizeof(Mpi_ptr), MPI_BYTE, child.rank(), target_addr, sizeof(Mpi_ptr), MPI_BYTE,
                    win);
            MPI_Win_unlock(child.rank(), win);
          }
        }
      }
    }
  }
  for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
    Connection con = tree._storage.reader().connection(i_face);
    if (con) {
      for (int i_side = 0; i_side < 2; ++i_side) if (con.trees[i_side] == Address(n_dim, rank, old_addr)) {
        con.trees[i_side] = Address(tree);
        tree._set_connection(i_face, con);
        Address other = con.trees[!i_side];
        int j_face = con.direction.i_face(!i_side);
        if (other.is_local()) {
          other.local()._set_connection(j_face, con);
        } else {
          #pragma omp critical(hexed_tree)
          {
            MPI_Win_lock(MPI_LOCK_EXCLUSIVE, other.rank(), 0, win);
            Mpi_ptr target_addr = other.remote() + start_int(n_dim)
                                  + (n_dim + 2 + math::pow(2, n_dim) + 2*j_face + i_side)*sizeof(int);
            MPI_Put(&r, sizeof(int), MPI_BYTE, other.rank(), target_addr, sizeof(int), MPI_BYTE, win);
            target_addr = other.remote() + start_Mpi_ptr(n_dim)
                          + (2 + math::pow(2, n_dim) + 2*j_face + i_side)*sizeof(Mpi_ptr);
            Mpi_ptr remote = new_addr.remote();
            MPI_Put(&remote, sizeof(Mpi_ptr), MPI_BYTE, other.rank(), target_addr, sizeof(Mpi_ptr), MPI_BYTE, win);
            MPI_Win_unlock(other.rank(), win);
          }
        }
      }
    }
  }
  Address parent = tree._storage.reader().any_parent();
  if (parent) {
    if (tree._storage.reader().is_graft_root()) {
      if (parent.is_local()) {
        parent.local()._storage.set_graft_child(_trees[tree._mpi_ptr]);
        to_erase.push_back(tree._mpi_ptr);
      } else {
        #pragma omp critical(hexed_tree)
        {
          MPI_Win_lock(MPI_LOCK_EXCLUSIVE, parent.rank(), 0, win);
          Mpi_ptr target_addr = parent.remote() + start_int(n_dim) + (n_dim + 1)*sizeof(int);
          MPI_Put(&r, sizeof(int), MPI_BYTE, parent.rank(), target_addr, sizeof(int), MPI_BYTE, win);
          target_addr = parent.remote() + start_Mpi_ptr(n_dim) + 1*sizeof(Mpi_ptr);
          MPI_Put(&tree._mpi_ptr, sizeof(Mpi_ptr), MPI_BYTE, parent.rank(), target_addr, sizeof(Mpi_ptr), MPI_BYTE, win);
          MPI_Win_unlock(parent.rank(), win);
        }
      }
    }
  }
  Address graft_child = tree._storage.reader().graft_child();
  if (graft_child) {
    if (graft_child.is_local()) {
      tree._storage.set_graft_child(_trees[graft_child.remote()]);
      graft_child.local()._storage.set_parent(tree);
      to_erase.push_back(graft_child.remote());
    } else {
      #pragma omp critical(hexed_tree)
      {
        MPI_Win_lock(MPI_LOCK_EXCLUSIVE, graft_child.rank(), 0, win);
        Mpi_ptr target_addr = graft_child.remote() + start_int(n_dim) + n_dim*sizeof(int);
        MPI_Put(&r, sizeof(int), MPI_BYTE, graft_child.rank(), target_addr, sizeof(int), MPI_BYTE, win);
        target_addr = graft_child.remote() + start_Mpi_ptr(n_dim);
        MPI_Put(&tree._mpi_ptr, sizeof(Mpi_ptr), MPI_BYTE, graft_child.rank(), target_addr, sizeof(Mpi_ptr), MPI_BYTE,
                win);
        MPI_Win_unlock(graft_child.rank(), win);
      }
    }
  }
  std::vector<Address> parent_addrs {parent};
  for (int i_face = 0; i_face < 2*n_dim; ++i_face) parent_addrs.push_back(tree._storage.reader().fake_parent(i_face));
  for (Address parent_addr : parent_addrs) if (parent_addr) {
    auto children = parent_addr.info().children();
    for (int i_child = 0; i_child < int(children.size()); ++i_child) {
      if (children[i_child].rank() == rank && children[i_child].remote() == old_addr) {
        if (parent_addr.rank() == world_rank()) {
          parent_addr.local()._storage.set_child(i_child, _trees[tree._mpi_ptr]);
        } else {
          #pragma omp critical(hexed_tree)
          {
            MPI_Win_lock(MPI_LOCK_EXCLUSIVE, parent_addr.rank(), 0, win);
            Mpi_ptr target_addr = parent_addr.remote() + start_int(n_dim) + (n_dim + 2 + i_child)*sizeof(int);
            MPI_Put(&r, sizeof(int), MPI_BYTE, parent_addr.rank(), target_addr, sizeof(int), MPI_BYTE, win);
            target_addr = parent_addr.remote() + start_Mpi_ptr(n_dim) + (2 + i_child)*sizeof(Mpi_ptr);
            MPI_Put(&tree._mpi_ptr, sizeof(Mpi_ptr), MPI_BYTE, parent_addr.rank(), target_addr, sizeof(Mpi_ptr), MPI_BYTE,
                    win);
            MPI_Win_unlock(parent_addr.rank(), win);
          }
        }
      }
    }
    if (parent_addr.is_local()) to_erase.push_back(tree._mpi_ptr);
  }
  for (Mpi_ptr ptr : to_erase) _trees.erase(ptr);
  #pragma omp critical(hexed_tree)
  MPI_Send(nullptr, 0, MPI_INT, rank, tag::container_send, MPI_COMM_WORLD); // let the other rank know we're done
  return tree;
  #else
  HEXED_THROW("Sending trees requires MPI.") throw;
  #endif
}

Array<int> Tree::Reader::ref_level() const {
  Array<int> ref_level({_n_dim});
  std::memcpy(ref_level.data(), _data + start_int(_n_dim), _n_dim*sizeof(int));
  return ref_level;
}

Array<Int> Tree::Reader::coords() const {
  Array<Int> coords({_n_dim});
  std::memcpy(coords.data(), _data + start_Int(_n_dim), _n_dim*sizeof(Int));
  return coords;
}

Tree::Address Tree::Reader::any_parent() {
  return {_n_dim, get_packed_int(_data, _n_dim, _n_dim), get_packed_Mpi_ptr(_data, _n_dim, 0)};
}

Tree::Address Tree::Reader::graft_child() {
  return {_n_dim, get_packed_int(_data, _n_dim, _n_dim + 1), get_packed_Mpi_ptr(_data, _n_dim, 1)};
}

Tree::Address Tree::Reader::child_addr(int i_child) {
  return {_n_dim, get_packed_int(_data, _n_dim, _n_dim + 2 + i_child),
                  get_packed_Mpi_ptr(_data, _n_dim, 2 + i_child)};
}

bool Tree::Reader::is_graft_root() const {
  return get_packed_Uchar(_data, _n_dim, 0)%2;
}

bool Tree::Reader::is_fake() const {
  return get_packed_Uchar(_data, _n_dim, 0)/2%2;
}

int Tree::Reader::desired_refinement(int i_dim) const {
  #if HEXED_USE_MPI
  MPI_Win_lock(lock_maybe_shared, world_rank(), 0, Mpi::dynamic_window());
  #endif
  Uchar packed = get_packed_Uchar(_data, _n_dim, 0);
  #if HEXED_USE_MPI
  MPI_Win_unlock(world_rank(), Mpi::dynamic_window());
  #endif
  int component = packed/(4*math::pow(3, i_dim))%3;
  return component == 2 ? -1 : component;
}

Tree::Connection Tree::Reader::connection(int i_face) {
  return read_connection(_n_dim, _data, i_face);
}

Tree::Address Tree::Reader::fake_parent(int i_face) {
  return {
    _n_dim,
    get_packed_int(_data, _n_dim, _n_dim + 2 + math::pow(2, _n_dim) + 4*_n_dim + i_face),
    get_packed_Mpi_ptr(_data, _n_dim, 2 + math::pow(2, _n_dim) + 4*_n_dim + i_face),
  };
}

Int Tree::Reader::element_index() const {
  return get_packed_Int(_data, _n_dim, _n_dim);
}

Int Tree::Reader::n_total() const {
  return get_packed_Int(_data, _n_dim, _n_dim + 1);
}

Int Tree::Reader::total_index() const {
  return get_packed_Int(_data, _n_dim, _n_dim + 2);
}

int Tree::Reader::status() const {
  return get_packed_int(_data, _n_dim, 2 + math::pow(2, _n_dim) + 7*_n_dim);
}

int Tree::Reader::target_rank() const {
  return get_packed_int(_data, _n_dim, 3 + math::pow(2, _n_dim) + 7*_n_dim);
}

Tree::Storage::Storage(Dynamic_window& win, int n_dim)
: _n_dim{n_dim}
, _segment(win)
, _reader(n_dim, _segment.data())
{
  HEXED_ASSERT(win.segment_size() == rma_size(n_dim), "Window segment size is wrong.")
  for (Int i = 0; i < rma_size(n_dim); ++i) _segment.data()[i] = std::byte{0};
}

void Tree::Storage::set_ref_level(Array<int> ref_level) {
  std::memcpy(_segment.data() + start_int(_n_dim), ref_level.data(), _n_dim*sizeof(int));
}

void Tree::Storage::set_coords(Array<Int> coords) {
  std::memcpy(_segment.data() + start_Int(_n_dim), coords.data(), _n_dim*sizeof(Int));
}

std::shared_ptr<Tree> Tree::Storage::child_ptr(int i_child) {
  HEXED_ASSERT(has_children(), "Children have not been allocated.")
  return _children[i_child];
}

void Tree::Storage::set_parent(Tree::Address p) {
  put_packed_int(_segment.data(), _n_dim, _n_dim, p.rank());
  put_packed_Mpi_ptr(_segment.data(), _n_dim, 0, p.remote());
}

void Tree::Storage::set_graft_child(Address g) {
  put_packed_int(_segment.data(), _n_dim, _n_dim + 1, g.rank());
  put_packed_Mpi_ptr(_segment.data(), _n_dim, 1, g.remote());
  _graft_child.reset();
}

void Tree::Storage::set_graft_child(std::shared_ptr<Tree> g) {
  HEXED_ASSERT(g.use_count(), "Cannot set graft child to a null `shared_ptr`.")
  set_graft_child(*g);
  _graft_child = g;
}

std::shared_ptr<Tree> Tree::Storage::graft_child_ptr() {
  return _graft_child;
}

void Tree::Storage::allocate_children() {
  _children.resize(math::pow(2, _n_dim));
}

void Tree::Storage::clear_children() {
  if (_children.size()) {
    for (int i_child = 0; i_child < int(_children.size()); ++i_child) {
      set_child(i_child, Address());
    }
  }
  _children.clear();
}

void Tree::Storage::set_child(int i_child, Tree::Address child) {
  HEXED_ASSERT(has_children(), "Must `allocate_children()` first.")
  put_packed_int(_segment.data(), _n_dim, _n_dim + 2 + i_child, child.rank());
  put_packed_Mpi_ptr(_segment.data(), _n_dim, 2 + i_child, child.remote());
  _children[i_child] = {};
}

void Tree::Storage::set_child(int i_child, std::shared_ptr<Tree> child) {
  HEXED_ASSERT(child.use_count(), "`child` cannot be empty.")
  set_child(i_child, *child);
  _children[i_child] = child;
}

void Tree::Storage::set_is_graft(bool is_graft) {
  Uchar packed = get_packed_Uchar(_segment.data(), _n_dim, 0);
  packed += is_graft - packed%2;
  put_packed_Uchar(_segment.data(), _n_dim, 0, packed);
}

void Tree::Storage::set_is_fake(bool is_fake) {
  Uchar packed = get_packed_Uchar(_segment.data(), _n_dim, 0);
  packed += 2*(is_fake - packed/2%2);
  put_packed_Uchar(_segment.data(), _n_dim, 0, packed);
}

void Tree::Storage::set_desired_refinement(int i_dim, int value) {
  HEXED_ASSERT(value >= -1 && value <= 1, "invalid desired refinement value")
  #if HEXED_USE_MPI
  MPI_Win_lock(MPI_LOCK_EXCLUSIVE, world_rank(), 0, Mpi::dynamic_window());
  #endif
  Uchar packed = get_packed_Uchar(_segment.data(), _n_dim, 0);
  int orig = packed/(4*math::pow(3, i_dim))%3;
  packed += ((value == -1 ? 2 : value) - orig)*4*math::pow(3, i_dim);
  put_packed_Uchar(_segment.data(), _n_dim, 0, packed);
  #if HEXED_USE_MPI
  MPI_Win_unlock(world_rank(), Mpi::dynamic_window());
  #endif
}

void Tree::Storage::set_desired_refinement(Array<int> des_ref) {
  HEXED_ASSERT(des_ref.size() == _n_dim, "Desired refinement has wrong dimensionality.")
  MPI_Win_lock(MPI_LOCK_EXCLUSIVE, world_rank(), 0, Mpi::dynamic_window());
  Uchar packed = get_packed_Uchar(_segment.data(), _n_dim, 0);
  for (int i_dim = 0; i_dim < _n_dim; ++i_dim) {
    HEXED_ASSERT(des_ref[i_dim] >= -1 && des_ref[i_dim] <= 1, "invalid desired refinement value")
    int orig = packed/(4*math::pow(3, i_dim))%3;
    packed += ((des_ref[i_dim] == -1 ? 2 : des_ref[i_dim]) - orig)*4*math::pow(3, i_dim);
  }
  put_packed_Uchar(_segment.data(), _n_dim, 0, packed);
  MPI_Win_unlock(world_rank(), Mpi::dynamic_window());
}

bool Tree::Storage::has_children() const {return _children.size();}

void Tree::Storage::set_connection(int i_face, Connection con) {
  write_connection(_n_dim, _segment.data(), i_face, con);
}

void Tree::Storage::set_fake_parent(int i_face, Address parent) {
  put_packed_int(_segment.data(), _n_dim, _n_dim + 2 + math::pow(2, _n_dim) + 4*_n_dim + i_face, parent.rank());
  put_packed_Mpi_ptr(_segment.data(), _n_dim, 2 + math::pow(2, _n_dim) + 4*_n_dim + i_face, parent.remote());
}

void Tree::Storage::set_elem_index(Int value) {
  put_packed_Int(_segment.data(), _n_dim, _n_dim, value);
}

void Tree::Storage::set_n_total(Int value) {
  put_packed_Int(_segment.data(), _n_dim, _n_dim + 1, value);
}

void Tree::Storage::set_total_index(Int value) {
  put_packed_Int(_segment.data(), _n_dim, _n_dim + 2, value);
}

void Tree::Storage::set_status(int value) {
  put_packed_int(_segment.data(), _n_dim, 2 + math::pow(2, _n_dim) + 7*_n_dim, value);
}

void Tree::Storage::set_target_rank(int value) {
  put_packed_int(_segment.data(), _n_dim, 3 + math::pow(2, _n_dim) + 7*_n_dim, value);
}

std::byte* Tree::Storage::data() {
  return _segment.data();
}

int Tree::Storage::size() const {
  return rma_size(_n_dim);
}

int Tree::Storage::size(int n_dim) {return rma_size(n_dim);}

Int Tree::Container::size() const {return _trees.size();}

void Tree::Container::traverse(std::function<void(Tree&)> before, std::function<void(Tree&)> after,
                               bool include_fake) {
  // all this is designed to work with `send` without creating lingering `shared_ptr`s
  // or accessing dangling references
  std::vector<Address> to_process;
  for (auto& pair : _trees) to_process.emplace_back(*pair.second);
  for (Address& addr : to_process) traverse(addr.local(), before, after, include_fake);
}

void Tree::Container::traverse(Tree& tree, std::function<void(Tree&)> before, std::function<void(Tree&)> after,
                               bool include_fake) {
  before(tree);
  Info info = tree.info();
  if (!info->is_fake()) {
    for (Address child : info.unique_children()) {
      if (child.is_local()) traverse(child.local(), before, after, include_fake);
    }
  }
  Address gc = include_fake ? info->graft_child() : info.real_graft_child().address();
  if (gc.is_local()) traverse(gc.local(), before, after, include_fake);
  after(tree);
}


std::array<std::vector<Element*>, 2> Tree::Connection_neighbors::elements() {
  std::array<std::vector<Element*>, 2> elems;
  for (int i_side = 0; i_side < 2; ++i_side) {
    for (Info& t : trees[i_side]) elems[i_side].push_back(t.address().local().elem.get());
  }
  return elems;
}

bool Tree::Connection_neighbors::valid() {
  for (int i_side = 0; i_side < 2; ++i_side) {
    for (Info& t : trees[i_side]) {
      if (!t) return false;
      if (!t.address().local().elem) return false;
    }
  }
  return true;
}

int Tree::Connection_neighbors::face_ref_level() {
  int total = 0;
  for (int i_side = 0; i_side < 2; ++i_side) {
    Array<int> min_rl = Array<int>::make_uniform({trees[i_side][0].n_dim()}, std::numeric_limits<int>::max());
    min_rl[direction.i_dim[i_side]] = 0;
    for (Info& t : trees[i_side]) {
      Array<int> rl = t->ref_level();
      for (int i_dim = 0; i_dim < t.n_dim(); ++i_dim) {
        min_rl[i_dim] = std::min(min_rl[i_dim], rl[i_dim]);
      }
    }
    total += min_rl.sum();
  }
  return total;
}

Tree::Tree(Dynamic_window& win, int nd, double root_size, Mat<> origin, Array<int> root_ref_level,
           Array<Int> root_coords)
: n_dim{nd}
, elem(this)
, _root_sz{root_size}
, _storage(win, n_dim)
{
  HEXED_ASSERT(origin.size() >= n_dim, "`origin` is too small")
  _orig = origin(Eigen::seqN(0, n_dim));
  put_packed_Treestar(_storage.data(), n_dim, 0, this);
  _storage.set_ref_level(root_ref_level);
  _storage.set_coords(root_coords);
  _mpi_ptr = _storage.window_segment().mpi_address();
  for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
    _storage.set_connection(i_face, Connection());
    _storage.set_fake_parent(i_face, Address());
  }
  set_element_index(-1);
  set_status(unprocessed);
  set_target_rank(world_rank());
}

Tree::Tree(Dynamic_window& win, int nd, std::string file_name)
: Tree(
    win,
    hdf5_utils::get_attr<int>(file_name + ".tree.h5", "n_dim"),
    hdf5_utils::get_attr<double>(file_name + ".tree.h5", "root_size"),
    Mat<3>{
      hdf5_utils::get_attr<double>(file_name + ".tree.h5", "origin0"),
      hdf5_utils::get_attr<double>(file_name + ".tree.h5", "origin1"),
      hdf5_utils::get_attr<double>(file_name + ".tree.h5", "origin2"),
    }
  )
{
  HEXED_ASSERT(n_dim == nd, "Dimension mismatch in constructor arguments.")
  hid_t file = H5Fopen((file_name + ".tree.h5").c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  hid_t child_dset = H5Dopen(file, "/children", H5P_DEFAULT);
  hsize_t dims[2];
  {
    hid_t sp = H5Dget_space(child_dset);
    H5Sget_simple_extent_dims(sp, dims, nullptr);
    H5Sclose(sp);
  }
  std::vector<Tree*> addr_lookup(dims[0], nullptr);
  _storage.set_total_index(0);
  auto task = [&child_dset, &addr_lookup](Tree& t) {
    std::vector<Int> child_inds(t._n_vert());
    addr_lookup[t._storage.reader().total_index()] = &t;
    for (int i_child = 0; i_child < t._n_vert(); ++i_child) {
      child_inds[i_child] = hdf5_utils::read<Int>(child_dset, t.total_index(), i_child);
    }
    std::vector<bool> ref_dims(t.n_dim);
    for (int i_dim = 0; i_dim < t.n_dim; ++i_dim) {
      ref_dims[i_dim] = child_inds[math::stride(t.n_dim, 2, i_dim)] != child_inds[0];
    }
    if (std::any_of(ref_dims.begin(), ref_dims.end(), [](bool b){return b;})) {
      t._refine(ref_dims);
      for (int i_child = 0; i_child < t._n_vert(); ++i_child) {
        t._storage.child_ptr(i_child)->_storage.set_total_index(child_inds[i_child]);
      }
    }
    t.set_status(hdf5_utils::read<Int>(child_dset, t._storage.reader().total_index(), t._n_vert()));
  };
  traverse(task);
  hid_t graft_dset = H5Dopen(file, "/grafts", H5P_DEFAULT);
  {
    hid_t sp = H5Dget_space(graft_dset);
    H5Sget_simple_extent_dims(sp, dims, nullptr);
    H5Sclose(sp);
  }
  for (int i_graft = 0; i_graft < (Int)dims[0]; ++i_graft) {
    Int child_index = hdf5_utils::read<Int>(graft_dset, i_graft, 0);
    Int parent_index = hdf5_utils::read<Int>(graft_dset, i_graft, 1);
    Array<int> ref_level({n_dim});
    Array<Int> coords({n_dim});
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      ref_level[i_dim] = hdf5_utils::read<Int>(graft_dset, i_graft, 2 + i_dim);
      coords[i_dim] = hdf5_utils::read<Int>(graft_dset, i_graft, 2 + n_dim + i_dim);
    }
    Tree* g = addr_lookup[parent_index]->graft(ref_level, coords);
    g->_storage.set_total_index(child_index);
    g->traverse(task);
  }
  H5Dclose(child_dset);
  H5Dclose(graft_dset);
  hid_t con_dset = H5Dopen(file, "/connections", H5P_DEFAULT);
  {
    hid_t sp = H5Dget_space(con_dset);
    H5Sget_simple_extent_dims(sp, dims, nullptr);
    H5Sclose(sp);
  }
  for (int i_con = 0; i_con < (Int)dims[0]; ++i_con) {
    std::array<std::vector<Tree*>, 2> trees;
    Connection_direction dir;
    for (int i_side = 0; i_side < 2; ++i_side) {
      for (int i = 0; i < _n_vert()/2; ++i) {
        Int ind = hdf5_utils::read<Int>(con_dset, i_con, i + i_side*_n_vert()/2);
        trees[i_side].push_back(addr_lookup[ind]);
      }
      dir.i_dim[i_side] = hdf5_utils::read<Int>(con_dset, i_con, _n_vert() + i_side);
      dir.face_sign[i_side] = hdf5_utils::read<Int>(con_dset, i_con, _n_vert() + 2 + i_side);
    }
    dir.rotate = hdf5_utils::read<Int>(con_dset, i_con, _n_vert() + 4);
    connect(trees, dir);
  }
  H5Dclose(con_dset);
  H5Fclose(file);
  update_indices();
}

Mat<> Tree::origin() const {return _orig;}
int Tree::refinement_level() const {return _storage.reader().ref_level().extreme(0);}

Array<int> Tree::anisotropic_refinement_level() const {return _storage.reader().ref_level();}
Array<Int> Tree::coordinates() const {return _storage.reader().coords();}
double Tree::nominal_size() const {return nominal_shape().maxCoeff();}

Mat<> Tree::nominal_shape() const {
  Mat<> nom_shape(n_dim);
  auto ref_level = _storage.reader().ref_level();
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) nom_shape(i_dim) = _root_sz/math::pow(2., ref_level[i_dim]);
  return nom_shape;
}

Mat<> Tree::nominal_position() const {
  return _orig + nominal_shape().cwiseProduct(coordinates().copy<double>().vector());
}

Mat<> Tree::center() const {return nominal_position() + .5*nominal_shape();}

Int Tree::total_index() const {return _storage.reader().total_index();}
Int Tree::n_total() const {return _storage.reader().n_total();}

void Tree::set_desired_refinement(int i_dim, int value) {
  _storage.set_desired_refinement(i_dim, value);
}

Tree* Tree::parent() {
  return (_storage.reader().is_graft_root() || !_storage.reader().any_parent())
         ? nullptr : &_storage.reader().any_parent().local();
}

Tree* Tree::graft_parent() {
  return (_storage.reader().is_graft_root() && _storage.reader().any_parent())
         ? &_storage.reader().any_parent().local() : nullptr;
}

Tree* Tree::any_parent() {return _storage.reader().any_parent() ? &_storage.reader().any_parent().local() : nullptr;}

std::vector<Tree*> Tree::children() {
  std::vector<Tree*> c;
  if (_storage.has_children()) {
    for (int i_child = 0; i_child < _n_vert(); ++i_child) {
      auto child = _storage.child_ptr(i_child);
      c.push_back(child.use_count() ? child.get() : nullptr);
    }
  }
  return c;
}

std::vector<Tree*> Tree::unique_children() {
  std::vector<Tree*> c;
  if (_storage.has_children()) {
    for (int i_child = 0; i_child < _n_vert(); ++i_child) {
      auto t = _storage.child_ptr(i_child);
      HEXED_ASSERT(t.use_count(), "child is null")
      if (std::none_of(c.begin(), c.end(), [&t](Tree* ptr){return ptr == t.get();})) c.push_back(t.get());
    }
  }
  return c;
}

bool Tree::is_root(bool graft) {return (graft && _storage.reader().is_graft_root()) || !_storage.reader().any_parent();}
bool Tree::is_graft() {return info().is_graft();}
bool Tree::is_leaf() const {return !_storage.has_children();}

bool Tree::is_refined(int i_dim) {
  if (is_leaf()) return false;
  return _storage.reader().child_addr(0) != _storage.reader().child_addr(math::stride(n_dim, 2, i_dim));
}

bool Tree::has_graft_connection() {
  for (int i_face = 0; i_face < 2*n_dim; ++i_face) if (_get_connection(i_face)) return true;
  return false;
}

std::vector<Tree*> Tree::refine(std::vector<bool> dims) {
  return _refine(dims);;
}

std::vector<Tree*> Tree::refine() {
  return refine(std::vector<bool>(n_dim, true));
}

std::vector<Tree*> Tree::refine(int i_dim) {
  std::vector<bool> dims(n_dim, false);
  dims[i_dim] = true;
  return refine(dims);
}

std::vector<Tree*> Tree::unrefine(std::vector<bool> dims) {
  HEXED_ASSERT((int)dims.size() == n_dim, "`refine_dims` has wrong number of entries")
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
    HEXED_ASSERT(is_refined(i_dim) || !dims[i_dim], "Cannot unrefine dimension that is not refined.")
    dims[i_dim] = is_refined(i_dim) && !dims[i_dim];
  }
  _storage.clear_children();
  return refine(dims);
}

std::vector<Tree*> Tree::unrefine() {
  return unrefine(std::vector<bool>(n_dim, true));
}

std::vector<Tree*> Tree::unrefine(int i_dim) {
  std::vector<bool> dims(n_dim, false);
  dims[i_dim] = true;
  return unrefine(dims);
}

void Tree::force_unrefine() {_storage.clear_children();}

void Tree::simplify_aniso_refinement() {
  _collapse_aniso_ref();
  _interchange_aniso_ref();
}

Tree* Tree::graft(Array<int> ref_level, Array<Int> coords) {
  HEXED_ASSERT(coords.size() == n_dim, "`coords` has wrong number of entries.")
  HEXED_ASSERT(ref_level.size() == n_dim, "`ref_level` has wrong number of entries.")
  auto& win = _storage.window_segment().window();
  std::shared_ptr<Tree> g = std::make_shared<Tree>(win, n_dim, _root_sz, _orig, ref_level, coords);
  g->_storage.set_is_graft(true);
  _set_graft_child(g);
  return g.get();
}

void Tree::delete_grafts() {
  auto task = [](Tree& t) {
    for (int i_face = 0; i_face < 2*t.n_dim; ++i_face) t._set_connection(i_face, {});
    t._storage.set_graft_child(Address());
  };
  traverse([](Tree&){}, task, true);
}

void Tree::update_indices() {
  HEXED_ASSERT(is_root(false), "Can only call `update_indices()` on the global root.")
  Int n_recv = 0;
  Int i_elem = 0;
  _update_inds(n_recv, i_elem);
}

void Tree::traverse(std::function<void(Tree&)> before, std::function<void(Tree&)> after, bool include_fake) {
  before(*this);
  if (_storage.has_children()) {
    for (int i_child = 0; i_child < _n_vert(); ++i_child) if (_storage.reader().child_addr(i_child).is_local()) {
      bool already_done = false;
      for (int j_child = 0; j_child < i_child; ++j_child) {
        already_done = already_done || _storage.reader().child_addr(j_child) == _storage.reader().child_addr(i_child);
      }
      if (!already_done) _storage.child_ptr(i_child)->traverse(before, after, include_fake);
    }
  }
  Address gc = include_fake ? _storage.reader().graft_child() : info().real_graft_child().address();
  if (gc.is_local()) gc.local().traverse(before, after, include_fake);
  after(*this);
}

void Tree::Container::update_indices() {
  Int n_recv = 0;
  Int i_elem = 0;
  for (auto& entry : _trees) {
    auto par = entry.second->info()->any_parent();
    HEXED_ASSERT(!entry.second->info()->is_fake() || entry.second->info()->graft_child().is_local(),
                 "Fake tree has remote children.")
    if (par) {
      n_recv += !par.is_local();
    } else {
      entry.second->_update_inds(n_recv, i_elem);
    }
  }
  #if HEXED_USE_MPI
  while (n_recv > 0) {
    Mpi_ptr addr;
    MPI_Recv(&addr, 1, MPI_AINT, MPI_ANY_SOURCE, tag::update_inds_next, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    --n_recv;
    _trees[addr]->_update_inds(n_recv, i_elem);
  }
  #endif
}

void Tree::_update_inds(Int& n_recv, Int& i_elem) {
  auto recv = [this, &n_recv, &i_elem](int rank, int tag) {
    std::array<Int, 2> data {0, 0};
    #if HEXED_USE_MPI
    MPI_Status status;
    while (true) {
      MPI_Probe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &status);
      if (status.MPI_TAG == tag::update_inds_next) {
        Mpi_ptr addr;
        MPI_Recv(&addr, 1, MPI_AINT, status.MPI_SOURCE, tag::update_inds_next, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        --n_recv;
        Address(n_dim, world_rank(), addr).local()._update_inds(n_recv, i_elem);
      } else {
        break;
      }
    }
    HEXED_ASSERT(status.MPI_SOURCE == rank && status.MPI_TAG == tag, "Messages received out of order.")
    MPI_Recv(data.data(), 2, mpi_Int, rank, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    #endif
    return data;
  };
  _storage.set_total_index(0);
  auto par = info().real_parent().address();
  if (par) {
    if (par.is_local()) {
      Tree& p = par.local();
      _storage.set_total_index(p._storage.reader().total_index() + p._storage.reader().n_total());
    } else {
      auto data = recv(par.rank(), tag::update_inds_data);
      _storage.set_total_index(data[0]);
      i_elem = data[1];
    }
  }
  _storage.set_n_total(1);
  if (elem) {
    _storage.set_elem_index(i_elem++);
  } else {
    _storage.set_elem_index(-1);
  }
  auto call_child = [this, &n_recv, &recv, &i_elem](Address child) {
    if (child.is_local()) {
      child.local()._update_inds(n_recv, i_elem);
    } else {
      #if HEXED_USE_MPI
      Mpi_ptr remote = child.remote();
      MPI_Send(&remote, 1, MPI_AINT, child.rank(), tag::update_inds_next, MPI_COMM_WORLD);
      std::array<Int, 2> data {_storage.reader().total_index() + _storage.reader().n_total(), i_elem};
      MPI_Send(data.data(), 2, mpi_Int, child.rank(), tag::update_inds_data, MPI_COMM_WORLD);
      data = recv(child.rank(), tag::update_inds_result);
      _storage.set_n_total(_storage.reader().n_total() + data[0]);
      i_elem = data[1];
      #endif
    }
  };
  if (!is_leaf()) {
    for (int i_child = 0; i_child < _n_vert(); ++i_child) {
      Address child = _storage.reader().child_addr(i_child);
      bool call = true;
      for (int j_child = 0; j_child < i_child; ++j_child) {
        call = call && _storage.reader().child_addr(j_child) != child;
      }
      if (call) call_child(child);
    }
  }
  Address graft_child = info().real_graft_child().address();
  if (graft_child) call_child(graft_child);
  if (par) {
    Int n = _storage.reader().n_total();
    if (par.is_local()) {
      Tree& p = par.local();
      p._storage.set_n_total(p._storage.reader().n_total() + n);
    } else {
      #if HEXED_USE_MPI
      std::array<Int, 2> data {n, i_elem};
      MPI_Send(data.data(), 2, mpi_Int, par.rank(), tag::update_inds_result, MPI_COMM_WORLD);
      #endif
    }
  }
}

Tree::Connection Tree::_get_connection(int i_face) {
  return _storage.reader().connection(i_face);
}

void Tree::_set_connection(int i_face, Connection con) {
  _storage.set_connection(i_face, con);
}

Tree::Address Tree::_get_fake_parent(int i_face) {
  return _storage.reader().fake_parent(i_face);
}

void Tree::_set_fake_parent(int i_face, Address fp) {
  _storage.set_fake_parent(i_face, fp);
}

void Tree::_set_graft_child(std::shared_ptr<Tree> gc) {
  Address curr_gc = _storage.reader().graft_child();
  if (curr_gc) {
    HEXED_ASSERT(curr_gc.is_local(), "Graft children cannot be set accross MPI ranks.")
    curr_gc.local()._set_graft_child(gc);
  } else {
    HEXED_ASSERT(gc->_storage.reader().is_graft_root(), "Only a graft root can be set as a graft child.")
    _storage.set_graft_child(gc);
    gc->_storage.set_parent(*this);
  }
}

void Tree::connect(std::array<std::vector<Tree*>, 2> trees, Connection_direction dir) {
  HEXED_ASSERT(is_root() && !is_graft(), "Can only add graft connections to the root.")
  HEXED_ASSERT(dir.i_face(0) != dir.i_face(1), str_cat(dir, " is invalid."))
  for (int i_side = 0; i_side < 2; ++i_side) {
    HEXED_ASSERT((Int)trees[i_side].size() == math::pow(2, n_dim - 1),
                 "Wrong number of trees provided for connection.")
  }
  std::array<Address, 2> addrs {trees[0][0]->info().address(), trees[1][0]->info().address()};
  Connection con(addrs, dir);
  for (int i_side = 0; i_side < 2; ++i_side) {
    auto predicate = [&con, i_side](Tree* t){return t == con.trees[i_side];};
    if (!std::all_of(trees[i_side].begin(), trees[i_side].end(), predicate)) {
      // determine refinement level and coordinates for fake root
      Tree* t0 = trees[i_side][0];
      Array<int> rl = t0->anisotropic_refinement_level();
      Array<Int> coords = t0->coordinates();
      for (int i_tree = 0; i_tree < _n_vert()/2; ++i_tree) {
        Tree* t = trees[i_side][i_tree];
        Array<int> arl = t->anisotropic_refinement_level();
        Array<Int> c = t->coordinates();
        for (int i_dim = 0; i_dim < n_dim - 1; ++i_dim) {
          int j_dim = i_dim + (i_dim >= dir.i_dim[i_side]);
          int coord_diff = math::row_coordinate(n_dim - 1, 2, i_dim, i_tree);
          Tree* neighbor = trees[i_side][i_tree - coord_diff*math::stride(n_dim - 1, 2, i_dim)];
          if (coord_diff && (t != neighbor)) {
            rl[j_dim] = arl[j_dim] - 1;
            HEXED_ASSERT(math::mod<Int>(c[j_dim], 2) == 1,
                         "Coordinate of greater element in refined graft connection must be odd.")
            coords[j_dim] = (c[j_dim] - 1)/2;
          }
        }
      }
      // check that refinement levels and coordinates of other trees are compatible
      for (int i_tree = 0; i_tree < _n_vert()/2; ++i_tree) {
        Tree* t = trees[i_side][i_tree];
        Array<int> arl = t->anisotropic_refinement_level();
        Array<Int> c = t->coordinates();
        for (int i_dim = 0; i_dim < n_dim - 1; ++i_dim) {
          int j_dim = i_dim + (i_dim >= dir.i_dim[i_side]);
          int coord_diff = math::row_coordinate(n_dim - 1, 2, i_dim, i_tree);
          Tree* neighbor = trees[i_side][i_tree - math::sign(coord_diff)*math::stride(n_dim - 1, 2, i_dim)];
          int ref = t != neighbor;
          HEXED_ASSERT(arl[j_dim] == rl[j_dim] + ref,
                       "Incompatible refinement level in graft connection.")
          HEXED_ASSERT(c[j_dim] == coords[j_dim] + ref*(coords[j_dim] + coord_diff),
                       "Incompatible coordinates in graft connection.")
        }
      }
      Info graft_parent = t0->_storage.reader().any_parent().info();
      // We want to graft `fake_root` to the parent of t0.
      // However, if t0 is grafted, we need to find the start of the graft list
      // to make sure that `fake_root` doesn't end up as a graft child of one of its children,
      // which would create infinite recursion in traversing functions.
      while (graft_parent->is_graft_root()) graft_parent = graft_parent->any_parent().info();
      Tree& parent0 = graft_parent.address().local();
      auto& win = parent0._storage.window_segment().window();
      std::shared_ptr<Tree> fake_root = std::make_shared<Tree>(win, n_dim, _root_sz, _orig, rl, coords);
      fake_root->_storage.set_is_graft(true);
      fake_root->_storage.set_is_fake(true);
      if (parent0._storage.reader().graft_child()) {
        auto ptr = parent0._storage.graft_child_ptr();
        HEXED_ASSERT(ptr.use_count(), "remote graft child")
        fake_root->_storage.set_graft_child(ptr);
        ptr->_storage.set_parent(*fake_root);
      }
      fake_root->_storage.set_parent(parent0);
      parent0._storage.set_graft_child(fake_root);
      con.trees[i_side] = fake_root->info().address();
      fake_root->_storage.allocate_children();
      for (Row_index ind(n_dim, 2, dir.i_dim[i_side]); ind; ++ind) {
        Tree* t = trees[i_side][ind.i_face_qpoint()];
        auto par_addr = t->_storage.reader().any_parent();
        HEXED_ASSERT(par_addr && par_addr.rank() == world_rank(), "Trees must have a local parent when connected.")
        Tree& par = par_addr.local();
        std::shared_ptr<Tree> child;
        if (t->_storage.reader().is_graft_root()) {
          child = par._storage.graft_child_ptr();
        } else {
          for (int i_child = 0; i_child < _n_vert(); ++i_child) {
            if (par._storage.reader().child_addr(i_child) == t) child = par._storage.child_ptr(i_child);
          }
        }
        HEXED_ASSERT(child.use_count(), "Failed to obtain a shared pointer to `t`.")
        t->_set_fake_parent(dir.i_face(i_side), *fake_root);
        // reroute graft parenthood through `fake_root`
        // assign the appropriate children of `fake_root` to point to `t`
        for (int i_row = 0; i_row < 2; ++i_row) fake_root->_storage.set_child(ind.i_qpoint(i_row), child);
      }
    }
  }
  for (int i_side : {0, 1}) con.trees[i_side].local()._set_connection(con.direction.i_face(i_side), con);
}

void Tree::connect(std::array<Tree*, 2> trees, Connection_direction dir) {
  std::array<std::vector<Tree*>, 2> vecs;
  int n_tree = math::pow(2, n_dim - 1);
  vecs[0].resize(n_tree, trees[0]);
  vecs[1].resize(n_tree, trees[1]);
  connect(vecs, dir);
}

Array<int> Tree::get_direction(int i_face, int n_dim) {
  Array<int> dir = Array<int>::make_uniform({n_dim}, 0);
  dir[i_face/2] = math::sign(i_face%2);
  return dir;
}

void Tree::write(std::string file_name) {
  HEXED_ASSERT(is_root(false), "Can only write from the tree root.")
  hid_t file = H5Fcreate((file_name + ".tree.h5").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  hdf5_utils::add_attr(file, "n_dim", n_dim);
  hdf5_utils::add_attr(file, "root_size", _root_sz);
  for (int i_dim = 0; i_dim < 3; ++i_dim) {
    hdf5_utils::add_attr(file, str_cat("origin", i_dim), i_dim < n_dim ? _orig(i_dim) : 0.);
  }
  update_indices();
  hsize_t dims[2];
  dims[0] = n_total();
  dims[1] = _n_vert() + 1;
  auto make_2d = [&](const char* name, hid_t dtype) -> hid_t {
    hid_t dsp = H5Screate_simple(2, dims, nullptr);
    hid_t dset = H5Dcreate(file, name, dtype, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Sclose(dsp);
    return dset;
  };
  hid_t child_dset = make_2d("/children", hdf5_utils::type<Int>());
  dims[0] = 0;
  traverse([&dims](Tree& t){dims[0] += t._storage.reader().is_graft_root();});
  dims[1] = 2 + 2*n_dim;
  hid_t graft_dset = make_2d("/grafts", hdf5_utils::type<Int>());
  Int graft_row = 0;
  auto task = [&child_dset, &graft_dset, &graft_row](Tree& t) {
    for (int i_child = 0; i_child < t._n_vert(); ++i_child) {
      if (t._storage.has_children()) {
        hdf5_utils::write(child_dset, t.total_index(), i_child,
                          t._storage.reader().child_addr(i_child).info()->total_index());
      } else {
        hdf5_utils::write<Int>(child_dset, t.total_index(), i_child, -1);
      }
    }
    hdf5_utils::write<Int>(child_dset, t.total_index(), t._n_vert(), t.get_status());
    if (t._storage.reader().is_graft_root()) {
      hdf5_utils::write(graft_dset, graft_row, 0, t.total_index());
      hdf5_utils::write(graft_dset, graft_row, 1, t.info().real_parent()->total_index());
      Array<int> arl = t.anisotropic_refinement_level();
      Array<Int> c = t.coordinates();
      for (int i_dim = 0; i_dim < t.n_dim; ++i_dim) {
        hdf5_utils::write<Int>(graft_dset, graft_row, 2 + i_dim, arl[i_dim]);
        hdf5_utils::write(graft_dset, graft_row, 2 + t.n_dim + i_dim, c[i_dim]);
      }
      ++graft_row;
    }
  };
  traverse(task);
  dims[0] = 0;
  auto count_cons = [&dims](Tree& t) {
    for (int i_face = 0; i_face < 2*t.n_dim; ++i_face) {
      if (t._get_connection(i_face)) if (t._get_connection(i_face).trees[0] == &t) ++dims[0];
    }
  };
  traverse(count_cons, [](Tree&){}, true);
  dims[1] = _n_vert() + 7;
  hid_t connection_dset = make_2d("/connections", hdf5_utils::type<Int>());
  Int i_con = 0;
  auto write_cons = [&](Tree& t) {
    for (int i_face = 0; i_face < 2*t.n_dim; ++i_face) if (t._get_connection(i_face)) {
      auto con = t._get_connection(i_face);
      if (con.trees[0] == &t) {
        for (int i_side = 0; i_side < 2; ++i_side) {
          for (Row_index ind(n_dim, 2, con.direction.i_dim[i_side]); ind; ++ind) {
            Tree* tree = &con.trees[i_side].local();
            if (tree->_storage.reader().is_fake()) {
              tree = &tree->_storage.reader().child_addr(ind.i_qpoint(con.direction.face_sign[i_side])).local();
            }
            hdf5_utils::write(connection_dset, i_con, i_side*_n_vert()/2 + ind.i_face_qpoint(), tree->total_index());
          }
          hdf5_utils::write<Int>(connection_dset, i_con, i_side + _n_vert(), con.direction.i_dim[i_side]);
          hdf5_utils::write<Int>(connection_dset, i_con, i_side + _n_vert() + 2, con.direction.face_sign[i_side]);
        }
        hdf5_utils::write<Int>(connection_dset, i_con, _n_vert() + 4, con.direction.rotate);
        ++i_con;
      }
    }
  };
  traverse(write_cons, [](Tree&){}, true);
  H5Dclose(child_dset);
  H5Dclose(graft_dset);
  H5Dclose(connection_dset);
  H5Fclose(file);
}

Tree* Tree::find_leaf(Mat<> nom_pos) {
  HEXED_ASSERT(nom_pos.size() >= n_dim, "`nominal_position` has too few elements")
  Mat<> np = nominal_position();
  Mat<> ns = nominal_shape();
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
    if ((nom_pos(i_dim) < np(i_dim)) || (nom_pos(i_dim) > np(i_dim) + ns(i_dim))) return nullptr;
  }
  for (auto& child : unique_children()) {
    Tree* leaf = child->find_leaf(nom_pos);
    if (leaf) return leaf;
  }
  return this;
}

Tree* Tree::find_index(Int index) {
  Int i = _storage.reader().total_index();
  Int n = _storage.reader().n_total();
  if (index < i || index >= i + n) return nullptr;
  if (index == i) return this;
  for (Tree* c : unique_children()) {
    Tree* result = c->find_index(index);
    if (result) return result;
  }
  Address graft_child = info().real_graft_child().address();
  if (graft_child) return graft_child.local().find_index(index);
  HEXED_THROW("corrupted index") throw;
}

void Tree::visualize(std::string format, std::string name) {
  auto vis = Visualizer::create(format, n_dim, n_dim, name, {}, 0., Visualizer::block, false, (Int)n_total(), 2, 0, 0);
  Int n_written = 0;
  std::vector<Int> shape(n_dim, 2);
  shape.insert(shape.begin(), n_dim);
  auto task = [&vis, &n_written, shape](Tree& t) {
    ++n_written;
    Array<double> pos(shape);
    for (int i_point = 0; i_point < t._n_vert(); ++i_point) {
      for (int i_dim = 0; i_dim < t.n_dim; ++i_dim) {
        int rc = math::row_coordinate(t.n_dim, 2, i_dim, i_point);
        pos(i_dim)[i_point] = t.nominal_position()[i_dim] + rc*t.nominal_shape()[i_dim];
      }
    }
    vis->write_block(pos, Array<double>({}));
  };
  traverse(task);
  for (; n_written < n_total(); ++n_written) {
    vis->write_block(Array<double>::make_uniform(shape, 0.), Array<double>({}));
  }
}

int Tree::get_status() {
  return _storage.reader().status();
}

void Tree::set_status(int new_status) {
  _storage.set_status(new_status);
}

void Tree::flood_fill(int new_status) {
  HEXED_ASSERT(new_status != unprocessed, "`flood_fill` may not be used to set status to `unprocessed`")
  if (!is_leaf()) _storage.reader().child_addr(0).local().flood_fill(new_status); // find a leaf element to start
  std::queue<Tree*> to_process;
  to_process.push(this);
  while (!to_process.empty()) {
    Tree* t = to_process.front();
    to_process.pop();
    // if the next element in the queue is already processed, do nothing.
    // if it isn't, set its status and add all it's neighbors to the queue.
    // this could result in some cells being in the queue multiple times,
    // but that's not a problem.
    if (t->get_status() == unprocessed) {
      t->set_status(new_status);
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        for (int sign : {-1, 1}) {
          Array<int> direct({n_dim});
          direct = 0;
          direct[i_dim] = sign;
          for (Tree::Info neighb : t->info().find_neighbors(direct)) {
            to_process.push(&neighb.address().local());
          }
        }
      }
    }
  }
}

void Tree::clear_status() {
  set_status(unprocessed);
  if (!is_leaf()) {
    for (int i_child = 0; i_child < _n_vert(); ++i_child) _storage.reader().child_addr(i_child).local().clear_status();
  }
}

std::vector<Tree*> Tree::_refine(std::vector<bool> dims) {
  HEXED_ASSERT(is_leaf(), "can only refine leaf")
  HEXED_ASSERT((Int)dims.size() == n_dim, "`refine_dims` has wrong number of entries")
  int n_child = math::pow(2, n_dim);
  if (std::none_of(dims.begin(), dims.end(), [](bool b){return b;})) return std::vector<Tree*>(n_child, this);
  _storage.allocate_children();
  for (int i_child = 0; i_child < n_child; ++i_child) {
    bool redundant = false;
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      redundant = redundant || (!dims[i_dim] && math::row_coordinate(n_dim, 2, i_dim, i_child));
    }
    if (redundant) continue;
    Array<int> ref_level = anisotropic_refinement_level();
    Array<Int> coords = coordinates();
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) if (dims[i_dim]) {
      ref_level[i_dim] += 1;
      coords[i_dim] *= 2;
      coords[i_dim] += math::row_coordinate(n_dim, 2, i_dim, i_child);
    }
    auto& win = _storage.window_segment().window();
    auto child = std::make_shared<Tree>(win, n_dim, _root_sz, _orig, ref_level, coords);
    child->_storage.set_parent(*this);
    for (int j_child = 0; j_child < n_child; ++j_child) {
      bool assign = true;
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        int diff = math::row_coordinate(n_dim, 2, i_dim, j_child) - math::row_coordinate(n_dim, 2, i_dim, i_child);
        assign = assign && !(dims[i_dim] && diff);
      }
      if (assign) _storage.set_child(j_child, child);
    }
  }
  return children();
}

void Tree::_interchange_aniso_ref() {
  if (is_leaf()) return;
  int n_child = math::pow(2, n_dim);
  std::vector<bool> any_refined(n_dim, false);
  std::vector<bool> all_refined(n_dim, true);
  bool allowed = true;
  for (int i_child = 0; i_child < _n_vert(); ++i_child) {
    if (!_storage.reader().child_addr(i_child).is_local()) return;
    auto child = _storage.child_ptr(i_child);
    for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
      // be sure we don't delete a tree that is participating in a graft connection or is the root of a shape tree
      allowed = allowed && !child->_get_connection(i_face) && child->get_status() == unprocessed;
    }
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      bool ref = child->is_refined(i_dim);
      any_refined[i_dim] = any_refined[i_dim] || ref;
      all_refined[i_dim] = all_refined[i_dim] && ref;
    }
  }
  if (!allowed) return;
  std::vector<bool> pass_down(n_dim);
  std::vector<bool> retain(n_dim);
  for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
    if (any_refined[i_dim] != all_refined[i_dim]) return;
    pass_down[i_dim] = is_refined(i_dim) && !any_refined[i_dim];
    retain[i_dim] = is_refined(i_dim) && all_refined[i_dim];
  }
  auto b = [](bool arg){return arg;};
  if (std::none_of(pass_down.begin(), pass_down.end(), b) || std::none_of(retain.begin(), retain.end(), b)) return;
  std::vector<std::vector<std::shared_ptr<Tree>>> grandchildren(_n_vert());
  // at this point it is guaranteed that all children have children
  for (int i_child = 0; i_child < _n_vert(); ++i_child) {
    for (int j_child = 0; j_child < _n_vert(); ++j_child) {
      if (!_storage.child_ptr(i_child)->_storage.reader().child_addr(j_child).is_local()) return;
      grandchildren[i_child].push_back(_storage.child_ptr(i_child)->_storage.child_ptr(j_child));
    }
  }
  force_unrefine();
  _refine(retain);
  for (int i_child = 0; i_child < n_child; ++i_child) {
    auto child = _storage.child_ptr(i_child);
    child->_storage.allocate_children(); // does nothing if `child` has already been visited
    for (int j_child = 0; j_child < n_child; ++j_child) {
      bool assign = true;
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        int coord = math::row_coordinate(n_dim, 2, i_dim, i_child);
        assign = assign && (is_refined(i_dim) || coord == math::row_coordinate(n_dim, 2, i_dim, j_child));
      }
      if (assign) {
        child->_storage.set_child(j_child, grandchildren[i_child][j_child]);
        grandchildren[i_child][j_child]->_storage.set_parent(*child);
      }
    }
  }
}

void Tree::_collapse_aniso_ref() {
  if (is_leaf()) return;
  while (true) {
    for (int i_child = 0; i_child < _n_vert(); ++i_child) {
      if (!_storage.reader().child_addr(i_child).is_local()) return;
      auto child = _storage.child_ptr(i_child);
      if (child->is_leaf()) return;
      // be sure we don't delete the root of a deformed element shape tree
      if (child->get_status() != unprocessed) return;
      for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
        if (child->_get_connection(i_face)) return;
      }
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        if (child->is_refined(i_dim) && is_refined(i_dim)) return;
      }
      for (Address c : child->info().unique_children()) if (!c.is_local()) return;
    }
    for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
      bool any = false;
      bool all = true;
      for (int i_child = 0; i_child < _n_vert(); ++i_child) {
        any = any || _storage.child_ptr(i_child)->is_refined(i_dim);
        all = all && _storage.child_ptr(i_child)->is_refined(i_dim);
      }
      if (any != all) return;
    }
    for (int i_child = 0; i_child < _n_vert(); ++i_child) {
      auto child = _storage.child_ptr(i_child)->_storage.child_ptr(i_child);
      _storage.set_child(i_child, child);
      child->_storage.set_parent(*this);
    }
  }
}

Array<int> Tree::_Transformation::transform(Array<int> ref_level, bool rot) {
  int i_dim = dir.i_dim[!i_side];
  int j_dim = dir.i_dim[i_side];
  Array<int> transformed = ref_level - this_root->ref_level();
  std::swap(transformed[i_dim], transformed[j_dim]);
  int dim0 = i_dim == 0;
  int dim1 = 1 + (i_dim <= 1);
  if (rot && dir.rotate%2) std::swap(transformed[dim0], transformed[dim1]);
  transformed += that_root->ref_level();
  return transformed;
}

void Tree::_Transformation::reverse() {
  i_side = !i_side;
  std::swap(this_root, that_root);
}

}
