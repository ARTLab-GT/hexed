#include <filesystem>
#include <hexed/Checkpoint_vis.hpp>
#include <hexed/Mpi.hpp>
#include <hexed/Tree.hpp>
#include <hexed/Element.hpp>
#include <hexed/Block.hpp>
#include <hexed/Vis_data.hpp>
#include <hexed/Visualizer.hpp>
#include <hexed/vis_variables.hpp>
#include <hexed/hdf5_utils.hpp>
#include <hexed/math.hpp>
#include <hexed/utils.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

// Balanced contiguous partition of `n_items` items among `n_bins` bins.
// Bin `i_bin` owns items [`start`, `start + count`).
static void partition_range(int n_items, int n_bins, int i_bin, int& start, int& count) {
  int base = n_items/n_bins;
  int rem = n_items%n_bins;
  // the first `rem` bins get `base + 1` items, the rest get `base`
  if (i_bin < rem) {
    count = base + 1;
    start = i_bin*(base + 1);
  } else {
    count = base;
    start = rem*(base + 1) + (i_bin - rem)*base;
  }
}

Checkpoint_vis::Checkpoint_vis(std::string file_name, std::shared_ptr<Namespace> space, int max_batch)
: _file_name{file_name}
, _namespace{space}
, _max_batch{max_batch}
, _params{}
{
  HEXED_ASSERT(max_batch >= 1, "`max_batch` must be at least 1.")
  // Read global metadata from the checkpoint. Every checkpoint rank wrote a `.tree.h5` file with
  // identical global attributes, so any existing rank file will do. Read on rank 0 and broadcast.
  int meta[5]; // {checkpoint_world_size, n_dim, row_size, n_var, n_stage}
  double dmeta[4]; // {root_size, origin0, origin1, origin2}
  if (world_rank() == 0) {
    // find the lowest-numbered rank file that exists (rank 0 always exists if any elements exist)
    std::string tree_file = str_cat(file_name, ".rank0.tree.h5");
    HEXED_ASSERT(std::filesystem::exists(tree_file),
                 str_cat("Checkpoint tree file `", tree_file, "` not found."), assert::User_error);
    meta[0] = hdf5_utils::get_attr<int>(tree_file, "world_size");
    meta[1] = hdf5_utils::get_attr<int>(tree_file, "n_dim");
    dmeta[0] = hdf5_utils::get_attr<double>(tree_file, "root_size");
    for (int i_dim = 0; i_dim < 3; ++i_dim) {
      dmeta[1 + i_dim] = hdf5_utils::get_attr<double>(tree_file, str_cat("origin", i_dim));
    }
    std::string mesh_file = str_cat(file_name, ".rank0.mesh.h5");
    HEXED_ASSERT(std::filesystem::exists(mesh_file),
                 str_cat("Checkpoint mesh file `", mesh_file, "` not found."), assert::User_error);
    meta[2] = hdf5_utils::get_attr<int>(mesh_file, "row_size");
    meta[3] = hdf5_utils::get_attr<int>(mesh_file, "n_var");
    meta[4] = hdf5_utils::get_attr<int>(mesh_file, "n_stage");
  }
  #if HEXED_USE_MPI
  MPI_Bcast(meta, 5, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(dmeta, 4, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  #endif
  _checkpoint_world_size = meta[0];
  _params.n_dim = meta[1];
  _params.row_size = meta[2];
  _params.n_var = meta[3];
  _params.n_stage = meta[4];
  _root_size = dmeta[0];
  for (int i_dim = 0; i_dim < 3; ++i_dim) _origin(i_dim) = dmeta[1 + i_dim];
  _basis = std::make_unique<Gauss_legendre>(_params.row_size);
  _shape_basis = std::make_unique<Gauss_lobatto>(_params.row_size);

  // Assign checkpoint (simulation) ranks to visualizing ranks with contiguous load balancing.
  // Running with more visualizing ranks than checkpoint ranks is allowed; the excess ranks simply
  // process no simulation ranks (they still participate in any collective/parallel file write).
  _n_vis_ranks = world_size();
  _vis_rank = world_rank();
  partition_range(_checkpoint_world_size, _n_vis_ranks, _vis_rank, _first_sim_rank, _n_sim_ranks);
}

Int Checkpoint_vis::_count_rank_elements(int sim_rank) {
  std::string state_file = str_cat(_file_name, ".rank", sim_rank, ".state.h5");
  if (!std::filesystem::exists(state_file)) return 0;
  hid_t file = H5Fopen(state_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  hid_t dset = H5Dopen(file, "state", H5P_DEFAULT);
  hid_t sp = H5Dget_space(dset);
  hsize_t dims[3];
  H5Sget_simple_extent_dims(sp, dims, nullptr);
  H5Sclose(sp);
  H5Dclose(dset);
  H5Fclose(file);
  return Int(dims[0]);
}

Int Checkpoint_vis::_count_local_elements() {
  Int n = 0;
  for (int i = 0; i < _n_sim_ranks; ++i) n += _count_rank_elements(_first_sim_rank + i);
  return n;
}

void Checkpoint_vis::_read_geometry(int sim_rank, std::map<Int, std::pair<Array<int>, Array<Int>>>& geom) {
  geom.clear();
  std::string tree_file = str_cat(_file_name, ".rank", sim_rank, ".tree.h5");
  if (!std::filesystem::exists(tree_file)) return;
  int n_dim = _params.n_dim;
  hid_t file = H5Fopen(tree_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  hid_t dset = H5Dopen(file, "trees", H5P_DEFAULT);
  hid_t sp = H5Dget_space(dset);
  hsize_t dims[2];
  H5Sget_simple_extent_dims(sp, dims, nullptr);
  H5Sclose(sp);
  hsize_t n_trees = dims[0];
  hsize_t cols = dims[1];
  int offset = Tree::record_offset();
  // Read the raw records one at a time (bounded memory) and decode the geometry of the leaf elements.
  std::vector<std::byte> row(cols);
  for (hsize_t i_tree = 0; i_tree < n_trees; ++i_tree) {
    hsize_t mem_dims[2] {1, cols};
    hid_t mspace = H5Screate_simple(2, mem_dims, nullptr);
    hsize_t off[2] {i_tree, 0};
    hsize_t stride[2] {1, 1};
    hid_t dspace = H5Dget_space(dset);
    H5Sselect_hyperslab(dspace, H5S_SELECT_SET, off, stride, mem_dims, nullptr);
    H5Dread(dset, H5T_NATIVE_B8, mspace, dspace, H5P_DEFAULT, row.data());
    H5Sclose(dspace);
    H5Sclose(mspace);
    Tree::Reader::Visualization_record rec = Tree::Reader::decode_record(n_dim, row.data() + offset);
    if (rec.element_index < 0) continue; // this branch is not a leaf element
    // Store the integer ref level and coordinates (in the full-size-3 layout the `Tree` expects).
    Array<int> ref_level({3});
    Array<Int> coords({3});
    for (int i_dim = 0; i_dim < 3; ++i_dim) {
      ref_level[i_dim] = i_dim < n_dim ? rec.ref_level[i_dim] : 0;
      coords[i_dim] = i_dim < n_dim ? rec.coords[i_dim] : 0;
    }
    geom.emplace(rec.total_index, std::make_pair(ref_level, coords));
  }
  H5Dclose(dset);
  H5Fclose(file);
}

void Checkpoint_vis::visualize_field(std::string format, std::string name, std::string expr,
                                     int n_sample, bool wireframe) {
  HEXED_ASSERT(_params.n_dim > wireframe, "can only visualize field wireframes in > 1D");
  const int nd = _params.n_dim;
  const int nv = _params.n_vertices();
  const int n_var_numeric = _params.n_var_numeric();
  const int nq = _params.n_qpoint();

  // Determine the output variable names by evaluating the expression once on a dummy element.
  // (mirrors the private `Vis_evaluator` used by `Solver`)
  Interpreter interpreter(std::vector<std::string>{});
  interpreter.variables = _namespace;
  auto assign_field = [this](Namespace& sp, Element& elem) {vis_variables::field(sp, elem, *_basis);};
  std::vector<std::string> var_names;
  {
    Tree::Container dummy_container(nd);
    Tree& dummy_tree = dummy_container.create(1.);
    Element dummy_elem(_params, dummy_tree, true);
    next::Mesh_blocks dummy_blocks(nd, *_shape_basis);
    dummy_elem.create_shape(dummy_blocks);
    auto sub = interpreter.make_sub();
    assign_field(*sub.variables, dummy_elem);
    sub.subspace();
    sub.exec(expr);
    var_names = sub.variables->names();
    std::erase_if(var_names, [&sub](std::string nm) {
      return !sub.variables->lookup<double>(nm) && !sub.variables->lookup<Array<double>>(nm);
    });
  }
  const int n_out_var = var_names.size();

  // Count the elements this visualizing rank will write, so the `Visualizer` knows the block count.
  Int n_local = _count_local_elements();
  Int blocks_per_elem = wireframe ? nd*math::pow(2, nd - 1) : 1;
  Int n_block = n_local*blocks_per_elem;

  // For VTKHDF a single file is written collectively by all visualizing ranks
  // (partition count = number of visualizing ranks). Other formats write per-rank files.
  bool parallel = (format == "vtkhdf") && (_n_vis_ranks > 1);
  std::string file_name = name;
  if (!parallel && HEXED_USE_MPI && _n_vis_ranks > 1) file_name = str_cat(name, "_rank", _vis_rank);
  double time = 0;
  if (auto t = _namespace->lookup<double>("flow_time")) time = *t;

  auto visualizer = Visualizer::create(format, nd, wireframe ? 1 : nd, file_name, var_names,
                                       time, Visualizer::block, parallel, n_block, n_sample, 0, 0);
  printers::log(visualizer->file_description(), "\n");

  // Process each assigned simulation rank, streaming elements in bounded-size batches.
  for (int i_sim = 0; i_sim < _n_sim_ranks; ++i_sim) {
    int sim_rank = _first_sim_rank + i_sim;
    Int n_elem = _count_rank_elements(sim_rank);
    if (n_elem == 0) continue;

    // geometry of every element of this sim rank, keyed by tree total_index
    std::map<Int, std::pair<Array<int>, Array<Int>>> geom;
    _read_geometry(sim_rank, geom);

    std::string mesh_file = str_cat(_file_name, ".rank", sim_rank, ".mesh.h5");
    std::string state_file = str_cat(_file_name, ".rank", sim_rank, ".state.h5");
    hid_t mfile = H5Fopen(mesh_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t sfile = H5Fopen(state_file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t state_dset = H5Dopen(sfile, "state", H5P_DEFAULT);

    // Read the per-category element tables (Cartesian block then deformed block; this is the same
    // global order as the state file).
    hid_t order1_dset = H5Dopen(mfile, "shapes/order1", H5P_DEFAULT);
    hid_t bf_dset = H5Dopen(mfile, "shapes/boundary faces", H5P_DEFAULT);
    hid_t bb_dset = H5Dopen(mfile, "warping", H5P_DEFAULT);
    hid_t corner_dset = H5Dopen(mfile, "elements/glued corners", H5P_DEFAULT);
    std::string cat_names[2] {"cartesian", "deformed"};
    // total_index of each element, in global (state-file) order, plus category and shape record
    std::vector<Int> elem_total_index;
    std::vector<int> elem_is_def;
    std::vector<Int> elem_def_index;
    std::vector<Int> elem_shape_record;
    for (bool is_def : {false, true}) {
      hid_t edset = H5Dopen(mfile, ("elements/" + cat_names[is_def]).c_str(), H5P_DEFAULT);
      hid_t esp = H5Dget_space(edset);
      hsize_t edims[2];
      H5Sget_simple_extent_dims(esp, edims, nullptr);
      H5Sclose(esp);
      for (hsize_t i = 0; i < edims[0]; ++i) {
        elem_total_index.push_back(hdf5_utils::read<Int>(edset, i, 0));
        elem_is_def.push_back(is_def);
        elem_def_index.push_back(is_def ? i : -1);
        elem_shape_record.push_back(is_def ? hdf5_utils::read<Int>(edset, i, 1 + nd) : -1);
      }
      H5Dclose(edset);
    }
    HEXED_ASSERT(Int(elem_total_index.size()) == n_elem,
                 "Mesh and state files disagree on element count.");

    // stream through the elements in batches
    for (Int batch_start = 0; batch_start < n_elem; batch_start += _max_batch) {
      Int batch_end = std::min<Int>(batch_start + _max_batch, n_elem);
      for (Int i_elem = batch_start; i_elem < batch_end; ++i_elem) {
        bool is_def = elem_is_def[i_elem];
        Int total_index = elem_total_index[i_elem];
        auto it = geom.find(total_index);
        HEXED_ASSERT(it != geom.end(), "Element references a tree index absent from the tree file.");
        const Array<int>& ref_level = it->second.first;
        const Array<Int>& coords = it->second.second;

        // Reconstruct a self-contained element on its own single-node tree.
        // Using the file's root size + this element's ref level/coords makes the tree report the
        // exact nominal geometry (including anisotropy) without any hierarchy or connectivity.
        Tree::Container container(nd);
        Tree& tree = container.create(_root_size, _origin, ref_level.copy(), coords.copy());
        Element elem(_params, tree, is_def);
        next::Mesh_blocks blocks(nd, *_shape_basis);
        elem.create_shape(blocks);
        // A deformed child is a glued subregion of a stored fake shape. Restore that parent
        // shape, including its optional boundary warping, then glue this child to the recorded
        // reference-space corners. This is the same geometric reconstruction as the restart reader,
        // without rebuilding any connectivity.
        if (is_def && elem_shape_record[i_elem] >= 0) {
          Int i_shape = elem_shape_record[i_elem];
          Int i_bf = hdf5_utils::read<Int>(bf_dset, i_shape, 0);
          Mat<3> fake_pos = Mat<3>::Zero();
          Mat<3> fake_shape = Mat<3>::Zero();
          for (int i_dim = 0; i_dim < 3; ++i_dim) {
            fake_pos(i_dim) = hdf5_utils::read<double>(order1_dset, i_shape, i_dim);
            fake_shape(i_dim) = hdf5_utils::read<double>(order1_dset, i_shape, 3 + i_dim);
          }
          auto fake = std::make_shared<next::Element_shape>(blocks.create_element(fake_pos, fake_shape, i_bf));
          for (int i_vert = 0; i_vert < nv; ++i_vert) {
            Mat<3> vpos = Mat<3>::Zero();
            for (int i_dim = 0; i_dim < 3; ++i_dim) {
              vpos(i_dim) = hdf5_utils::read<double>(order1_dset, i_shape, 6 + i_vert*3 + i_dim);
            }
            fake->vertex(i_vert).set_pos(vpos);
          }
          if (i_bf != next::Mesh_blocks::no_face) {
            Int i_bb = hdf5_utils::read<Int>(bf_dset, i_shape, 1);
            std::vector<Int> point_shape(nd - 1, _params.row_size);
            point_shape.insert(point_shape.begin(), 3);
            Array<double> points(point_shape);
            for (int i = 0; i < 3*_params.n_face_qpoint(); ++i) {
              points[i] = hdf5_utils::read<double>(bb_dset, i_bb, i);
            }
            fake->boundary_block()->set_points(points);
          }
          std::array<std::vector<double>, 2> corners;
          Int i_def = elem_def_index[i_elem];
          for (int corner_sign : {0, 1}) {
            for (int i_dim = 0; i_dim < nd; ++i_dim) {
              corners[corner_sign].push_back(hdf5_utils::read<double>(corner_dset, i_def,
                                                                        nd*corner_sign + i_dim));
            }
          }
          elem.glue_shape(fake, corners);
        }

        // load the numeric state for this element
        {
          hsize_t sdims[3] {1, hsize_t(n_var_numeric), hsize_t(nq)};
          hid_t mspace = H5Screate_simple(3, sdims, nullptr);
          hsize_t soff[3] {hsize_t(i_elem), 0, 0};
          hsize_t sstride[3] {1, 1, 1};
          hid_t dspace = H5Dget_space(state_dset);
          H5Sselect_hyperslab(dspace, H5S_SELECT_SET, soff, sstride, sdims, nullptr);
          H5Dread(state_dset, H5T_NATIVE_DOUBLE, mspace, dspace, H5P_DEFAULT, elem.state());
          H5Sclose(dspace);
          H5Sclose(mspace);
        }

        // evaluate the visualization expression and write the element
        auto sub = interpreter.make_sub();
        assign_field(*sub.variables, elem);
        sub.exec(expr);
        std::vector<Int> shape = hypercubes(nd + n_out_var, nd, _params.row_size);
        Array<double> qpoints(shape);
        for (int i_dim = 0; i_dim < nd; ++i_dim) {
          qpoints(i_dim) = sub.variables->get<Array<double>>("pos" + std::to_string(i_dim));
        }
        for (int i_var = 0; i_var < n_out_var; ++i_var) {
          sub.variables->assign_array(qpoints(nd + i_var), var_names[i_var]);
        }
        Vis_data vis_dat(qpoints, *_basis);
        if (wireframe) {
          Array<double> edges {vis_dat.edges(n_sample)};
          for (int i_dim = 0; i_dim < nd; ++i_dim) {
            for (int i_edge = 0; i_edge < edges(i_dim).shape()[0]; ++i_edge) {
              visualizer->write_block(edges(i_dim)(i_edge)(0, nd), edges(i_dim)(i_edge)(nd, nd + n_out_var));
            }
          }
        } else {
          Array<double> interior {vis_dat.interior(n_sample)};
          visualizer->write_block(interior(0, nd), interior(nd, nd + n_out_var));
        }
      }
    }
    H5Dclose(corner_dset);
    H5Dclose(bb_dset);
    H5Dclose(bf_dset);
    H5Dclose(order1_dset);
    H5Dclose(state_dset);
    H5Fclose(sfile);
    H5Fclose(mfile);
  }
  // With MPIO, `H5Fclose` (in the `Visualizer` destructor) is collective; synchronize so that
  // ranks with few elements do not race ahead of ranks still writing.
  #if HEXED_USE_MPI
  if (parallel) MPI_Barrier(MPI_COMM_WORLD);
  #endif
}

void Checkpoint_vis::_update_latest(std::string format, std::string wd, std::string object_name,
                                    std::string file_name) {
  // The rank suffix that `visualize_field` appended to the file it just wrote.
  bool parallel = (format == "vtkhdf") && (_n_vis_ranks > 1);
  std::string rank_str = (!parallel && HEXED_USE_MPI && _n_vis_ranks > 1) ? str_cat("_rank", _vis_rank) : "";
  if (format == "xdmf") {
    std::string latest = wd + object_name + "_latest1" + rank_str + ".xmf";
    if (std::filesystem::exists(latest)) {
      std::filesystem::copy_file(latest, wd + object_name + "_latest0" + rank_str + ".xmf",
                                 std::filesystem::copy_options::overwrite_existing);
    }
    if (std::filesystem::exists(file_name + rank_str + ".xmf")) {
      std::filesystem::copy_file(file_name + rank_str + ".xmf", latest,
                                 std::filesystem::copy_options::overwrite_existing);
    }
  } else if (format == "vtkhdf") {
    // vtkhdf writes a single (possibly parallel) file, so only one rank manages the symlinks
    if (_vis_rank != 0) return;
    std::string latest = wd + object_name + "_latest1.vtkhdf";
    if (std::filesystem::exists(latest)) {
      std::filesystem::rename(latest, wd + object_name + "_latest0.vtkhdf");
    }
    if (std::filesystem::exists(file_name + ".vtkhdf")) {
      force_symlink(file_name + ".vtkhdf", latest);
    }
  }
}

void Checkpoint_vis::visualize(std::string suffix) {
  std::string wd;
  if (auto w = _namespace->lookup<std::string>("working_dir")) wd = *w;
  int n_sample = 10;
  if (auto n = _namespace->lookup<int>("vis_n_sample")) n_sample = *n;
  bool do_field = true;
  if (auto f = _namespace->lookup<int>("vis_field")) do_field = *f;
  if (!do_field) return;
  bool do_edges = false;
  if (auto e = _namespace->lookup<int>("vis_edges")) do_edges = *e;
  for (std::string format : {"xdmf", "tecplot", "csv", "vtkhdf"}) {
    auto on = _namespace->lookup<int>("vis_" + format);
    if (!on || !*on) continue;
    std::string field_name = wd + "field" + suffix;
    std::string field_vars = _namespace->get<std::string>("vis_field_vars");
    visualize_field(format, field_name, field_vars, n_sample, false);
    _update_latest(format, wd, "field", field_name);
    // field edges (wireframe) if requested and dimensionality allows
    if (do_edges && _params.n_dim + 1 > 2) {
      std::string edge_name = wd + "field_edges" + suffix;
      std::string edge_vars = _namespace->get<std::string>("vis_field_edges_vars");
      visualize_field(format, edge_name, edge_vars, n_sample, true);
      _update_latest(format, wd, "field_edges", edge_name);
    }
  }
}

}
