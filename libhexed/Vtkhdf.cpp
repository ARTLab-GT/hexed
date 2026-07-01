#include <Vtkhdf.hpp>
#include <Row_index.hpp>
#include <math.hpp>
#include <assert.hpp>
#include <Printer.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#include <H5FDmpio.h>
#endif

namespace hexed {

static constexpr unsigned char vtk_line = 3;
static constexpr unsigned char vtk_tri  = 5;
static constexpr unsigned char vtk_quad = 9;
static constexpr unsigned char vtk_tet  = 10;
static constexpr unsigned char vtk_hex  = 12;

Vtkhdf::Vtkhdf(int n_dim_geom, int n_dim_topo, std::string file_name,
               std::vector<std::string> var_names, double /*time*/,
               elem_type element_type, bool parallel,
               Int n_block, int row_size, Int n_unstruct_vert, Int n_unstruct_elem)
: _n_dim_geom{n_dim_geom}
, _n_dim_topo{n_dim_topo}
, _file_name{file_name}
, _n_var{(int)var_names.size()}
, _var_names{var_names}
, _row_size{row_size}
, _n_block{n_block}
, _n_unstruct_vert{n_unstruct_vert}
, _n_unstruct_elem{n_unstruct_elem}
, _parallel{parallel}
, _node_inds(math::pow(2, n_dim_topo), n_dim_topo)
{
  printers::log("start construct Vtkhdf\n");
  HEXED_ASSERT(!parallel || HEXED_USE_MPI, "`parallel = true` requires MPI support.")
  HEXED_ASSERT(_n_dim_topo > 0 && _n_dim_topo <= 3, "invalid topological dimensionality")
  HEXED_ASSERT(_n_dim_geom >= 1 && _n_dim_geom <= 3, "invalid geometric dimensionality")

  // set up topology helpers
  if (element_type == block) {
    if (_n_dim_topo == 1) {
      _cell_type = vtk_line;
      _node_inds << 0, 1;
      _permutation = {0, 1};
    } else if (_n_dim_topo == 2) {
      _cell_type = vtk_quad;
      _node_inds << 0,0, 1,0, 1,1, 0,1;
      _permutation = {0, 1, 3, 2};
    } else {
      _cell_type = vtk_hex;
      _node_inds << 0,0,0, 1,0,0, 1,1,0, 0,1,0, 0,0,1, 1,0,1, 1,1,1, 0,1,1;
      _permutation = {0, 1, 3, 2, 4, 5, 7, 6};
    }
  } else {
    if      (_n_dim_topo == 1) _cell_type = vtk_line;
    else if (_n_dim_topo == 2) _cell_type = vtk_tri;
    else                       _cell_type = vtk_tet;
    int n_vert = _n_dim_topo + 1;
    _permutation.resize(n_vert);
    for (int i = 0; i < n_vert; ++i) _permutation[i] = i;
  }

  // compute expected totals (local, per-rank)
  // if row_size==0, n_unstruct_vert/n_unstruct_elem give the block totals directly (varying row_size case)
  Int block_cells = (row_size > 0) ? math::pow(row_size - 1, _n_dim_topo) : 0;
  Int block_verts = (row_size > 0) ? math::pow(row_size,     _n_dim_topo) : 0;
  Int n_elem_vert = math::pow(2, _n_dim_topo);
  Int unstruct_n_vert_per_elem = _permutation.size();
  if (row_size > 0) {
    _exp_verts = n_block*block_verts + n_unstruct_vert;
    _exp_cells = n_block*block_cells + n_unstruct_elem;
    _exp_conn  = n_block*block_cells*n_elem_vert + n_unstruct_elem*unstruct_n_vert_per_elem;
  } else {
    // row_size==0: n_unstruct_vert/n_unstruct_elem are the direct block totals; n_block must be 0
    HEXED_ASSERT(n_block == 0, "n_block must be 0 when row_size==0")
    _exp_verts = n_unstruct_vert;
    _exp_cells = n_unstruct_elem;
    // connectivity: each cell has n_elem_vert entries (block type)
    _exp_conn = n_unstruct_elem*n_elem_vert;
  }

  // global totals (= local totals in serial; gathered in parallel)
  Int global_verts = _exp_verts;
  Int global_cells = _exp_cells;
  Int global_conn  = _exp_conn;
  int nranks = 1, rank = 0;
  #if HEXED_USE_MPI
  if (_parallel) {
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    // gather per-rank counts to compute offsets and global totals
    std::vector<Int> all_verts(nranks), all_cells(nranks), all_conn(nranks);
    MPI_Allgather(&_exp_verts, 1, MPI_LONG, all_verts.data(), 1, MPI_LONG, MPI_COMM_WORLD);
    MPI_Allgather(&_exp_cells, 1, MPI_LONG, all_cells.data(), 1, MPI_LONG, MPI_COMM_WORLD);
    MPI_Allgather(&_exp_conn,  1, MPI_LONG, all_conn.data(),  1, MPI_LONG, MPI_COMM_WORLD);
    global_verts = global_cells = global_conn = 0;
    for (int r = 0; r < nranks; ++r) {
      global_verts += all_verts[r];
      global_cells += all_cells[r];
      global_conn  += all_conn[r];
    }
    for (int r = 0; r < rank; ++r) {
      _vert_offset += all_verts[r];
      _cell_offset += all_cells[r];
      _conn_offset += all_conn[r];
    }
    _off_offset = _cell_offset + rank; // each partition writes _exp_cells+1 offsets
  }
  #endif

  // open/create file
  hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
  #if HEXED_USE_MPI
  if (_parallel) {
    H5Pset_fapl_mpio(fapl, MPI_COMM_WORLD, MPI_INFO_NULL);
    // require HDF5 >= 1.10: mark all metadata ops as collective so H5Dget_space etc. don't
    // serialize independently between ranks when called from write_block/write_unstruct
    H5Pset_all_coll_metadata_ops(fapl, true);
    H5Pset_coll_metadata_write(fapl, true);
  }
  #endif
  _file = H5Fcreate((_file_name + ".vtkhdf").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl);
  H5Pclose(fapl);
  _root = H5Gcreate(_file, "VTKHDF", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

  // attributes
  {
    hsize_t dim = 2;
    hid_t dsp = H5Screate_simple(1, &dim, nullptr);
    int version[2] = {2, 0};
    hid_t attr = H5Acreate(_root, "Version", H5T_NATIVE_INT, dsp, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(attr, H5T_NATIVE_INT, version);
    H5Aclose(attr); H5Sclose(dsp);
  }
  {
    hid_t str_type = H5Tcopy(H5T_C_S1);
    H5Tset_size(str_type, H5T_VARIABLE);
    hid_t dsp = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate(_root, "Type", str_type, dsp, H5P_DEFAULT, H5P_DEFAULT);
    const char* type_str = "UnstructuredGrid";
    H5Awrite(attr, str_type, &type_str);
    H5Aclose(attr); H5Sclose(dsp); H5Tclose(str_type);
  }

  // dataset transfer property list — use collective I/O so all ranks participate in each H5Dwrite
  _dxpl = H5Pcreate(H5P_DATASET_XFER);
  #if HEXED_USE_MPI
  if (_parallel) H5Pset_dxpl_mpio(_dxpl, H5FD_MPIO_COLLECTIVE);
  #endif

  // helper: create a 1D dataset
  auto make_1d = [&](hid_t grp, const char* name, hid_t dtype, hsize_t n) -> hid_t {
    hid_t dsp = H5Screate_simple(1, &n, nullptr);
    hid_t dset = H5Dcreate(grp, name, dtype, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Sclose(dsp);
    return dset;
  };

  // partition metadata datasets (one entry per rank) — created now, written in destructor
  hsize_t n_parts = nranks;
  H5Dclose(make_1d(_root, "NumberOfPoints",          H5T_NATIVE_LONG, n_parts));
  H5Dclose(make_1d(_root, "NumberOfCells",           H5T_NATIVE_LONG, n_parts));
  H5Dclose(make_1d(_root, "NumberOfConnectivityIds", H5T_NATIVE_LONG, n_parts));

  // Points: (global_verts, 3)
  {
    hsize_t dims[2] = {hsize_t(global_verts), 3};
    hid_t dsp = H5Screate_simple(2, dims, nullptr);
    _dset_points = H5Dcreate(_root, "Points", H5T_NATIVE_DOUBLE, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Sclose(dsp);
  }
  _dset_conn  = make_1d(_root, "Connectivity", H5T_NATIVE_LONG, hsize_t(global_conn));
  // Offsets: global_cells + nranks (each partition contributes _exp_cells+1 local offsets)
  _dset_off   = make_1d(_root, "Offsets", H5T_NATIVE_LONG, hsize_t(global_cells + nranks));
  _dset_types = make_1d(_root, "Types",   H5T_NATIVE_UCHAR, hsize_t(global_cells));

  // cache file-side dataspaces — all H5Dget_space calls happen here collectively in the constructor,
  // not per-block in write_block/write_unstruct where ranks may call them a different number of times
  _fspace_points = H5Dget_space(_dset_points);
  _fspace_conn   = H5Dget_space(_dset_conn);
  _fspace_off    = H5Dget_space(_dset_off);
  _fspace_types  = H5Dget_space(_dset_types);

  // write the leading 0 of this partition's Offsets slice
  {
    long zero = 0;
    _write_slice_1d(_dset_off, _fspace_off, H5T_NATIVE_LONG, &zero, 1, _off_offset);
  }

  // PointData datasets
  if (_n_var > 0) {
    hid_t pd = H5Gcreate(_root, "PointData", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    for (int i = 0; i < _n_var; ++i) {
      _dset_vars.push_back(make_1d(pd, _var_names[i].c_str(), H5T_NATIVE_DOUBLE, hsize_t(global_verts)));
      _fspace_vars.push_back(H5Dget_space(_dset_vars.back()));
    }
    H5Gclose(pd);
  }
  printers::log("end construct Vtkhdf\n");
}

void Vtkhdf::_write_slice_1d(hid_t dset, hid_t fspace, hid_t dtype, const void* data, hsize_t local_n, hsize_t file_offset) {
  hid_t mspace = H5Screate_simple(1, &local_n, nullptr);
  if (local_n > 0) {
    H5Sselect_hyperslab(fspace, H5S_SELECT_SET, &file_offset, nullptr, &local_n, nullptr);
  } else {
    H5Sselect_none(fspace); H5Sselect_none(mspace);
  }
  H5Dwrite(dset, dtype, mspace, fspace, _dxpl, data);
  H5Sclose(mspace);
}

void Vtkhdf::_write_slice_2d(hid_t dset, hid_t fspace, hid_t dtype, const void* data, hsize_t rows, hsize_t file_row_offset) {
  hid_t mspace;
  if (rows > 0) {
    hsize_t mdims[2] = {rows, 3};
    mspace = H5Screate_simple(2, mdims, nullptr);
    hsize_t start[2] = {file_row_offset, 0};
    hsize_t count[2] = {rows, 3};
    H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, nullptr, count, nullptr);
  } else {
    hsize_t mdims[2] = {0, 3};
    mspace = H5Screate_simple(2, mdims, nullptr);
    H5Sselect_none(fspace); H5Sselect_none(mspace);
  }
  H5Dwrite(dset, dtype, mspace, fspace, _dxpl, data);
  H5Sclose(mspace);
}

Vtkhdf::~Vtkhdf() {
  printers::log("start destroy Vtkhdf\n");
  // write partition metadata
  int rank = 0, nranks = 1;
  #if HEXED_USE_MPI
  if (_parallel) { MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &nranks); }
  #endif
  {
    long n_pts = _exp_verts, n_cells = _exp_cells, n_conn = _exp_conn;
    hid_t dset, fspace;
    dset = H5Dopen(_root, "NumberOfPoints",          H5P_DEFAULT); fspace = H5Dget_space(dset);
    _write_slice_1d(dset, fspace, H5T_NATIVE_LONG, &n_pts,   1, rank); H5Sclose(fspace); H5Dclose(dset);
    dset = H5Dopen(_root, "NumberOfCells",           H5P_DEFAULT); fspace = H5Dget_space(dset);
    _write_slice_1d(dset, fspace, H5T_NATIVE_LONG, &n_cells, 1, rank); H5Sclose(fspace); H5Dclose(dset);
    dset = H5Dopen(_root, "NumberOfConnectivityIds", H5P_DEFAULT); fspace = H5Dget_space(dset);
    _write_slice_1d(dset, fspace, H5T_NATIVE_LONG, &n_conn,  1, rank); H5Sclose(fspace); H5Dclose(dset);
  }
  H5Sclose(_fspace_points);
  H5Sclose(_fspace_conn);
  H5Sclose(_fspace_off);
  H5Sclose(_fspace_types);
  for (hid_t s : _fspace_vars) H5Sclose(s);
  H5Dclose(_dset_points);
  H5Dclose(_dset_conn);
  H5Dclose(_dset_off);
  H5Dclose(_dset_types);
  for (hid_t d : _dset_vars) H5Dclose(d);
  H5Pclose(_dxpl);
  H5Gclose(_root);
  H5Fclose(_file);
  // assert after closing so handles are always released even if assertions fire
  if (_row_size > 0) {
    HEXED_ASSERT(_n_blocks_written == _n_block,
                 "number of write_block calls does not match n_block specified in constructor");
  }
  HEXED_ASSERT(_n_verts == _exp_verts,
               "total vertices written does not match specification");
  HEXED_ASSERT(_n_cells == _exp_cells,
               "total cells written does not match specification");
  printers::log("end destroy Vtkhdf\n");
}

void Vtkhdf::write_block(Array<double> pos, Array<double> vars) {
  printers::log("start Vtkhdf::write_block\n");
  HEXED_ASSERT(pos.order() == _n_dim_topo + 1, "input arrays have wrong order")
  int row_size = pos.shape()[1];
  if (_row_size > 0) {
    HEXED_ASSERT(row_size == _row_size, "block row_size does not match specification")
  }
  if (_n_var) {
    HEXED_ASSERT(vars.shape()[0] == _n_var, "`vars` has wrong number of rows")
    HEXED_ASSERT(pos(0).same_shape(vars(0)), "`pos` and `vars` must have compatible shape")
  }
  int n_point     = math::pow(row_size, _n_dim_topo);
  int n_elem_vert = math::pow(2, _n_dim_topo);
  int n_cells_here = math::pow(row_size - 1, _n_dim_topo);

  // build connectivity and offsets for this block (local indices starting from 0)
  std::vector<long> conn;
  std::vector<long> off;
  std::vector<unsigned char> types;
  conn.reserve(n_cells_here * n_elem_vert);
  off.reserve(n_cells_here);
  types.resize(n_cells_here, _cell_type);
  int local_conn = 0;
  for (int i_elem = 0; i_elem < n_cells_here; ++i_elem) {
    for (int i_vert = 0; i_vert < n_elem_vert; ++i_vert) {
      int i_node = 0;
      for (int i_dim = 0; i_dim < _n_dim_topo; ++i_dim) {
        int row = (i_elem / Row_index(_n_dim_topo, row_size - 1, i_dim).stride) % (row_size - 1)
                  + _node_inds(i_vert, i_dim);
        i_node += row * Row_index(_n_dim_topo, row_size, i_dim).stride;
      }
      conn.push_back(i_node + _n_verts); // offset by partition-local vert count
    }
    local_conn += n_elem_vert;
    off.push_back(local_conn + (int)_n_conn); // cumulative within partition
  }

  // build points array (n_point rows x 3 cols)
  std::vector<double> pts(n_point * 3);
  for (int i_point = 0; i_point < n_point; ++i_point) {
    for (int i_dim = 0; i_dim < 3; ++i_dim) {
      pts[i_point*3 + i_dim] = (i_dim < _n_dim_geom) ? pos(i_dim)[i_point] : 0.0;
    }
  }

  // write to file
  _write_slice_2d(_dset_points, _fspace_points, H5T_NATIVE_DOUBLE, pts.data(), n_point, _vert_offset + _n_verts);
  _write_slice_1d(_dset_conn,   _fspace_conn,   H5T_NATIVE_LONG,   conn.data(), conn.size(), _conn_offset + _n_conn);
  // Offsets: write n_cells_here values at _off_offset + 1 + _n_cells (skip the leading 0 already written)
  _write_slice_1d(_dset_off,    _fspace_off,    H5T_NATIVE_LONG,   off.data(),  off.size(),  _off_offset + 1 + _n_cells);
  _write_slice_1d(_dset_types,  _fspace_types,  H5T_NATIVE_UCHAR,  types.data(), types.size(), _cell_offset + _n_cells);
  for (int i_var = 0; i_var < _n_var; ++i_var) {
    std::vector<double> vdata(n_point);
    for (int i = 0; i < n_point; ++i) vdata[i] = vars(i_var)[i];
    _write_slice_1d(_dset_vars[i_var], _fspace_vars[i_var], H5T_NATIVE_DOUBLE, vdata.data(), n_point, _vert_offset + _n_verts);
  }

  _n_verts += n_point;
  _n_conn  += conn.size();
  _n_cells += n_cells_here;
  ++_n_blocks_written;
  printers::log("end Vtkhdf::write_block\n");
}

void Vtkhdf::write_unstruct(Array<Int> elements, Array<double> pos, Array<double> vars) {
  int n_elem_vert = _permutation.size();
  HEXED_ASSERT(elements.order() == 2, "`elements` must be 2D")
  HEXED_ASSERT(elements.shape()[1] == n_elem_vert, "`elements` has wrong number of columns")
  HEXED_ASSERT(pos.order() == 2, "`pos` must be 2D")
  HEXED_ASSERT(pos.shape()[0] == _n_dim_geom, "`pos` must have `n_dim_geom` rows")
  int n_vert = pos.shape()[1];
  int n_elem = elements.shape()[0];
  if (_n_var) {
    HEXED_ASSERT(vars.order() == 2, "`vars` must be 2D")
    HEXED_ASSERT(vars.shape()[0] == _n_var, "`vars` must have `n_var` rows")
    HEXED_ASSERT(vars.shape()[1] == n_vert, "`vars` and `pos` must have the same number of columns")
  }

  // connectivity (local indices within this call, offset by _n_verts within partition)
  std::vector<long> conn;
  std::vector<long> off;
  std::vector<unsigned char> types(n_elem, _cell_type);
  conn.reserve(n_elem * n_elem_vert);
  off.reserve(n_elem);
  int local_conn = 0;
  for (int i_elem = 0; i_elem < n_elem; ++i_elem) {
    for (int i_vert = 0; i_vert < n_elem_vert; ++i_vert) {
      conn.push_back(elements(i_elem)[_permutation[i_vert]] + _n_verts);
    }
    local_conn += n_elem_vert;
    off.push_back(local_conn + (int)(_n_conn)); // absolute within partition
  }

  // points
  std::vector<double> pts(n_vert * 3);
  for (int i = 0; i < n_vert; ++i) {
    for (int d = 0; d < 3; ++d) pts[i*3 + d] = (d < _n_dim_geom) ? pos(d)[i] : 0.0;
  }

  _write_slice_2d(_dset_points, _fspace_points, H5T_NATIVE_DOUBLE, pts.data(), n_vert, _vert_offset + _n_verts);
  _write_slice_1d(_dset_conn,   _fspace_conn,   H5T_NATIVE_LONG,   conn.data(), conn.size(), _conn_offset + _n_conn);
  _write_slice_1d(_dset_off,    _fspace_off,    H5T_NATIVE_LONG,   off.data(),  off.size(),  _off_offset + 1 + _n_cells);
  _write_slice_1d(_dset_types,  _fspace_types,  H5T_NATIVE_UCHAR,  types.data(), types.size(), _cell_offset + _n_cells);
  for (int i_var = 0; i_var < _n_var; ++i_var) {
    std::vector<double> vdata(n_vert);
    for (int i = 0; i < n_vert; ++i) vdata[i] = vars(i_var)[i];
    _write_slice_1d(_dset_vars[i_var], _fspace_vars[i_var], H5T_NATIVE_DOUBLE, vdata.data(), n_vert, _vert_offset + _n_verts);
  }

  _n_verts += n_vert;
  _n_conn  += conn.size();
  _n_cells += n_elem;
}

std::string Vtkhdf::file_description() {
  return _file_name + ".vtkhdf";
}

}
