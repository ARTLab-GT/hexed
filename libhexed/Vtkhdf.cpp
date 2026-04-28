#include <Vtkhdf.hpp>
#include <Row_index.hpp>
#include <math.hpp>
#include <assert.hpp>
#include <Eigen/Dense>
#if HEXED_USE_MPI
#include <mpi.h>
#include <H5FDmpio.h>
#endif

namespace hexed {

// VTK cell type codes
static constexpr unsigned char vtk_line = 3;
static constexpr unsigned char vtk_tri  = 5;
static constexpr unsigned char vtk_quad = 9;
static constexpr unsigned char vtk_tet  = 10;
static constexpr unsigned char vtk_hex  = 12;

Vtkhdf::Vtkhdf(int n_dim_geom, int n_dim_topo, std::string file_name, std::vector<std::string> var_names,
               double /*time*/, elem_type element_type, bool parallel)
: _n_dim_geom{n_dim_geom}
, _n_dim_topo{n_dim_topo}
, _file_name{file_name}
, _n_var{(int)var_names.size()}
, _var_names{var_names}
, _point_data(var_names.size())
, _node_inds(math::pow(2, n_dim_topo), n_dim_topo)
, _parallel{parallel}
{
  HEXED_ASSERT(!parallel || HEXED_USE_MPI, "`parallel = true` requires Hexed to be compiled with MPI support.")
  HEXED_ASSERT(_n_dim_topo > 0 && _n_dim_topo <= 3, "invalid topological dimensionality");
  HEXED_ASSERT(_n_dim_geom >= 1 && _n_dim_geom <= 3, "invalid geometric dimensionality");
  _offsets.push_back(0);
  if (element_type == block) {
    if (_n_dim_topo == 1) {
      _cell_type = vtk_line;
      _node_inds << 0, 1;
      _permutation = {0, 1};
    } else if (_n_dim_topo == 2) {
      _cell_type = vtk_quad;
      // VTK quad: (0,0),(1,0),(1,1),(0,1)
      _node_inds <<
        0, 0,
        1, 0,
        1, 1,
        0, 1;
      _permutation = {0, 1, 3, 2};
    } else {
      _cell_type = vtk_hex;
      // VTK hex: (0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)
      _node_inds <<
        0, 0, 0,
        1, 0, 0,
        1, 1, 0,
        0, 1, 0,
        0, 0, 1,
        1, 0, 1,
        1, 1, 1,
        0, 1, 1;
      _permutation = {0, 1, 3, 2, 4, 5, 7, 6};
    }
  } else {
    if      (_n_dim_topo == 1) _cell_type = vtk_line;
    else if (_n_dim_topo == 2) _cell_type = vtk_tri;
    else                       _cell_type = vtk_tet;
    int n_vert = _n_dim_topo + 1;
    _permutation.resize(n_vert);
    for (int i = 0; i < n_vert; ++i) _permutation[i] = i;
    // node_inds not used for simplex write_block (simplex uses write_unstruct)
  }
}

Vtkhdf::~Vtkhdf() {
  #if HEXED_USE_MPI
  if (_parallel) {
    // gather counts from all ranks
    int rank, nranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    std::vector<int> all_nverts(nranks), all_ncells(nranks), all_nconn(nranks);
    MPI_Allgather(&_n_verts, 1, MPI_INT, all_nverts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Allgather(&_n_cells, 1, MPI_INT, all_ncells.data(), 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Allgather(&_n_conn,  1, MPI_INT, all_nconn.data(),  1, MPI_INT, MPI_COMM_WORLD);
    long total_verts = 0, total_cells = 0, total_conn = 0;
    for (int r = 0; r < nranks; ++r) {
      total_verts += all_nverts[r];
      total_cells += all_ncells[r];
      total_conn  += all_nconn[r];
    }
    long vert_offset = 0, cell_offset = 0, conn_offset = 0;
    for (int r = 0; r < rank; ++r) {
      vert_offset += all_nverts[r];
      cell_offset += all_ncells[r];
      conn_offset += all_nconn[r];
    }
    // connectivity indices and offsets stay local (per-partition, starting from 0)

    // open file with MPI-IO
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    H5Pset_fapl_mpio(fapl, MPI_COMM_WORLD, MPI_INFO_NULL);
    hid_t file = H5Fcreate((_file_name + ".vtkhdf").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl);
    H5Pclose(fapl);
    hid_t root = H5Gcreate(file, "VTKHDF", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    // Version attribute
    {
      hsize_t dim = 2;
      hid_t dsp = H5Screate_simple(1, &dim, nullptr);
      int version[2] = {2, 0};
      hid_t attr = H5Acreate(root, "Version", H5T_NATIVE_INT, dsp, H5P_DEFAULT, H5P_DEFAULT);
      H5Awrite(attr, H5T_NATIVE_INT, version);
      H5Aclose(attr); H5Sclose(dsp);
    }
    // Type attribute
    {
      hid_t str_type = H5Tcopy(H5T_C_S1);
      H5Tset_size(str_type, H5T_VARIABLE);
      hid_t dsp = H5Screate(H5S_SCALAR);
      hid_t attr = H5Acreate(root, "Type", str_type, dsp, H5P_DEFAULT, H5P_DEFAULT);
      const char* type_str = "UnstructuredGrid";
      H5Awrite(attr, str_type, &type_str);
      H5Aclose(attr); H5Sclose(dsp); H5Tclose(str_type);
    }

    hid_t dxpl = H5Pcreate(H5P_DATASET_XFER);
    H5Pset_dxpl_mpio(dxpl, H5FD_MPIO_COLLECTIVE);

    // helper: create 1D dataset of given total size, each rank writes its slice
    auto write_1d_parallel = [&](hid_t grp, const char* name, hid_t dtype, const void* data, hsize_t local_n, hsize_t global_n, hsize_t offset) {
      hid_t fspace = H5Screate_simple(1, &global_n, nullptr);
      hid_t dset = H5Dcreate(grp, name, dtype, fspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      hid_t mspace = H5Screate_simple(1, &local_n, nullptr);
      if (local_n > 0) {
        H5Sselect_hyperslab(fspace, H5S_SELECT_SET, &offset, nullptr, &local_n, nullptr);
      } else {
        H5Sselect_none(fspace);
        H5Sselect_none(mspace);
      }
      H5Dwrite(dset, dtype, mspace, fspace, dxpl, data);
      H5Sclose(mspace); H5Sclose(fspace); H5Dclose(dset);
    };

    // Partition metadata (one entry per rank)
    {
      hsize_t global_n = nranks, offset = rank;
      long n_pts = _n_verts, n_cells = _n_cells, n_conn = _n_conn;
      write_1d_parallel(root, "NumberOfPoints",          H5T_NATIVE_LONG, &n_pts,   1, global_n, offset);
      write_1d_parallel(root, "NumberOfCells",           H5T_NATIVE_LONG, &n_cells, 1, global_n, offset);
      write_1d_parallel(root, "NumberOfConnectivityIds", H5T_NATIVE_LONG, &n_conn,  1, global_n, offset);
    }
    // Points: (total_verts, 3)
    {
      hsize_t global_dims[2] = {hsize_t(total_verts), 3};
      hid_t fspace = H5Screate_simple(2, global_dims, nullptr);
      hid_t dset = H5Dcreate(root, "Points", H5T_NATIVE_DOUBLE, fspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      hsize_t local_dims[2] = {hsize_t(_n_verts), 3};
      hid_t mspace = H5Screate_simple(2, local_dims, nullptr);
      hsize_t start[2] = {hsize_t(vert_offset), 0};
      hsize_t count[2] = {hsize_t(_n_verts), 3};
      if (_n_verts > 0) {
        H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, nullptr, count, nullptr);
      } else {
        H5Sselect_none(fspace); H5Sselect_none(mspace);
      }
      H5Dwrite(dset, H5T_NATIVE_DOUBLE, mspace, fspace, dxpl, _points.data());
      H5Sclose(mspace); H5Sclose(fspace); H5Dclose(dset);
    }
    // Connectivity
    {
      std::vector<long> conn(_connectivity.begin(), _connectivity.end());
      write_1d_parallel(root, "Connectivity", H5T_NATIVE_LONG, conn.data(), conn.size(), total_conn, conn_offset);
    }
    // Offsets: each partition writes its own _n_cells+1 local offsets (starting from 0)
    // total size = total_cells + nranks
    {
      std::vector<long> off(_offsets.begin(), _offsets.end());
      hsize_t global_n = total_cells + nranks;
      hsize_t local_n  = hsize_t(_n_cells + 1);
      hsize_t offset   = hsize_t(cell_offset + rank);
      write_1d_parallel(root, "Offsets", H5T_NATIVE_LONG, off.data(), local_n, global_n, offset);
    }
    // Types
    write_1d_parallel(root, "Types", H5T_NATIVE_UCHAR, _types.data(), _types.size(), total_cells, cell_offset);
    // PointData
    if (_n_var > 0) {
      hid_t pd = H5Gcreate(root, "PointData", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      for (int i = 0; i < _n_var; ++i) {
        write_1d_parallel(pd, _var_names[i].c_str(), H5T_NATIVE_DOUBLE, _point_data[i].data(),
                          _point_data[i].size(), total_verts, vert_offset);
      }
      H5Gclose(pd);
    }
    H5Pclose(dxpl);
    H5Gclose(root);
    H5Fclose(file);
    return;
  }
  #endif
  // serial path
  hid_t file = H5Fcreate((_file_name + ".vtkhdf").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  hid_t root = H5Gcreate(file, "VTKHDF", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  // Version attribute
  {
    hsize_t dim = 2;
    hid_t dsp = H5Screate_simple(1, &dim, nullptr);
    int version[2] = {2, 0};
    hid_t attr = H5Acreate(root, "Version", H5T_NATIVE_INT, dsp, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(attr, H5T_NATIVE_INT, version);
    H5Aclose(attr); H5Sclose(dsp);
  }
  // Type attribute
  {
    hid_t str_type = H5Tcopy(H5T_C_S1);
    H5Tset_size(str_type, H5T_VARIABLE);
    hid_t dsp = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate(root, "Type", str_type, dsp, H5P_DEFAULT, H5P_DEFAULT);
    const char* type_str = "UnstructuredGrid";
    H5Awrite(attr, str_type, &type_str);
    H5Aclose(attr); H5Sclose(dsp); H5Tclose(str_type);
  }
  auto write_1d = [&](const char* name, hid_t dtype, const void* data, hsize_t n) {
    hid_t dsp = H5Screate_simple(1, &n, nullptr);
    hid_t dset = H5Dcreate(root, name, dtype, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
    H5Dclose(dset); H5Sclose(dsp);
  };
  // Partition metadata (single partition)
  {
    long n_pts = _n_verts, n_cells = _n_cells, n_conn = _n_conn;
    write_1d("NumberOfPoints",          H5T_NATIVE_LONG, &n_pts,   1);
    write_1d("NumberOfCells",           H5T_NATIVE_LONG, &n_cells, 1);
    write_1d("NumberOfConnectivityIds", H5T_NATIVE_LONG, &n_conn,  1);
  }
  // Points: (n_verts, 3)
  {
    hsize_t dims[2] = {hsize_t(_n_verts), 3};
    hid_t dsp = H5Screate_simple(2, dims, nullptr);
    hid_t dset = H5Dcreate(root, "Points", H5T_NATIVE_DOUBLE, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, _points.data());
    H5Dclose(dset); H5Sclose(dsp);
  }
  // Connectivity
  {
    std::vector<long> conn(_connectivity.begin(), _connectivity.end());
    write_1d("Connectivity", H5T_NATIVE_LONG, conn.data(), conn.size());
  }
  // Offsets
  {
    std::vector<long> off(_offsets.begin(), _offsets.end());
    write_1d("Offsets", H5T_NATIVE_LONG, off.data(), off.size());
  }
  // Types
  write_1d("Types", H5T_NATIVE_UCHAR, _types.data(), _types.size());
  // PointData
  if (_n_var > 0) {
    hid_t pd = H5Gcreate(root, "PointData", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    for (int i = 0; i < _n_var; ++i) {
      hsize_t n = _point_data[i].size();
      hid_t dsp = H5Screate_simple(1, &n, nullptr);
      hid_t dset = H5Dcreate(pd, _var_names[i].c_str(), H5T_NATIVE_DOUBLE, dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, _point_data[i].data());
      H5Dclose(dset); H5Sclose(dsp);
    }
    H5Gclose(pd);
  }
  H5Gclose(root);
  H5Fclose(file);
}

void Vtkhdf::write_block(Array<double> pos, Array<double> vars) {
  HEXED_ASSERT(pos.order() == _n_dim_topo + 1, "input arrays have wrong order");
  if (_n_var) {
    HEXED_ASSERT(vars.shape()[0] == _n_var, "`vars` has wrong number of rows");
    HEXED_ASSERT(pos(0).same_shape(vars(0)), "`pos` and `vars` must have compatible shape");
  }
  int row_size = pos.shape()[1];
  int n_point = math::pow(row_size, _n_dim_topo);
  int n_elem_vert = math::pow(2, _n_dim_topo);
  for (int i_elem = 0; i_elem < math::pow(row_size - 1, _n_dim_topo); ++i_elem) {
    for (int i_vert = 0; i_vert < n_elem_vert; ++i_vert) {
      int i_node = _n_verts;
      for (int i_dim = 0; i_dim < _n_dim_topo; ++i_dim) {
        int row = (i_elem / Row_index(_n_dim_topo, row_size - 1, i_dim).stride) % (row_size - 1)
                  + _node_inds(i_vert, i_dim);
        i_node += row * Row_index(_n_dim_topo, row_size, i_dim).stride;
      }
      _connectivity.push_back(i_node);
    }
    _n_conn += n_elem_vert;
    _offsets.push_back(_n_conn);
    _types.push_back(_cell_type);
    ++_n_cells;
  }
  for (int i_point = 0; i_point < n_point; ++i_point) {
    for (int i_dim = 0; i_dim < 3; ++i_dim) {
      _points.push_back(i_dim < _n_dim_geom ? pos(i_dim)[i_point] : 0.0);
    }
    for (int i_var = 0; i_var < _n_var; ++i_var) _point_data[i_var].push_back(vars(i_var)[i_point]);
  }
  _n_verts += n_point;
}

void Vtkhdf::write_unstruct(Array<Int> elements, Array<double> pos, Array<double> vars) {
  int n_elem_vert = _permutation.size();
  HEXED_ASSERT(elements.order() == 2, "`elements` must be 2D");
  HEXED_ASSERT(elements.shape()[1] == n_elem_vert, "`elements` has wrong number of columns");
  HEXED_ASSERT(pos.order() == 2, "`pos` must be 2D");
  HEXED_ASSERT(pos.shape()[0] == _n_dim_geom, "`pos` must have `n_dim_geom` rows");
  int n_vert = pos.shape()[1];
  if (_n_var) {
    HEXED_ASSERT(vars.order() == 2, "`vars` must be 2D");
    HEXED_ASSERT(vars.shape()[0] == _n_var, "`vars` must have `n_var` rows");
    HEXED_ASSERT(vars.shape()[1] == n_vert, "`vars` and `pos` must have the same number of columns");
  }
  for (int i_elem = 0; i_elem < elements.shape()[0]; ++i_elem) {
    for (int i_vert = 0; i_vert < n_elem_vert; ++i_vert) {
      _connectivity.push_back(elements(i_elem)[_permutation[i_vert]] + _n_verts);
    }
    _n_conn += n_elem_vert;
    _offsets.push_back(_n_conn);
    _types.push_back(_cell_type);
    ++_n_cells;
  }
  for (int i_vert = 0; i_vert < n_vert; ++i_vert) {
    for (int i_dim = 0; i_dim < 3; ++i_dim) {
      _points.push_back(i_dim < _n_dim_geom ? pos(i_dim)[i_vert] : 0.0);
    }
    for (int i_var = 0; i_var < _n_var; ++i_var) _point_data[i_var].push_back(vars(i_var)[i_vert]);
  }
  _n_verts += n_vert;
}

std::string Vtkhdf::file_description() {
  return _file_name + ".vtkhdf";
}

}
