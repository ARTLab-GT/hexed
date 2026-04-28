#include <Vtkhdf.hpp>
#include <Row_index.hpp>
#include <math.hpp>
#include <assert.hpp>
#include <Eigen/Dense>

namespace hexed {

// VTK cell type codes
static constexpr unsigned char vtk_line = 3;
static constexpr unsigned char vtk_tri  = 5;
static constexpr unsigned char vtk_quad = 9;
static constexpr unsigned char vtk_tet  = 10;
static constexpr unsigned char vtk_hex  = 12;

Vtkhdf::Vtkhdf(int n_dim_geom, int n_dim_topo, std::string file_name, std::vector<std::string> var_names,
               double /*time*/, elem_type element_type)
: _n_dim_geom{n_dim_geom}
, _n_dim_topo{n_dim_topo}
, _file_name{file_name}
, _n_var{(int)var_names.size()}
, _var_names{var_names}
, _point_data(var_names.size())
, _node_inds(math::pow(2, n_dim_topo), n_dim_topo)
{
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
  H5::H5File file(_file_name + ".vtkhdf", H5F_ACC_TRUNC);
  H5::Group root = file.createGroup("VTKHDF");
  // Version attribute: int[2] = {2, 0}
  {
    hsize_t dim = 2;
    H5::DataSpace dsp(1, &dim);
    int version[2] = {2, 0};
    auto attr = root.createAttribute("Version", H5::PredType::NATIVE_INT, dsp);
    attr.write(H5::PredType::NATIVE_INT, version);
  }
  // Type attribute: string "UnstructuredGrid"
  {
    H5::StrType str_type(H5::PredType::C_S1, H5T_VARIABLE);
    H5::DataSpace dsp(H5S_SCALAR);
    auto attr = root.createAttribute("Type", str_type, dsp);
    const char* type_str = "UnstructuredGrid";
    attr.write(str_type, &type_str);
  }
  auto write_1d = [&](H5::Group& grp, const char* name, const H5::PredType& dtype, const void* data, hsize_t n) {
    H5::DataSpace dsp(1, &n);
    auto dset = grp.createDataSet(name, dtype, dsp);
    dset.write(data, dtype);
  };
  // Partition metadata (single partition)
  {
    hsize_t one = 1;
    long n_pts = _n_verts, n_cells = _n_cells, n_conn = _n_conn;
    write_1d(root, "NumberOfPoints",          H5::PredType::NATIVE_LONG, &n_pts,   one);
    write_1d(root, "NumberOfCells",           H5::PredType::NATIVE_LONG, &n_cells, one);
    write_1d(root, "NumberOfConnectivityIds", H5::PredType::NATIVE_LONG, &n_conn,  one);
  }
  // Points: (n_verts, 3)
  {
    hsize_t dims[2] = {hsize_t(_n_verts), 3};
    H5::DataSpace dsp(2, dims);
    auto dset = root.createDataSet("Points", H5::PredType::NATIVE_DOUBLE, dsp);
    dset.write(_points.data(), H5::PredType::NATIVE_DOUBLE);
  }
  // Connectivity
  {
    std::vector<long> conn(_connectivity.begin(), _connectivity.end());
    hsize_t n = conn.size();
    write_1d(root, "Connectivity", H5::PredType::NATIVE_LONG, conn.data(), n);
  }
  // Offsets
  {
    std::vector<long> off(_offsets.begin(), _offsets.end());
    hsize_t n = off.size();
    write_1d(root, "Offsets", H5::PredType::NATIVE_LONG, off.data(), n);
  }
  // Types
  {
    hsize_t n = _types.size();
    write_1d(root, "Types", H5::PredType::NATIVE_UCHAR, _types.data(), n);
  }
  // PointData
  if (_n_var > 0) {
    H5::Group pd = root.createGroup("PointData");
    for (int i = 0; i < _n_var; ++i) {
      hsize_t n = _point_data[i].size();
      H5::DataSpace dsp(1, &n);
      auto dset = pd.createDataSet(_var_names[i].c_str(), H5::PredType::NATIVE_DOUBLE, dsp);
      dset.write(_point_data[i].data(), H5::PredType::NATIVE_DOUBLE);
    }
  }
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
