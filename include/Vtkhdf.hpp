#ifndef HEXED_VTKHDF_HPP_
#define HEXED_VTKHDF_HPP_

#include <hdf5.h>
#include <Eigen/Dense>
#include "config.hpp"
#if HEXED_USE_MPI
#include <mpi.h>
#endif
#include "Visualizer.hpp"

namespace hexed {

//! \brief Writes visualization data in the
//! [VTKHDF](https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format/index.html) file format.
class Vtkhdf : public Visualizer {
  public:
  Vtkhdf(int n_dim_geom, int n_dim_topo, std::string file_name, std::vector<std::string> var_names,
         double time, elem_type element_type, bool parallel,
         Int n_block, int row_size, Int n_unstruct_vert, Int n_unstruct_elem);
  ~Vtkhdf();
  void write_block(Array<double> pos, Array<double> vars) override;
  void write_unstruct(Array<Int> elements, Array<double> pos, Array<double> vars) override;
  std::string file_description() override;

  private:
  const int _n_dim_geom;
  const int _n_dim_topo;
  const std::string _file_name;
  const int _n_var;
  const std::vector<std::string> _var_names;
  const int _row_size;
  const Int _n_block;
  const Int _n_unstruct_vert;
  const Int _n_unstruct_elem;
  // expected totals (computed from constructor args)
  Int _exp_verts;
  Int _exp_cells;
  Int _exp_conn;
  // write-position trackers
  Int _n_verts = 0;
  Int _n_cells = 0;
  Int _n_conn  = 0;
  Int _n_blocks_written = 0;
  // HDF5 handles (kept open between constructor and destructor)
  hid_t _file  = -1;
  hid_t _root  = -1;
  hid_t _dset_points = -1;
  hid_t _dset_conn   = -1;
  hid_t _dset_off    = -1;
  hid_t _dset_types  = -1;
  std::vector<hid_t> _dset_vars; // one per variable, in PointData group
  hid_t _dxpl = -1; // dataset transfer property list (parallel only)
  // cached file-side dataspaces (opened once in constructor, reused in write_block/write_unstruct)
  hid_t _fspace_points = -1;
  hid_t _fspace_conn   = -1;
  hid_t _fspace_off    = -1;
  hid_t _fspace_types  = -1;
  std::vector<hid_t> _fspace_vars;
  // parallel state
  bool _parallel = false;
  Int _vert_offset = 0;
  Int _cell_offset = 0;
  Int _conn_offset = 0;
  Int _off_offset  = 0; // offset into the Offsets dataset (= cell_offset + rank)
  // topology helpers
  Eigen::MatrixXi _node_inds;
  std::vector<int> _permutation;
  unsigned char _cell_type;
  // helpers
  void _write_slice_1d(hid_t dset, hid_t fspace, hid_t dtype, const void* data, hsize_t local_n, hsize_t file_offset);
  void _write_slice_2d(hid_t dset, hid_t fspace, hid_t dtype, const void* data, hsize_t rows, hsize_t file_row_offset);
};

}
#endif
