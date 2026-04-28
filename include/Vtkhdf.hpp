#ifndef HEXED_VTKHDF_HPP_
#define HEXED_VTKHDF_HPP_

#include <H5Cpp.h>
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
  const int _n_dim_geom;
  const int _n_dim_topo;
  const std::string _file_name;
  const int _n_var;
  const std::vector<std::string> _var_names;
  int _n_verts = 0;
  int _n_cells = 0;
  int _n_conn = 0;
  std::vector<double> _points;
  std::vector<int> _connectivity;
  std::vector<int> _offsets;
  std::vector<unsigned char> _types;
  std::vector<std::vector<double>> _point_data;
  Eigen::MatrixXi _node_inds;
  std::vector<int> _permutation;
  unsigned char _cell_type;
  bool _parallel = false;
  public:
  Vtkhdf(int n_dim_geom, int n_dim_topo, std::string file_name, std::vector<std::string> var_names,
         double time, elem_type element_type = block, bool parallel = false);
  ~Vtkhdf(); //!< writes the data to the file
  void write_block(Array<double> pos, Array<double> vars) override;
  void write_unstruct(Array<Int> elements, Array<double> pos, Array<double> vars) override;
  std::string file_description() override;
};

}
#endif
