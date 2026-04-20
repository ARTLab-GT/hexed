#ifndef HEXED_XDMF_HPP_
#define HEXED_XDMF_HPP_

#include "config.hpp"
#if HEXED_USE_XDMF
#include <XdmfAttribute.hpp>
#include <XdmfTopology.hpp>
#include <XdmfGeometry.hpp>
#include <Eigen/Dense>
#include "Visualizer.hpp"

namespace hexed {

//! \brief lightweight wrapper for [XDMF](https://www.xdmf.org/index.php/XDMF_Model_and_Format)
//! [API](https://www.xdmf.org/index.php/Xdmf3_C%2B%2B_API) for block-structured data
class Xdmf_wrapper : public Visualizer {
  boost::shared_ptr<XdmfTopology> _topo;
  boost::shared_ptr<XdmfGeometry> _geom;
  std::vector<boost::shared_ptr<XdmfAttribute>> _attrs;
  const int _n_dim_geom;
  const int _n_dim_topo;
  const std::string _file_name;
  const double _time;
  const int _n_scalar;
  std::vector<int> _start_inds;
  int _n_verts;
  Eigen::MatrixXi _node_inds;
  elem_type _elem_t;
  std::vector<int> _permutation;
  public:
  /*!
   * \param n_dim_geom Number of geometric dimensions.
   *   Distinct from the number of topological dimensions.
   *   For example, a 3D surface will have 3 geometric dimensions and 2 topological dimensions.
   * \param n_dim_topo defines the topology type/dimensionality
   * \param file_name name of output file(s) without extension
   * \param var_names defines the number and names of variables to be visualized
   * \param time flow time
   * \param element_type whether to visualize line/quad/hex (default) or line/tri/tet
   */
  Xdmf_wrapper(int n_dim_geom, int n_dim_topo, std::string file_name, std::vector<std::string> var_names,
               double time, elem_type element_type = block);
  ~Xdmf_wrapper(); //!< writes the data to the file(s)
  void write_block(Array<double> pos, Array<double> vars) override;
  void write_unstruct(Array<Int> elements, Array<double> pos, Array<double> vars) override;
  std::string file_description() override;
};

}
#endif
#endif
