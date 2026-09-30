#ifndef HEXED_CHECKPOINT_VIS_HPP_
#define HEXED_CHECKPOINT_VIS_HPP_

#include <string>
#include <vector>
#include <memory>
#include <map>
#include "Array.hpp"
#include "Storage_params.hpp"
#include "Gauss_legendre.hpp"
#include "Gauss_lobatto.hpp"
#include "Interpreter.hpp"

namespace hexed {

/*! \brief Generates visualization files from simulation checkpoint files.
 * \details This is a deliberately simpler and independent code path from the simulation restart
 * (see `Solver::read_mesh`/`Solver::read_state`).
 * It exists to support a workflow in which the simulation only writes checkpoint files
 * (`.tree.h5`, `.mesh.h5`, `.state.h5`) at runtime,
 * and visualization files are generated later, on demand,
 * selecting only the iterations and variables of retrospective interest.
 *
 * Unlike the restart path, this class does __not__ reconstruct the tree hierarchy or the
 * element connectivity.
 * It reads the per-tree records directly from the `.tree.h5` file to recover the nominal
 * geometry of each element, then reconstructs only the shape and state of each element
 * (each on its own private single-node `Tree`).
 * Because there is no connectivity, visualization variables that depend on neighbors
 * (e.g. spectral uncertainty, sharp-edge detection) are not meaningful,
 * but all flow-state and position variables are exact.
 *
 * __Parallelism.__
 * The checkpoint was written by some number of simulation ranks (`checkpoint_world_size()`).
 * This class can be run with any number of visualizing ranks.
 * The simulation ranks are distributed across the visualizing ranks with simple contiguous
 * load balancing (each visualizing rank processes a contiguous, near-equal-sized block of
 * simulation ranks).
 * If run with more visualizing ranks than there are simulation ranks,
 * the excess ranks simply process nothing.
 * The number of output rank-files and/or VTKHDF partitions is determined by the number of
 * __visualizing__ ranks, not the number of checkpoint ranks.
 *
 * __Memory.__
 * The state data of an entire simulation rank is never loaded at once.
 * Elements are read and processed in batches of at most `max_batch` elements,
 * so the peak memory footprint is bounded regardless of the size of the checkpoint files.
 */
class Checkpoint_vis {
  public:
  /*! \param file_name Base name of the checkpoint files (the same string passed to
   *    `Mesh::write`/`Solver::write_state`), __without__ the `.rankN.*.h5` suffix.
   *  \param space Namespace supplying the visualization parameters (`vis_field_vars`, etc.)
   *    and `flow_time`.
   *    Typically this is the solver namespace loaded from the input script.
   *  \param max_batch Maximum number of elements held in memory at once per visualizing rank.
   *  \details Reads global metadata (number of checkpoint ranks, dimensionality, row size,
   *    number of variables) from the checkpoint files and computes this rank's assignment of
   *    simulation ranks.
   *    Collective over `MPI_COMM_WORLD`.
   */
  Checkpoint_vis(std::string file_name, std::shared_ptr<Namespace> space, int max_batch = 1000);

  //! \brief Number of MPI ranks that wrote the checkpoint being read.
  inline int checkpoint_world_size() const {return _checkpoint_world_size;}
  inline int n_dim() const {return _params.n_dim;}
  inline Storage_params storage_params() const {return _params;}

  /*! \brief Writes a field visualization file, mirroring `Solver::visualize_field`.
   * \param format Visualization format (`"xdmf"`, `"vtkhdf"`, `"tecplot"`, or `"csv"`).
   * \param name Output file name (without extension).
   *    For per-rank formats, a `_rankN` suffix is appended (based on the visualizing rank).
   * \param expression HIL expression assigning the variables to visualize.
   * \param n_sample Number of uniformly-spaced sample points per dimension in each element.
   * \param wireframe If `true`, visualize element edges as a wireframe.
   */
  void visualize_field(std::string format, std::string name, std::string expression,
                       int n_sample = 10, bool wireframe = false);

  /*! \brief Writes the surface visualization for checkpoint elements touching the geometry boundary.
   * \details Reconstructs only individual surface boundary faces and their saved face fluxes;
   * it does not construct inter-element connectivity.
   */
  void visualize_surface(std::string format, std::string name, std::string expression,
                         int n_sample = 10, bool wireframe = false);

  /*! \brief Writes an isocontour/isocontour-surface from the checkpoint field.
   * \details Contour pieces are buffered one checkpoint rank at a time, then appended to the output.
   */
  void visualize_contour(std::string format, std::string name, std::string contour_expression,
                         std::string vis_expression, double const_tol = 1e-10, int n_sample = 10);

  /*! \brief Writes all field visualization files dictated by the HIL parameters in the namespace.
   * \details Reads `vis_field`, `vis_xdmf`/`vis_vtkhdf`/`vis_tecplot`/`vis_csv`,
   *    `vis_field_vars`, `vis_field_edges_vars`, `vis_n_sample`, `vis_edges`, and `working_dir`
   *    and produces the same field/field-edges files that the running simulation would.
   *    Surface and contour visualization are not supported by this path
   *    (they require connectivity/boundary-condition data not reconstructed here).
   *  \param suffix File-name suffix (e.g. an iteration tag) appended to each output file name.
   */
  void visualize(std::string suffix = "");

  private:
  //! \brief Geometry + state of one reconstructed element, plus its category.
  struct Elem_batch;
  std::string _file_name;
  std::shared_ptr<Namespace> _namespace;
  int _max_batch;
  int _checkpoint_world_size;
  Storage_params _params;
  double _root_size;
  Mat<3> _origin;
  std::unique_ptr<Gauss_legendre> _basis;
  std::unique_ptr<Gauss_lobatto> _shape_basis;
  int _vis_rank; //!< \brief this process's rank among the visualizing ranks
  int _n_vis_ranks; //!< \brief total number of visualizing ranks
  int _first_sim_rank; //!< \brief first checkpoint rank assigned to this visualizing rank
  int _n_sim_ranks; //!< \brief number of checkpoint ranks assigned to this visualizing rank

  //! \brief Total number of elements this visualizing rank will process (summed over its sim ranks).
  Int _count_local_elements();
  //! \brief Number of elements in the checkpoint written by simulation rank `sim_rank`.
  Int _count_rank_elements(int sim_rank);
  //! \brief Creates/updates the `<object_name>_latest{0,1}` files for a freshly-written visualization file.
  //! \details Mirrors the convention used by the running simulation (see `Input::visualize`):
  //! the previous "latest" is demoted to `_latest0` and the new file becomes `_latest1`.
  void _update_latest(std::string format, std::string wd, std::string object_name, std::string file_name);
  //! \brief Reads the integer geometry (ref level + coords) of every element of `sim_rank`, keyed by tree total_index.
  //! \details Reads the raw tree records without reconstructing the tree hierarchy.
  void _read_geometry(int sim_rank, std::map<Int, std::pair<Array<int>, Array<Int>>>& geom);
};

}
#endif
