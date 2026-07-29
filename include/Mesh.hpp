#ifndef HEXED_MESH_HPP_
#define HEXED_MESH_HPP_

#include <string>
#include "criteria.hpp"
#include "Boundary_condition.hpp"
#include "Layer_sequence.hpp"
#include "Surface_geom.hpp"
#include "Stopwatch_tree.hpp"
#include "Kernel_connection.hpp"
#include "Array.hpp"

namespace hexed {

/*! \brief High-level interface that supports modifying the mesh structure but not accessing element state data.
 * \details A `Solver` object provides access to a `Mesh` object to allow high-level mesh operations
 * like adaptive refinement sweeps or adding some surface geometry to be performed.
 * Any operations that involve individual elements or their state data must be performed by the `Solver`,
 * which has an `Accessible_mesh` object to enable these operations.
 */
class Mesh {
  public:
  virtual ~Mesh() = default;
  //! \returns Nominal size (\f$\Delta h\f$) of elements with refinement level 0.
  virtual double root_size() const = 0;

  /*! \brief Initializes meshing with bin/quad/[octree](https://en.wikipedia.org/wiki/Octree) topology.
   * \details Creates a tree initialized with one element with ref level 0.
   * Only one tree can be created.
   * \param extremal_bcs Boundary conditions to apply to elements
   *   with exposed faces at the extremal boundaries of the tree.
   *   Takes ownership of objects that the vector entries point to.
   *   It must contain exactly `2*n_dim` entries.
   *   E.g. `extremal_bcs[0]` is the boundary condition to apply to the minimum \f$x_0\f$ face,
   *   `extremal_bcs[1]` is the BC for the maximum \f$x_0\f$ face,
   *   `extremal_bcs[2]` is for minimum \f$x_1\f$.
   * \param root_size The side length of the tree root.
   * \param origin The minimal corner of the tree root will be located at `origin`.
   */
  virtual void add_tree(std::vector<std::shared_ptr<Flow_bc>> extremal_bcs, double root_size,
                        Mat<> origin = Mat<>::Zero(3)) = 0;
  virtual void set_geometry(std::shared_ptr<Surface_geom> geometry) = 0;
  /*! \brief Defines the surface geometry to be meshed as a boundary.
   * \details
   * The geometric surface represented by `geometry` is now a boundary of the domain
   * and its boundary condition is `surface_bc`.
   * The flood fill algorithm is then executed starting at `flood_fill_start`
   * to determine which elements are in the domain
   * and extrusion is executed to create a suitably body-fitted mesh.
   * `flood_fill_start` must have at least `n_dim` entries and extra entries are ignored.
   * If the mesh is excessively coarse, there may be no elements in the domain
   * as they are all too close to the surfaces.
   * So, `Mesh::update` should be calling a few times before `Mesh::set_surfaces`.
   * Any surfaces defined by previous invokations of `set_surface` are forgotten.
   */
  virtual void set_surface(std::shared_ptr<Flow_bc> surface_bc,
                           Eigen::VectorXd flood_fill_start = Eigen::VectorXd::Zero(3)) = 0;
  virtual void set_uncert() = 0;
  /*! \brief Updates tree mesh based on user-supplied (un)refinement criteria.
   * \details Evaluates `refine_criterion` and `unrefine_criterion` on every element in the tree (if a tree exists).
   * Whenever `refine_criterion` is `true` and `unrefine_criterion` is `false`, that element is refined.
   * Whenever `unrefine_criterion` is `true` and `refine_criterion` is `false` for a complete group of sibling elements,
   * that group is unrefined.
   * Since extruded elements cannot be directly refined or unrefined,
   * their extrusion parents inherit their (un)refinement flags and any unrefinement locks.
   * In order to satisfy some criteria regarding the refinement level of neighbors,
   * some additional elements may be refined and some elements may not be unrefined.
   * Both criteria must be thread-safe
   * and must not depend on the order in which elements are processed.
   * The flood fill and extrusion are also updated.
   * \returns `true` if the mesh was changed, else `false`
   */
  virtual bool update(std::function<bool(Element&)> refine_criterion = criteria::always,
                      std::function<bool(Element&)> unrefine_criterion = criteria::never) = 0;
  //! \brief Sets the extremal and surface boundary conditions for a supporting process.
  //! \details Boundary condition vector must have size `2*n_dim + 1`.
  virtual void set_supporting_bcs(std::vector<std::shared_ptr<Flow_bc>>) = 0;
  struct Adaptation_result {
    Int n_refine;
    Int n_coarsen;
    Int n_elements;
    bool changed;
    Adaptation_result& operator+=(Adaptation_result that) {
      n_refine += that.n_refine;
      n_coarsen += that.n_coarsen;
      n_elements = that.n_elements;
      changed = changed | that.changed;
      return *this;
    }
  };
  virtual Adaptation_result plan_adaptation(std::function<bool(Element&, int)> refine_criterion,
                                            std::function<bool(Element&, int)> unrefine_criterion,
                                            bool set_floor, bool force_smooth) = 0;
  virtual void execute_adaptation() = 0;

  //! \name observers
  //!\{
  virtual int n_elements() = 0; //!< \brief number of elements currently in the mesh
  //! \brief Obtain performance data.
  virtual const Stopwatch_tree& stopwatch_tree() const = 0;
  //!\}

  //! \name I/O
  //!\{
  //! \brief write this mesh to a file to be reused in another simulation
  virtual void write(std::string file_name) = 0;
  //! \brief write the mesh in the OpenFOAM PolyMesh format
  virtual void export_polymesh(std::string dir_name) = 0;
  //! \brief visualize the mesh
  //! \details For debugging. For actual simulations, use `Solver::visualize_field`.
  virtual void visualize(std::string format, std::string file_name, double time = 0) = 0;
  //!\}

  //! \name MPI
  //!\{
  virtual void balance_load(int n_target_procs = 0) = 0;
  //!\}
};

}
#endif
