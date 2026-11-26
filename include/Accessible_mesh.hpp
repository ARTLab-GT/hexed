#ifndef HEXED_ACCESSIBLE_MESH_HPP_
#define HEXED_ACCESSIBLE_MESH_HPP_

#include <string>
#include "criteria.hpp"
#include "Boundary_condition.hpp"
#include "Layer_sequence.hpp"
#include "Surface_geom.hpp"
#include "Stopwatch_tree.hpp"
#include "Kernel_connection.hpp"
#include "Array.hpp"
#include "Tree.hpp"
#include "Kernel_mesh.hpp"
#include "Gauss_lobatto.hpp"
#include "Sequences.hpp"

namespace hexed {

/*! \brief A mesh that supports access to the actual elements with the numerical data they contain.
 * \details This level of access is required by the numerical scheme but should be hidden from the library user,
 * who should not be concerned with numerical details.
 * \todo This class has gotten way too large and should be broken up.
 * Also it shares far too much information with Solver.
 * Overall, the top level class structure needs to be redesigned.
 */
class Accessible_mesh {
  Storage_params params;
  Storage_params _def_params; // storage params for deformed elements which need 1 extra stage
  int n_vert;
  std::array<std::vector<std::unique_ptr<Element>>, 2> _elements; // {cartesian, deformed}
  std::array<Vector_view<Element&, std::unique_ptr<Element>, ptr_convert<Element&, std::unique_ptr<Element>>>, 2>
    _dereferenced_elems;
  // create a `Vector_view` that can look at `def.elements()` as `Element&`s.
  Concatenation<Element&> elems;
  Vector_view<Kernel_element&, Element&, &trivial_convert<Kernel_element&, Element&>, Sequence> kernel_elems;
  std::vector<std::shared_ptr<Flow_bc>> bound_conds;
  std::array<std::vector<Neighbor_connection>, 2> _neighbor_cons;
  std::vector<std::vector<Face_refinement>> _face_refs;
  std::vector<Boundary_connection> _bound_cons;
  std::vector<Remote_face> _remote_faces;
  std::array<std::map<int/*rank*/, Remote_face_data>, 2/*connected, associated*/> _kernel_remote_face_data;
  std::vector<double> _remote_face_buffer;
  std::array<std::vector<Mortal_ptr<Neighbor_connection>>, 3> _extrude_cons;
  Tree::Container _container;
  Tree* _tree; // could be null! don't forget to check
  std::vector<int> tree_bcs;
  int _mask_levels;
  Gauss_lobatto _basis;
  next::Mesh_blocks _blocks;
  int _n_verts;
  Stopwatch_tree _stopwatch;
  Turbulence_model _turb;
  bool _is_distributed;
  next::Vertex::Smooth_options _smooth_opts;
  double _edge_offset;
  int _n_offsets = 0;
  int _n_optimization = 0;
  std::shared_ptr<Surface_geom> _surf_geom;
  bool _has_surface;

  // masked sequences
  template <typename view_t, typename storage_t>
  struct Masked {
    std::vector<storage_t*> ptrs;
    Vector_view<view_t&, storage_t*, ptr_convert<view_t&, storage_t*>> view;
    Slice<view_t&> slice;
    Masked() : view(ptrs), slice(view) {}

    template <typename T, typename U>
    void populate(T& base_seq, U criterion) {
      ptrs.resize(base_seq.size());
      int i_ptr = 0;
      for (int i = 0; i < int(base_seq.size()); ++i) {
        if (criterion(base_seq[i])) ptrs[i_ptr++] = &base_seq[i];
      }
      slice = Slice<view_t&>(view, 0, i_ptr);
    }
  };

  Element& _add_element(Tree&, bool is_deformed, int surface_face = next::Mesh_blocks::no_face);
  Element& _find_element(Int index);
  int _get_rank(Int index);
  bool intersects_surface(Tree*);
  bool is_surface(Tree*);
  // connects new elements in `mbt<element_t>()`. helper function for `refine`
  void connect_new();
  // refines a tree and sets the flood fill status for any children that intersect the surface
  void refine_set_status(Tree*);
  void refine_by_record(bool is_deformed, int start, int end);
  bool needs_refine(Tree*);
  void purge();
  void delete_bad_extrusions();
  bool smooth_refinement();
  void deform();
  bool _connect_faces(std::vector<Mortal_ptr<Face>>&, Connection_direction dir, std::string context);
  void _connect(std::array<std::vector<Element*>, 2> elems, Connection_direction dir, std::string context);
  void _connect(std::array<Element*, 2>, Connection_direction, std::string context = "");
  void _connect(Element*, std::vector<Element*>, Connection_direction,
                std::array<bool, 2> = {false, false}, std::string context = "");
  void _connect_boundary(Element&, int i_dim, int face_sign, int bc_serial_n);

  void _reset_for_vis();
  void _offset_vertices(double, bool method);
  Mat<3> _get_snapping_target(next::Vertex&, Mat<3>);
  Mat<3> _de_intersect(next::Vertex&, Mat<3>);
  bool _dijkstra(std::array<next::Vertex*, 2> start_end,
                 std::function<double(next::Vertex&, next::Vertex&, next::Edge&)> cost,
                 std::function<void(next::Vertex&)> snap, double max_dist);
  bool _boundary_mismatch(Mat<3> point, next::Vertex&);
  void _fit_surface();
  std::function<Mat<3>(Mat<3>)> _make_snap_function(next::Vertex*);
  void _optimize(int max_iters);
  void _clean_up_refinement();

  public:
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
  //! \brief how far must the center of an element be from the geometry relative to the nominal size
  //! \details Defaults to \f$ \frac{\sqrt{n_d}}{2} \f$. You can modify it, but it cannot be less than this.
  double buffer_dist;
  /*!
   * \param params parameters specifying what data is stored in each Element (row size, number of dimensions, etc.)
   * \param turb defines the turbulence model that will be used by the solver,
   *     which is relevant because it determines the amound of memory that must be allocated for each element.
   */
  Accessible_mesh(Storage_params params, Turbulence_model turb);
  /*! \brief Reads mesh from a file created by `Mesh::write`.
   * \details Acquires ownership of boundary condition pointers.
   * This variant is only for tree meshing.
   * The surface boundary condition and geometry arguments must be specified
   * iff the original mesh had a surface geometry (else exception).
   */
  Accessible_mesh(Storage_params, std::string file_name, std::vector<std::shared_ptr<Flow_bc>> bcs, Turbulence_model);
  virtual ~Accessible_mesh();
  double root_size() const;
  inline Storage_params storage_params() {return params;}
  bool is_distributed() const;
  inline Sequence<Element&>& categorized_elements(bool is_deformed) {return _dereferenced_elems[is_deformed];}
  //! \brief access all elements, both Cartesian and deformed
  inline Sequence<Element&>& elements() {return elems;}
  inline Sequence<Kernel_element&>& kernel_elements() {return kernel_elems;}
  next::Sequence<Neighbor_connection&> neighbor_connections(bool is_deformed);
  next::Sequence<std::vector<Face_refinement>&> face_refinements();
  inline next::Sequence<next::Vertex&> shape_vertices() {return _blocks.verts();}
  inline next::Sequence<next::Vertex&> shape_boundary_vertices() {return _blocks.boundary_verts();}

  void add_tree(std::vector<std::shared_ptr<Flow_bc>> bcs, double root_size,
                Mat<> origin = Mat<>::Zero(3));
  void set_supporting_bcs(std::vector<std::shared_ptr<Flow_bc>> bcs);
  void set_geom(std::shared_ptr<Surface_geom>);
  void set_surface(Eigen::VectorXd flood_fill_start = Eigen::VectorXd::Zero(3));
  void set_has_surface();
  void set_uncert();
  bool update(std::function<bool(Element&, int i_vertex)> refine_criterion,
              std::function<bool(Element&, int i_vertex)> unrefine_criterion);
  Adaptation_result plan_adaptation(std::function<bool(Element&, int)> refine_criterion,
                                    std::function<bool(Element&, int)> unrefine_criterion,
                                    bool force_smooth);
  void execute_adaptation();

  /*! \brief Creates a mask that allows kernel operations to be performed on a subset of the elements.
   * \details Supply a function that returns `true` for elements that should be operated on.
   * The masked mesh is described by two objects:
   * - a `Kernel_mesh` which includes all the elements where the mask is `true`
   *   and all the connections and refined faces where the mask is `true`
   *   for at least one of the participating elements
   * - a `Sequence` of `Boundary_connection`s which includes all boundary connections
   *   for whose element the mask is `true`
   *
   * The members `elements()`, `element_connections()`, etc. will not be affected.
   * This feature has some quirks.
   * The first mask you create will include all elements, regardless of what mask function you supply.
   * After that, each mask will be a subset of all previous masks, again regardless of the mask function.
   * Calling `reset_masks()` invalidates all previous masks and makes it as if you had not yet created any masks
   * (so now your first one will include all elements, etc.).
   * Modifying the mesh invalidates all existing masks but does __not__ perform a reset.
   * After modifying the mesh, you should call `reset_masks()` before making any new masks.
   * \todo Make this more intuitive and less error-prone.
   */
  class Masked_mesh {
    Masked<Kernel_element, Element> _masked_elems;
    Masked<Kernel_element, Element> _masked_car_elems;
    Masked<Kernel_element, Element> _masked_def_elems;
    public:
    Int desired_iters = 0;
    bool repeat = false;
    double max_residual = 0;
    Masked_mesh(Accessible_mesh&, const Basis&, std::function<bool(Element&)> = [](Element&){return true;});
    Kernel_mesh kernel_mesh;
    std::vector<Boundary_connection*> bound_cons;
  };
  //! \brief Resets effective number of masks created to 0 and invalidates existing masks.
  //! \see `Masked_mesh`
  void reset_masks();
  /*! \brief Experimental feature. Ignore for now.
   * \details Has to do with an experimental performance-enhancing feature
   * where anisotropic elements are updated more frequently than isotropic ones.
   * Not ready for production use, although it was the motivation for the `Masked_mesh` feature.
   */
  std::vector<std::unique_ptr<Masked_mesh>> preti_masks(const Basis&, bool iso);

  //! \returns a view of all Bounday_condition objects owned by this mesh
  next::Sequence<Flow_bc&> boundary_conditions();
  //! get a boundary condition owned by this mesh by its serial number
  Flow_bc& boundary_condition(int bc_sn) {return *bound_conds[bc_sn];}
  //! \returns a view of all connections between an element and a boundary condition
  next::Sequence<Boundary_connection&> boundary_connections();
  void transfer_face_data(bool direction, Int start, Int stop);
  inline int n_elements() {return elements().size();}
  //! convenience typedef for the Vector_view used to access Vertex objects
  //! \note test for this is in `test_Solver.cpp` so that the result can be visualized
  void extrude(bool collapse = false, bool force = false);
  void connect_rest(int bc_sn);
  void write(std::string file_name);
  void export_polymesh(std::string dir_name);
  void visualize_deformed(std::string format, std::string file_name, double time = 0);
  void visualize(std::string format, std::string file_name, double time = 0, bool use_record = false);
  inline const Stopwatch_tree& stopwatch_tree() const {return _stopwatch;}
  void balance_load(int n_target_procs = 0);
};

}
#endif
