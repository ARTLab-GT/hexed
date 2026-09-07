#ifndef HEXED_SPATIAL_HPP_
#define HEXED_SPATIAL_HPP_

#include "Sequence.hpp"
#include "Kernel_element.hpp"
#include "Basis.hpp"
#include "kernel_factory.hpp"
#include "math.hpp"
#include "Derivative.hpp"
#include "Row_rw.hpp"
#include "Face_permutation.hpp"
#include "Refined_face.hpp"
#include "Time_scheme.hpp"

namespace hexed {

#define HEXED_STRICT_BR1 0
#define HEXED_EXTRAP_GRAD_VARS 0
constexpr double diffusive_penalty = 0;
constexpr double convective_penalty = 0;

//! class to contain all the kernels in a scope
//! parameterized by the type of element (deformed/cartesian) and the PDE
template <template<int, int> typename Pde_templ, bool is_deformed>
class Spatial {
  public:
  //! this class has no non-static data members, so there is no reason to construct it
  Spatial() = delete;
  Spatial(const Spatial&) = delete;
  Spatial(Spatial&&) = delete;

  //! extrapolates the values in the interior of an element to the faces
  template <int n_dim, int row_size>
  class Write_face : public Kernel<Kernel_element&> {
    using Pde = Pde_templ<n_dim, row_size>;
    Pde _eq;
    const Eigen::Matrix<double, 2, row_size> boundary;

    public:
    template <typename... pde_args>
    Write_face(const Basis& basis, pde_args... args) : _eq(args...), boundary{basis.boundary()} {}

    //! apply to a single element
    void operator()(const double* read, std::array<double*, 6> faces, std::array<double*, 6> visc_faces) {
      constexpr int n_qpoint = math::pow(row_size, n_dim);
      #if HEXED_EXTRAP_GRAD_VARS
      constexpr int n_extrap = (1 + Pde::has_gradient)*Pde::n_extrap;
      double extrap [n_extrap][n_qpoint];
      // fetch the extrapolation variables and store them in `time_rate`
      for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
        Mat<n_extrap> extrap_vars;
        extrap_vars(Eigen::seqN(0, Pde::n_extrap)) = _eq.fetch_extrap(n_qpoint, read + i_qpoint);
        if constexpr (Pde::has_gradient) {
          extrap_vars(Eigen::seqN(Pde::n_extrap, Pde::n_extrap))
          = _eq.grad_vars(extrap_vars(Eigen::seqN(0, Pde::n_extrap)));
        }
        for (int i_var = 0; i_var < n_extrap; ++i_var) extrap[i_var][i_qpoint] = extrap_vars(i_var);
      }
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        for (Row_index ind(n_dim, row_size, i_dim); ind; ++ind) {
          auto row_r = Row_rw<n_extrap, row_size>::read_row(extrap[0], ind);
          Mat<2, n_extrap> bound = boundary*row_r;
          Mat<2, Pde::n_extrap> b = bound(all, Eigen::seqN(0, Pde::n_extrap));
          Row_rw<Pde::n_extrap, row_size>::write_bound(b, faces, ind);
          if constexpr (Pde::has_gradient) {
            b = bound(all, Eigen::seqN(Pde::n_extrap, Pde::n_extrap));
            Row_rw<Pde::n_extrap, row_size>::write_bound(b, visc_faces, ind);
          }
        }
      }
      #else
      double extrap [Pde::n_extrap][n_qpoint];
      // fetch the extrapolation variables and store them in `time_rate`
      for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
        Mat<Pde::n_extrap> extrap_vars;
        extrap_vars = _eq.fetch_extrap(n_qpoint, read + i_qpoint);
        for (int i_var = 0; i_var < Pde::n_extrap; ++i_var) extrap[i_var][i_qpoint] = extrap_vars(i_var);
      }
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        for (Row_index ind(n_dim, row_size, i_dim); ind; ++ind) {
          auto row_r = Row_rw<Pde::n_extrap, row_size>::read_row(extrap[0], ind);
          Mat<2, Pde::n_extrap> bound = boundary*row_r;
          Row_rw<Pde::n_extrap, row_size>::write_bound(bound, faces, ind);
        }
      }
      #endif
    }

    //! apply to a sequence of elements
    virtual void operator()(Sequence<Kernel_element&>& elements) {
      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
        Kernel_element& elem {elements[i_elem]};
        double* read = elem.state();
        std::array<double*, 6> faces {};
        std::array<double*, 6> visc_faces {};
        for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
          faces[i_face] = elem.face(i_face, false);
          visc_faces[i_face] = elem.face(i_face, true);
        }
        operator()(read, faces, visc_faces);
      }
    }
  };

  template<int n_dim, int row_size>
  class Face_permutation : public Face_permutation_dynamic {
    static constexpr int n_qpoint = math::pow(row_size, n_dim - 1);
    static constexpr int n_var = Pde_templ<n_dim, row_size>::n_extrap;
    Connection_direction dir;
    double* tgt;
    typedef Eigen::Matrix<int, 2, 2> Index_mat;
    typedef Eigen::Matrix<int, 2, 1> Index_vec;

    Index_mat _transpose() {
      Index_mat m;
      if (n_dim == 3 && dir.transpose()) {
        m << 0, 1,
             1, 0;
      } else {
        m.setIdentity();
      }
      return m;
    }

    Index_mat _flip() {
      Index_mat m = Index_mat::Identity();
      if (dir.flip_tangential()) {
        if constexpr (n_dim == 3) {
          int i = (dir.i_dim[0] > 3 - dir.i_dim[0] - dir.i_dim[1]) != dir.transpose();
          m(i, i) = -1;
        } else {
          m(1, 1) = -1;
        }
      }
      return m;
    }

    Index_mat _rotate(int n) {
      n *= math::sign(dir.i_dim[0] != 1);
      Index_mat m = Index_mat::Identity();
      for (int i = n; i > 0; --i) {
        Index_mat r;
        r <<
          0, -1,
          1,  0;
        m = r*m;
      }
      for (int i = 0; i > n; --i) {
        Index_mat r;
        r <<
           0, 1,
          -1, 0;
        m = r*m;
      }
      return m;
    }

    void _permute(Index_mat mat) {
      if constexpr (n_dim == 1) return;
      double temp [n_qpoint];
      Index_vec offset = Index_vec::Zero();
      for (int row = 0; row < 2; ++row) {
        for (int col = 0; col < 2; ++col) {
          offset(row) += (mat(row, col) < 0)*(row_size - 1);
        }
      }
      for (int i_var = 0; i_var < n_var; ++i_var) {
        double* var = tgt + i_var*n_qpoint;
        for (int row = 0; row < n_qpoint/row_size; ++row) {
          for (int col = 0; col < row_size; ++col) {
            Index_vec inds = mat*Index_vec{row, col} + offset;
            temp[inds(0)*row_size + inds(1)] = var[row*row_size + col];
          }
        }
        for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) var[i_qpoint] = temp[i_qpoint];
      }
    }

    public:
    // `direction` defines the manner in which the faces are connected
    // `target` points to the data for face 1
    // note that this might be the actual `Element::face()` data, or some temporary storage allocated by the caller,
    // but it should correspond to face 1
    Face_permutation(Connection_direction direction, double* target)
    : dir{direction}, tgt{target} {}
    // reordering can consist of order reversal and/or transpose operations
    void match_faces() override {_permute(_rotate(dir.rotate)*_flip()*_transpose());}
    void restore()     override {_permute(_transpose()*_flip()*_rotate(-dir.rotate));}
    typedef std::unique_ptr<Face_permutation_dynamic> ptr_t;
  };

  /*
   * See `Refined_face.hpp`.
   * Transforms data from coarse face to fine faces by polynomial interpolation.
   * This interpolation is exact (and therefore conservative).
   */
  template <int n_dim, int row_size>
  class Prolong_refined : public Kernel<std::vector<Kernel_face_refinement>&> {
    static constexpr int n_var = std::max(Pde_templ<n_dim, row_size>::n_extrap, Pde_templ<n_dim, row_size>::n_update);
    const Eigen::Matrix<double, row_size, row_size> prolong_mat [2];
    bool _scale;
    bool _offset;
    int _n_var;
    int _mask;

    public:
    Prolong_refined(const Basis& basis, int mask, int n_var, bool scale = false, bool offset = false)
    : prolong_mat{basis.prolong(0), basis.prolong(1)}
    , _scale{scale && Pde_templ<n_dim, row_size>::use_jacobian}
    , _offset{offset}
    , _n_var{n_var}
    , _mask{mask}
    {}

    virtual void operator()(Sequence<std::vector<Kernel_face_refinement>&>& ref_faces) {
      constexpr int n_face = math::pow(2, n_dim - 1);
      constexpr int nfq = math::pow(row_size, n_dim - 1);

      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_ref_face = 0; i_ref_face < ref_faces.size(); ++i_ref_face) {
        for (Kernel_face_refinement ref : ref_faces[i_ref_face]) {
          if (ref.mask < _mask) continue;
          double* coarse = ref.coarse[_offset];
          for (int i_face = 0; i_face < 2; ++i_face) {
            double* fine = ref.fine[i_face][_offset];
            for (int i_var = 0; i_var < n_var; ++i_var) {
              double* var_face {fine + i_var*nfq};
              // initialize fine face to be equal to coarse face
              for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
                var_face[i_qpoint] = coarse[i_var*nfq + i_qpoint];
              }
              // interpolate one dimension at a time, in-place
              const int pow {n_dim - 2 - ref.split_dim};
              const int qpoint_stride {math::pow(row_size, pow)};
              for (int i_outer = 0; i_outer < nfq/(row_size*qpoint_stride); ++i_outer) {
                for (int i_inner = 0; i_inner < qpoint_stride; ++i_inner) {
                  Eigen::Matrix<double, row_size, 1> row;
                  for (int i_qpoint = 0; i_qpoint < row_size; ++i_qpoint) {
                    row(i_qpoint) = var_face[(i_outer*row_size + i_qpoint)*qpoint_stride + i_inner]/(1 + _scale);
                  }
                  row = prolong_mat[i_face]*row;
                  for (int i_qpoint = 0; i_qpoint < row_size; ++i_qpoint) {
                    var_face[(i_outer*row_size + i_qpoint)*qpoint_stride + i_inner] = row(i_qpoint);
                  }
                }
              }
            }
          }
        }
      }
    }
  };

  /*
   * See `Refined_face.hpp`.
   * Transforms data from fine faces to coarse face by orthogonal projection.
   * This projection is conservative (in the sense that the integral of the face data does not change)
   * but of course not always exact.
   */
  template <int n_dim, int row_size>
  class Restrict_refined : public Kernel<std::vector<Kernel_face_refinement>&> {
    static constexpr int n_var = std::max(Pde_templ<n_dim, row_size>::n_extrap, Pde_templ<n_dim, row_size>::n_update);
    const Eigen::Matrix<double, row_size, row_size> restrict_mat [2];
    bool scl;
    bool off;
    int _n_var;
    int _mask;

    public:
    Restrict_refined(const Basis& basis, int mask, int n_var, bool scale = true, bool offset = false)
    : restrict_mat{basis.restrict(0), basis.restrict(1)}
    , scl{scale && Pde_templ<n_dim, row_size>::use_jacobian}
    , off{offset}
    , _n_var{n_var}
    , _mask{mask}
    {}

    virtual void operator()(Sequence<std::vector<Kernel_face_refinement>&>& ref_faces) {
      constexpr int n_face = math::pow(2, n_dim - 1);
      constexpr int nfq = math::pow(row_size, n_dim - 1);

      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_ref_face = 0; i_ref_face < ref_faces.size(); ++i_ref_face) {
        for (int i_ref = ref_faces[i_ref_face].size() - 1; i_ref >= 0; --i_ref) {
          auto ref = ref_faces[i_ref_face][i_ref];
          if (ref.mask < _mask) continue;
          double* coarse = ref.coarse[off];
          for (int i_dof = 0; i_dof < n_var*nfq; ++i_dof) coarse[i_dof] = 0.;
          for (int i_face = 0; i_face < 2; ++i_face) {
            double* fine = ref.fine[i_face][off];
            for (int i_var = 0; i_var < n_var; ++i_var) {
              double* var_face {fine + i_var*nfq};
              const int pow {n_dim - 2 - ref.split_dim};
              const int qpoint_stride {math::pow(row_size, pow)};
              for (int i_outer = 0; i_outer < nfq/(row_size*qpoint_stride); ++i_outer) {
                for (int i_inner = 0; i_inner < qpoint_stride; ++i_inner) {
                  Eigen::Matrix<double, row_size, 1> row;
                  for (int i_qpoint = 0; i_qpoint < row_size; ++i_qpoint) {
                    row(i_qpoint) = var_face[(i_outer*row_size + i_qpoint)*qpoint_stride + i_inner];
                  }
                  row = restrict_mat[i_face]*row;
                  for (int i_qpoint = 0; i_qpoint < row_size; ++i_qpoint) {
                    var_face[(i_outer*row_size + i_qpoint)*qpoint_stride + i_inner] = row(i_qpoint)*(1 + scl);
                  }
                }
              }
              for (int i_qpoint = 0; i_qpoint < nfq; ++i_qpoint) {
                coarse[i_var*nfq + i_qpoint] += var_face[i_qpoint];
              }
            }
          }
        }
      }
    }
  };

  template <int n_dim, int row_size>
  class Transfer_face_data : public Kernel<int> {
    static constexpr int _n_var = std::max(Pde_templ<n_dim, row_size>::n_extrap, Pde_templ<n_dim, row_size>::n_update);
    bool _direction;
    bool _which_transfer [3];
    int _n_var_storage;
    std::array<std::map<int, Remote_face_data>, 2>& _remote_faces;
    std::vector<Request_t>& _requests;

    public:
    Transfer_face_data(bool direction, bool conv, bool diff, bool adj, int n_var_storage,
                       std::array<std::map<int, Remote_face_data>, 2>& remote_faces, std::vector<Request_t>& requests)
    : _direction{direction}
    , _which_transfer{conv, diff, adj}
    , _n_var_storage{n_var_storage}
    , _remote_faces{remote_faces}
    , _requests{requests}
    {
      HEXED_ASSERT((conv || diff) != adj, "Adjoint or convection/diffusion data must be transferred, but not both.")
    }

    virtual void operator()(Sequence<int>&) { // takes dummy sequence since that's what the Kernel base class expects
      #if HEXED_USE_MPI
      constexpr int nfq = math::pow(row_size, n_dim - 1);
      const int copy_start = _which_transfer[2] ? 0 : (!_which_transfer[0])*_n_var_storage*nfq;
      const int copy_sz = _which_transfer[2] ? _n_var : ((_which_transfer[0] && _which_transfer[1])*_n_var_storage + _n_var)*nfq;
      Int i_request = 0;
      for (auto& pair : _remote_faces[_direction]) {
        MPI_Irecv(pair.second.buffer, pair.second.n_faces*copy_sz, MPI_DOUBLE, pair.first, tag::send_face_data,
                  MPI_COMM_WORLD, &_requests[i_request++]);
      }
      for (auto& pair : _remote_faces[!_direction]) {
        double** face_data = _which_transfer[2] ? pair.second.face_adjoint_data.data() : pair.second.face_data.data();
        Int n_faces = pair.second.n_faces;
        for (int i_face = 0; i_face < n_faces; ++i_face) {
          double* data = face_data[i_face] + copy_start;
          double* buf_data = pair.second.buffer + i_face*copy_sz;
          std::memcpy(buf_data, data, copy_sz*sizeof(double));
        }
        MPI_Isend(pair.second.buffer, n_faces*copy_sz, MPI_DOUBLE, pair.first, tag::send_face_data, MPI_COMM_WORLD,
                  &_requests[i_request++]);
      }
      MPI_Waitall(_requests.size(), _requests.data(), MPI_STATUSES_IGNORE);
      for (auto& pair : _remote_faces[_direction]) {
        double** face_data = _which_transfer[2] ? pair.second.face_adjoint_data.data() : pair.second.face_data.data();
        for (int i_face = 0; i_face < pair.second.n_faces; ++i_face) {
          double* data = face_data[i_face] + copy_start;
          double* buf_data = pair.second.buffer + i_face*copy_sz;
          std::memcpy(data, buf_data, copy_sz*sizeof(double));
        }
      }
      #endif
    }
  };

  /*! \brief Performs the update to the element state after the shared numerical flux has been computed.
   * \details In other words, performs the part of the algorithm that only uses local data
   * (or in other words does not directly depend on neighboring elements).
   * Note that face data is updated to reflect the updated interior state.
   */
  template <int n_dim, int row_size>
  class Local : public Kernel<Kernel_element&> {
    using Pde = Pde_templ<n_dim, row_size>;
    const Pde _eq;
    static constexpr int n_qpoint = math::pow(row_size, n_dim);
    Derivative<row_size> derivative;
    Mat<2, row_size> boundary;
    Mat<row_size> _nodes;
    Write_face<n_dim, row_size> write_face;
    const double _update;
    const int _stage;
    const bool _compute_residual;
    const bool _use_filter;
    int _mask;
    bool _conv_substep;
    Implicit_options _implicit_opts;

    public:
    template <typename... pde_args>
    Local(const Basis& basis, double dt, bool stage, bool compute_residual, bool use_filter, int mask,
          bool conv_substep, Implicit_options implicit_opts, pde_args... args)
    : _eq(args...)
    , derivative{basis}
    , boundary{basis.boundary()}
    , _nodes{basis.nodes()}
    , write_face(basis, args...)
    , _update{stage ? dt*basis.step_ratio() : dt}
    , _stage{stage}
    , _compute_residual{compute_residual}
    , _use_filter{use_filter}
    , _mask{mask}
    , _conv_substep{conv_substep}
    , _implicit_opts{implicit_opts}
    {
      HEXED_ASSERT(!(Pde::has_diffusion & _stage), "two-stage stabilization is not applicable to diffusion equations");
      HEXED_ASSERT(!(_stage && _compute_residual), "residual calculation is a single-stage operation");
    }

    virtual void operator()(Sequence<Kernel_element&>& elements) {
      // dummy face normal vector to use when deformed elements participate in cartesian connections
      #pragma GCC diagnostic push
      #pragma GCC diagnostic ignored "-Wunused-but-set-variable"
      double cartesian_normal [n_dim][n_dim][n_qpoint/row_size];
      #pragma GCC diagnostic pop
      for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
        for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
          for (int i_qpoint = 0; i_qpoint < n_qpoint/row_size; ++i_qpoint) {
            cartesian_normal[i_dim][j_dim][i_qpoint] = i_dim == j_dim;
          }
        }
      }

      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
        auto& elem = elements[i_elem];
        double* state = elem.state();
        std::array<double*, 6> faces;
        for (int i_face = 0; i_face < 2*n_dim; ++i_face) faces[i_face] = elem.face(i_face, false);
        std::array<double*, 6> visc_faces;
        for (int i_face = 0; i_face < 2*n_dim; ++i_face) visc_faces[i_face] = elem.face(i_face, true);
        double* tss = elem.time_step_scale();
        double nominal_shape [n_dim];
        double nominal_area [n_dim];
        double nominal_volume = 1;
        double nominal_size = 1;
        if constexpr (Pde::use_jacobian) {
          nominal_size = 0;
          for (int i_dim = 0; i_dim < n_dim; ++i_dim) nominal_shape[i_dim] = elem.nominal_shape(i_dim);
          for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
            nominal_volume *= nominal_shape[i_dim];
            nominal_area[i_dim] = 1;
            for (int j_dim = (i_dim + 1)%n_dim; j_dim != i_dim; j_dim = (j_dim + 1)%n_dim) {
              nominal_area[i_dim] *= nominal_shape[j_dim];
            }
            nominal_size = std::max(nominal_size, nominal_shape[i_dim]);
          }
        } else {
          for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
            nominal_shape[i_dim] = 1.;
            nominal_area[i_dim] = 1.;
          }
        }
        double time_rate [2][std::max(Pde::n_update, Pde::n_extrap - Pde::n_extrap/2)][n_qpoint] {}; // first part contains convective time derivative, second part diffusive
        // only need the next 2 for deformed elements
        double* nrml = nullptr; // reference level normals
        double* elem_det = nullptr; // jacobian determinant
        #pragma GCC diagnostic push
        #pragma GCC diagnostic ignored "-Wunused-but-set-variable"
        std::array<double*, 6> face_nrml;
        constexpr int visc_storage_sz = std::max(Pde::n_update, Pde::n_extrap);
        double visc_storage [n_dim][visc_storage_sz][n_qpoint] {}; // for viscous PDEs, will be used to store gradients and later viscous flux
        #pragma GCC diagnostic pop
        if constexpr (is_deformed) {
          elem_det = elem.jacobian_determinant();
          nrml = elem.reference_level_normals();
          for (int i_face = 0; i_face < 2*n_dim; ++i_face) {
            face_nrml[i_face] = elem.kernel_face_normal(i_face);
            if (!face_nrml[i_face]) face_nrml[i_face] = cartesian_normal[i_face/2][0];
          }
        }
        double* debug_variables = nullptr;
        if constexpr (config::debug_variables) debug_variables = elem.debug_variables();

        // compute gradient (times jacobian determinant, cause that's easier)
        if constexpr (Pde::has_diffusion) {
          for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
            Mat<Pde::n_extrap> grad_vars = Pde::grad_vars(_eq.fetch_extrap(n_qpoint, state + i_qpoint));
            for (int i_var = 0; i_var < Pde::n_extrap; ++i_var) {
              (&time_rate[0][0][i_qpoint])[i_var*n_qpoint] = grad_vars(i_var);
            }
          }
          for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
            for (Row_index ind(n_dim, row_size, i_dim); ind; ++ind) {
              // fetch state data
              auto row_r = Row_rw<Pde::n_extrap, row_size>::read_row(time_rate[0][0], ind);
              auto face_state = Row_rw<Pde::n_extrap, row_size>::read_bound(visc_faces, ind);
              Mat<2, Pde::n_extrap> curr_face = boundary*row_r;
              Row_rw<Pde::n_extrap, row_size>::write_bound(curr_face - face_state, visc_faces, ind);
              if constexpr (is_deformed && Pde::use_jacobian) {
                // fetch normal data
                auto row_n = Row_rw<n_dim, row_size>::read_row(nrml + i_dim*n_dim*n_qpoint, ind);
                auto face_n = Row_rw<n_dim, row_size>::read_bound(face_nrml, ind);
                // differentiate and write to temporary storage
                for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
                  for (int i_var = 0; i_var < Pde::n_extrap; ++i_var) {
                    Mat<row_size, 1> row = row_n(Eigen::all, j_dim).cwiseProduct(row_r(Eigen::all, i_var));
                    Mat<2, 1> bound = face_n(Eigen::all, j_dim).cwiseProduct(face_state(Eigen::all, i_var));
                    Row_rw<1, row_size>::write_row(derivative(row, bound)/nominal_shape[i_dim],
                                                   visc_storage[j_dim][i_var], ind, 1.);
                  }
                }
              } else {
                // differentiate and write to temporary storage
                Row_rw<Pde::n_extrap, row_size>::write_row(derivative(row_r, face_state)/nominal_shape[i_dim],
                                                           visc_storage[i_dim][0], ind, 0);
              }
            }
          }
          for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < Pde::n_update; ++j) {
              for (int k = 0; k < n_qpoint; ++k) {
                time_rate[i][j][k] = 0.;
              }
            }
          }
        }

        #if HEXED_STRICT_BR1
        constexpr int n_fqpoint = n_qpoint/row_size;
        // compute face viscous flux
        if constexpr (Pde::has_diffusion) {
          for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
            for (Row_index ind(n_dim, row_size, i_dim); ind; ++ind) {
              Mat<row_size, Pde::n_state + Pde::n_extrap*n_dim> row_data;
              for (int i_row = 0; i_row < row_size; ++i_row) {
                typename Pde::template Computation<n_dim> comp(_eq);
                int i_qpoint = ind.i_qpoint(i_row);
                comp.fetch_state(n_qpoint, state + i_qpoint);
                for (int i_var = 0; i_var < Pde::n_state; ++i_var) row_data(i_row, i_var) = comp.state(i_var);
                for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
                  for (int i_var = 0; i_var < Pde::n_extrap; ++i_var) {
                    double g = visc_storage[j_dim][i_var][i_qpoint];
                    // divide by the determinant to get the actual gradient (see above)
                    if constexpr (is_deformed && Pde::use_jacobian) g /= elem_det[i_qpoint];
                    row_data(i_row, Pde::n_state + j_dim*Pde::n_extrap + i_var) = g;
                  }
                }
              }
              Mat<2, Pde::n_state + Pde::n_extrap*n_dim> face_data;
              face_data = boundary*row_data;
              Mat<2, n_dim> face_n;
              if constexpr (is_deformed && Pde::use_jacobian) {
                face_n = Row_rw<n_dim, row_size>::read_bound(face_nrml, ind);
              } else {
                for (int i_side = 0; i_side < 2; ++i_side) face_n(i_side, all).setUnit(i_dim);
              }
              for (int i_side = 0; i_side < 2; ++i_side) {
                typename Pde::template Computation<1> comp(_eq);
                comp.state = face_data(i_side, Eigen::seqN(0, Pde::n_state));
                for (int i_grad = 0; i_grad < Pde::n_extrap*n_dim; ++i_grad) {
                  comp.gradient(i_grad) = face_data(i_side, Pde::n_state + i_grad);
                }
                comp.normal = face_n(i_side, all).transpose()*nominal_area[i_dim];
                if constexpr (Pde::needs_size) {
                  for (int j_dim = 0; j_dim < n_dim; ++j_dim) comp.nominal_size(j_dim) = nominal_shape[j_dim];
                }
                // the following line is just to make sure `Navier_stokes::compute_scalars_conv` is called
                if constexpr (Pde::has_convection) comp.compute_flux_conv();
                comp.compute_flux_diff();
                for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
                  visc_faces[2*i_dim + i_side][i_var*n_fqpoint + ind.i_face_qpoint()] = comp.flux_diff(i_var, 0);
                }
              }
            }
          }
        }
        #endif

        // compute flux
        double flux [n_dim][Pde::n_update][n_qpoint];
        double max_diff = 0;
        double max_char = 0;
        for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
          typename Pde::template Computation<n_dim> comp(_eq);
          comp.fetch_state(n_qpoint, state + i_qpoint);
          if constexpr (is_deformed && Pde::use_jacobian) {
            for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
              for (int j_dim = 0; j_dim < n_dim; ++j_dim) {
                comp.normal(j_dim, i_dim) = nrml[(i_dim*n_dim + j_dim)*n_qpoint + i_qpoint]*nominal_area[i_dim];
              }
            }
          } else {
            for (int i_dim = 0; i_dim < n_dim; ++i_dim) comp.normal(i_dim, i_dim) = nominal_area[i_dim];
          }
          if constexpr (Pde::needs_size) {
            for (int i_dim = 0; i_dim < n_dim; ++i_dim) comp.nominal_size(i_dim) = nominal_shape[i_dim];
          }
          if constexpr (Pde::has_convection) {
            comp.compute_flux_conv();
            for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
              for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
                flux[i_dim][i_var][i_qpoint] = comp.flux_conv(i_var, i_dim);
              }
            }
            comp.compute_char_speed();
            max_char = std::max(max_char, comp.char_speed);
          }
          if constexpr (Pde::has_diffusion) {
            // fetch gradient
            for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
              for (int i_var = 0; i_var < Pde::n_extrap; ++i_var) {
                comp.gradient(i_var, i_dim) = visc_storage[i_dim][i_var][i_qpoint];
              }
            }
            if constexpr (is_deformed && Pde::use_jacobian) comp.gradient /= elem_det[i_qpoint]; // divide by the determinant to get the actual gradient (see above)
            // compute flux and write to temporary storage
            comp.compute_flux_diff();
            for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
              for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
                visc_storage[i_dim][i_var][i_qpoint] = comp.flux_diff(i_var, i_dim);
              }
            }
            comp.compute_diffusivity();
            max_diff = std::max(max_diff, comp.diffusivity);
          }
          if constexpr (Pde::has_source) if (!_stage) {
            comp.compute_source();
            double mult = nominal_volume;
            if constexpr (is_deformed && Pde::use_jacobian) mult *= elem_det[i_qpoint];
            for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
              time_rate[1][i_var][i_qpoint] = mult*comp.source(i_var);
            }
          }
          if constexpr (config::debug_variables) if (comp.debug_vars_set) {
            for (int i_var = 0; i_var < config::debug_variables; ++i_var) {
              debug_variables[i_var*n_qpoint + i_qpoint] = comp.debug_variables(i_var);
            }
          }
        }

        // compute residual
        for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
          for (Row_index ind(n_dim, row_size, i_dim); ind; ++ind) {
            Mat<row_size, Pde::n_update> row_f;
            Mat<2, Pde::n_update> face_f;
            if constexpr (Pde::has_convection) {
              // fetch row data
              row_f = Row_rw<Pde::n_update, row_size>::read_row(flux[i_dim][0], ind);
              // fetch face data
              face_f = Row_rw<Pde::n_update, row_size>::read_bound(faces, ind);
              // differentiate and write to temporary storage
              Row_rw<Pde::n_update, row_size>::write_row(-derivative(row_f, face_f), time_rate[0][0], ind, 1.);
            }
            // compute viscous update
            if constexpr (Pde::has_diffusion) {
              row_f = Row_rw<Pde::n_update, row_size>::read_row(visc_storage[i_dim][0], ind);
              #if !HEXED_STRICT_BR1
              face_f = boundary*row_f;
              // write viscous row_f to faces to enable calculation of the numerical row_f
              double shape_factor [2] {nominal_area[i_dim], nominal_area[i_dim]};
              if constexpr (is_deformed && Pde::use_jacobian) {
                Mat<2, n_dim> face_n = Row_rw<n_dim, row_size>::read_bound(face_nrml, ind);
                for (int is_positive : {0, 1}) shape_factor[is_positive] *= face_n(is_positive, all).norm();
              }
              for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
                for (int is_positive : {0, 1}) {
                  double& v = visc_faces[ind.i_dim*2 + is_positive][i_var*ind.n_fqpoint + ind.i_face_qpoint()];
                  double scaled_diff = shape_factor[is_positive]*math::sign(is_positive)*v;
                  double total_penalty = max_diff*diffusive_penalty/nominal_size + max_char*convective_penalty;
                  double f = face_f(is_positive, i_var) + scaled_diff*total_penalty;
                  v = f;
                }
              }
              #endif
              Row_rw<Pde::n_update, row_size>::write_row(-derivative(row_f), time_rate[1][0], ind, 1.);
            }
          }
        }

        bool fringe = elem.mask() < _mask;
        // write update to interior
        double* ref_state = elem.residual_cache();
        for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
          Mat<Pde::n_update> update;
          update.setZero();
          double mult = _update*tss[i_qpoint]/nominal_volume*(!fringe);
          if (_implicit_opts.is_implicit) {
            mult *= _implicit_opts.time_step/(_implicit_opts.time_step + _update*tss[i_qpoint]);
          }
          if constexpr (is_deformed && Pde::use_jacobian) mult /= elem_det[i_qpoint];
          for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
            double u = time_rate[0][i_var][i_qpoint];
            if (_stage) {
              u -= ref_state[i_var*n_qpoint + i_qpoint];
            } else {
              if constexpr (Pde::has_convection) ref_state[i_var*n_qpoint + i_qpoint] = u;
              if constexpr (Pde::has_diffusion || Pde::has_source) u += time_rate[1][i_var][i_qpoint];
              if (_implicit_opts.is_implicit) {
                u += (ref_state[(Pde::n_update*(1 + is_deformed) + i_var)*n_qpoint + i_qpoint]
                      - state[i_var*n_qpoint + i_qpoint]/_implicit_opts.time_step)
                     *nominal_volume*(is_deformed && Pde::use_jacobian ? elem_det[i_qpoint] : 1.);
              }
              if constexpr (is_deformed) {
                if (_conv_substep) {
                  double& diff_cache = ref_state[(Pde::n_update + i_var)*n_qpoint + i_qpoint];
                  if constexpr (Pde::has_diffusion || Pde::has_source) diff_cache = time_rate[1][i_var][i_qpoint];
                  else u += diff_cache;
                }
              }
            }
            u *= mult;
            if (_compute_residual) ref_state[i_var*n_qpoint + i_qpoint] = u;
            else update(i_var) = u;
          }
          _eq.write_update(update, n_qpoint, state + i_qpoint, !Pde::has_diffusion && !_stage, _update);
        }

        // write updated state to face storage.
        // For viscous, don't bother since we still have to add the numerical flux term
        if constexpr (!Pde::has_diffusion) write_face(state, faces, visc_faces);
      }
    }
  };

  //! account for the difference between the real and numerical viscous fluxes to enforce conservation
  template <int n_dim, int row_size>
  class Reconcile_ldg_flux : public Kernel<Kernel_element&> {
    using Pde = Pde_templ<n_dim, row_size>;
    const Pde _eq;
    static constexpr int n_qpoint = math::pow(row_size, n_dim);
    Mat<row_size> _nodes;
    Derivative<row_size> derivative;
    Write_face<n_dim, row_size> write_face;
    double _update;
    int _stage;
    bool _compute_residual;
    bool _use_filter;
    int _mask;
    bool _conv_substep;

    public:
    template <typename... pde_args>
    Reconcile_ldg_flux(const Basis& basis, double dt, int which_stage, bool compute_residual, bool use_filter,
                       int mask, bool conv_substep, pde_args... args)
    : _eq(args...)
    , _nodes{basis.nodes()}
    , derivative{basis}
    , write_face(basis, args...)
    , _update{dt}
    , _stage{which_stage}
    , _compute_residual{compute_residual}
    , _use_filter{use_filter}
    , _mask{mask}
    , _conv_substep{conv_substep}
    {
      HEXED_ASSERT(!(Pde::has_diffusion & _stage), "two-stage stabilization is not applicable to diffusion equations");
      HEXED_ASSERT(Pde::has_convection || !_stage, "for pure diffusion use alternating time steps");
    }

    virtual void operator()(Sequence<Kernel_element&>& elements) {
      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
        auto& elem = elements[i_elem];
        double* state = elem.state();
        std::array<double*, 6> visc_faces;
        for (int i_face = 0; i_face < 2*n_dim; ++i_face) visc_faces[i_face] = elem.face(i_face, true);
        double* tss = elem.time_step_scale();
        double nominal_volume = 1;
        if constexpr (Pde::use_jacobian) {
          for (int i_dim = 0; i_dim < n_dim; ++i_dim) nominal_volume *= elem.nominal_shape(i_dim);
        }
        double time_rate [Pde::n_update][n_qpoint] {};
        double* elem_det = nullptr;
        if constexpr (is_deformed) {
          elem_det = elem.jacobian_determinant();
        }
        // fetch the flux difference and lift it to the interior temporary storage
        for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
          for (Row_index ind(n_dim, row_size, i_dim); ind; ++ind) {
            auto bound_f = Row_rw<Pde::n_update, row_size>::read_bound(visc_faces, ind);
            Row_rw<Pde::n_update, row_size>::write_row(-derivative.boundary_term(bound_f), time_rate[0], ind, 1.);
          }
        }

        bool fringe = elem.mask() < _mask;
        // write update to interior
        double* res_cache = elem.residual_cache();
        for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
          double mult = _update*tss[i_qpoint]/nominal_volume*(!fringe);
          if constexpr (is_deformed && Pde::use_jacobian) mult /= elem_det[i_qpoint];
          if (_compute_residual) {
            for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
              res_cache[i_var*n_qpoint + i_qpoint] += time_rate[i_var][i_qpoint]*mult;
            }
          } else {
            Mat<Pde::n_update> update;
            for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
              update(i_var) = time_rate[i_var][i_qpoint]*mult;
              if constexpr (is_deformed) if (_conv_substep) {
                res_cache[(Pde::n_update + i_var)*n_qpoint + i_qpoint] += time_rate[i_var][i_qpoint];
              }
            }
            _eq.write_update(update, n_qpoint, state + i_qpoint, true, _update);
          }
        }
        // *now* we can extrapolate state to faces
        std::array<double*, 6> faces;
        for (int i_face = 0; i_face < 2*n_dim; ++i_face) faces[i_face] = elem.face(i_face, false);
        write_face(state, faces, visc_faces);
      }
    }
  };

  /*! \brief Computes the shared numerical flux at the element interfaces.
   * \details Requires that the state has been written to the face storage
   * and replaces the state of both faces with the computed flux.
   */
  template <int n_dim, int row_size>
  class Neighbor : public Kernel<Hard_kernel_connection> {
    using Pde = Pde_templ<n_dim, row_size>;
    const Pde _eq;
    static constexpr int n_fqpoint = math::pow(row_size, n_dim - 1);
    const int _stage;
    const int _mask;

    public:
    template <typename... pde_args>
    Neighbor(int i_stage, int mask, pde_args... args) : _eq(args...), _stage{i_stage}, _mask{mask} {}

    virtual void operator()(Sequence<Hard_kernel_connection>& connections) {
      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_con = 0; i_con < connections.size(); ++i_con) {
        auto con = connections[i_con];
        auto dir = con.direction;
        double nominal_area = con.nominal_area;
        double face [2 + 2*Pde::has_diffusion][Pde::n_extrap*n_fqpoint] {}; // copying face data to temporary stack storage improves efficiency
        #pragma GCC diagnostic push
        #pragma GCC diagnostic ignored "-Wunused-but-set-variable"
        double face_nrml [n_dim*n_fqpoint]; // only set for deformed
        #pragma GCC diagnostic pop
        int sign [2] {1, 1}; // records whether the normal vector on each side needs to be flipped to obey sign convention
        // fetch face data
        for (int i_side = 0; i_side < 2; ++i_side) {
          #if HEXED_EXTRAP_GRAD_VARS
          for (int is_visc = 0; is_visc < 1 + Pde::has_diffusion; ++is_visc) {
          #else
          const int is_visc = 0; {
          #endif
            double* f = con.state[i_side][is_visc];
            for (int i_dof = 0; i_dof < Pde::n_extrap*n_fqpoint; ++i_dof) {
              face[2*is_visc + i_side][i_dof] = f[i_dof];
            }
          }
        }
        Face_permutation<n_dim, row_size> perm0(dir, face[1]); // only used for deformed
        Face_permutation<n_dim, row_size> perm1(dir, face[1 + 2*Pde::has_diffusion]);
        if constexpr (is_deformed) {
          // if order of quadrature points on both faces does not match, reorder face 1 to match face 0
          perm0.match_faces();
          #if HEXED_EXTRAP_GRAD_VARS
          if constexpr (Pde::has_diffusion) perm1.match_faces();
          #endif
          for (int i_side : {0, 1}) sign[i_side] = 1 - 2*dir.flip_normal(i_side);
          double* n = con.normal;
          for (int i_dof = 0; i_dof < n_dim*n_fqpoint; ++i_dof) {
            face_nrml[i_dof] = n[i_dof];
          }
        }
        // compute flux
        for (int i_qpoint = 0; i_qpoint < n_fqpoint; ++i_qpoint) {
          // compute average face state for LDG scheme
          if constexpr (Pde::has_diffusion) {
            Mat<Pde::n_extrap> avg = Mat<Pde::n_extrap>::Zero();
            for (int i_side = 0; i_side < 2; ++i_side) {
              Mat<Pde::n_extrap> f;
              for (int i_var = 0; i_var < Pde::n_extrap; ++i_var) f(i_var) = face[i_side][i_var*n_fqpoint + i_qpoint];
              #if !HEXED_EXTRAP_GRAD_VARS
              f = Pde::grad_vars(f);
              #endif
              avg += .5*f;
            }
            for (int i_side = 0; i_side < 2; ++i_side) {
              for (int i_var = 0; i_var < Pde::n_extrap; ++i_var) {
                face[2 + i_side][i_var*n_fqpoint + i_qpoint] = avg(i_var);
              }
            }
          }
          if constexpr (Pde::has_convection) {
            // fetch data
            typename Pde::template Computation<1> comp [2] {_eq, _eq};
            if constexpr (is_deformed && Pde::use_jacobian) {
              for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
                comp[0].normal(i_dim) = sign[0]*face_nrml[i_dim*n_fqpoint + i_qpoint];
              }
            } else comp[0].normal.setUnit(dir.i_dim[0]);
            comp[0].normal *= nominal_area;
            comp[1].normal = comp[0].normal;
            for (int i_side = 0; i_side < 2; ++i_side) {
              comp[i_side].fetch_extrap_state(n_fqpoint, face[i_side] + i_qpoint);
            }
            // compute flux
            for (int i_side = 0; i_side < 2; ++i_side) {
              comp[i_side].compute_flux_conv();
              comp[i_side].compute_char_speed();
            }
            Mat<Pde::n_update> flux = .5*(
              comp[0].flux_conv + comp[1].flux_conv
              + std::max(comp[0].char_speed, comp[1].char_speed)*comp[0].normal.norm()
                *(comp[0].update_state - comp[1].update_state)
            );
            for (int i_side = 0; i_side < 2; ++i_side) {
              for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
                face[i_side][i_var*n_fqpoint + i_qpoint] = sign[i_side]*flux(i_var);
              }
            }
          }
        }
        if constexpr (is_deformed) {
          perm0.restore(); // restore data of face 1 to original order
          if constexpr (Pde::has_diffusion) perm1.restore();
        }
        // write data to actual face storage on heap
        for (int i_side = 0; i_side < 2; ++i_side) if (con.mask[i_side] >= _mask) {
          // write flux
          if constexpr (Pde::has_convection) {
            double* f = con.state[i_side][0];
            for (int i_dof = 0; i_dof < Pde::n_update*n_fqpoint; ++i_dof) {
              if (std::isfinite(face[i_side][i_dof])) {
                f[i_dof] = face[i_side][i_dof];
              }
            }
          }
          // write average face state
          if constexpr (Pde::has_diffusion) {
            double* f = con.state[i_side][1];
            for (int i_dof = 0; i_dof < Pde::n_extrap*n_fqpoint; ++i_dof) {
              if (std::isfinite(face[2 + i_side][i_dof])) {
                f[i_dof] = face[2 + i_side][i_dof];
              }
            }
          }
        }
      }
    }
  };

  //! compute the difference between the numerical (average) viscous flux and
  //! the viscous flux on each face in preparation for reconciling the different face fluxes
  template <int n_dim, int row_size>
  class Neighbor_reconcile : public Kernel<Hard_kernel_connection> {
    using Pde = Pde_templ<n_dim, row_size>;
    static constexpr int n_fqpoint = math::pow(row_size, n_dim - 1);
    const int _mask;

    public:
    Neighbor_reconcile(int mask) : _mask{mask} {}
    virtual void operator()(Sequence<Hard_kernel_connection>& connections) {
      #if !HEXED_USE_MPI
      #pragma omp parallel for
      #endif
      for (int i_con = 0; i_con < connections.size(); ++i_con) {
        auto con = connections[i_con];
        auto dir = con.direction;
        double face [2][Pde::n_update*n_fqpoint]; // copying face data to temporary stack storage improves efficiency
        int sign [2] {1, 1}; // records whether the normal vector on each side needs to be flipped to obey sign convention
        // fetch face data
        for (int i_side = 0; i_side < 2; ++i_side) {
          double* f = con.state[i_side][true];
          for (int i_dof = 0; i_dof < Pde::n_update*n_fqpoint; ++i_dof) face[i_side][i_dof] = f[i_dof];
        }
        Face_permutation<n_dim, row_size> perm(dir, face[1]); // only used for deformed
        if constexpr (is_deformed) {
          perm.match_faces(); // if order of quadrature points on both faces does not match, reorder face 1 to match face 0
          for (int i_side : {0, 1}) sign[i_side] = 1 - 2*dir.flip_normal(i_side);
        }
        // compute flux
        for (int i_qpoint = 0; i_qpoint < n_fqpoint; ++i_qpoint) {
          for (int i_var = 0; i_var < Pde::n_update; ++i_var) {
            double avg = 0;
            for (int i_side = 0; i_side < 2; ++i_side) {
              avg += .5*sign[i_side]*face[i_side][i_var*n_fqpoint + i_qpoint];
            }
            for (int i_side = 0; i_side < 2; ++i_side) face[i_side][i_var*n_fqpoint + i_qpoint] = sign[i_side]*avg;
          }
        }
        if constexpr (is_deformed) perm.restore(); // restore data of face 1 to original order
        // write data to actual face storage on heap
        for (int i_side = 0; i_side < 2; ++i_side) if (con.mask[i_side] >= _mask) {
          double* f = con.state[i_side][true];
          for (int i_dof = 0; i_dof < Pde::n_update*n_fqpoint; ++i_dof) f[i_dof] = face[i_side][i_dof];
        }
      }
    }
  };

  //! compute the maximum stable time step
  template <int n_dim, int row_size>
  class Max_dt : public Kernel<Kernel_element&, double> {
    using Pde = Pde_templ<n_dim, row_size>;
    const Pde _eq;
    double _max_cfl_c;
    double _max_cfl_d;
    double _safety_conv;
    double _safety_diff;
    bool _is_local;
    bool _calc_ts_ratio;
    Mat<row_size> _nodes;

    public:
    template <typename... pde_args>
    Max_dt(const Basis& basis, bool is_local, bool use_filter, double safety_conv, double safety_diff, bool calc_ts_ratio, pde_args... args)
    : _eq(args...)
    , _max_cfl_c{basis.max_cfl()}
    , _max_cfl_d{-2/basis.min_eig_diffusion()}
    , _safety_conv{safety_conv}
    , _safety_diff{safety_diff}
    , _is_local{is_local}
    , _calc_ts_ratio{calc_ts_ratio}
    {
      for (int i_node = 0; i_node < row_size; ++i_node) _nodes(i_node) = basis.node(i_node);
    }

    virtual double operator()(Sequence<Kernel_element&>& elements) {
      constexpr int n_qpoint = math::pow(row_size, n_dim);
      // compute the maximum stable time step for all elements and take the minimum
      double dt = std::numeric_limits<double>::max();
      #if !HEXED_USE_MPI
      #pragma omp parallel for reduction(min:dt)
      #endif
      for (int i_elem = 0; i_elem < elements.size(); ++i_elem) {
        Kernel_element& elem {elements[i_elem]};
        double* state = elem.state();
        double* tss = elem.time_step_scale();
        Mat<math::pow(2, n_dim)> vertex_spacing;
        for (unsigned i_vert = 0; i_vert < vertex_spacing.size(); ++i_vert) {
          vertex_spacing(i_vert) = elem.vertex_time_step_scale(i_vert);
        }
        if (_calc_ts_ratio) {
          elem.ts_ratio_diffusion = 0;
          elem.ts_ratio_decay = 0;
        }
        for (int i_qpoint = 0; i_qpoint < n_qpoint; ++i_qpoint) {
          // get mesh spacing
          Mat<n_dim> coords;
          for (int i_dim = 0; i_dim < n_dim; ++i_dim) {
            coords(i_dim) = _nodes((i_qpoint/math::pow(row_size, n_dim - 1 - i_dim))%row_size);
          }
          double spacing = math::interp(vertex_spacing, coords);
          // fetch state
          typename Pde::template Computation<n_dim> comp(_eq);
          comp.fetch_state(n_qpoint, state + i_qpoint);
          if constexpr (Pde::needs_size) {
            for (int i_dim = 0; i_dim < n_dim; ++i_dim) comp.nominal_size(i_dim) = elem.nominal_shape(i_dim);
          }
          // compute time step
          double scale_conv = 0;
          double scale_diff = 0;
          double scale_decay = 0;
          if constexpr (Pde::has_convection) {
            comp.compute_char_speed();
            scale_conv = comp.char_speed/_max_cfl_c/spacing;
          }
          if constexpr (Pde::has_diffusion) {
            comp.compute_diffusivity();
            scale_diff = comp.diffusivity/_max_cfl_d/spacing/spacing;
          }
          if constexpr (Pde::has_source) {
            comp.compute_decay();
            scale_decay = comp.decay; // should be comp.decay/2, but i'm nervous
          }
          if (_calc_ts_ratio) {
            double total_scale = scale_conv + scale_diff + scale_decay;
            elem.ts_ratio_diffusion = std::max(elem.ts_ratio_diffusion, scale_diff/total_scale);
            elem.ts_ratio_decay = std::max(elem.ts_ratio_decay, scale_decay/total_scale);
          }
          double scale = scale_conv/_safety_conv + scale_diff/_safety_diff + scale_decay;
          if (_is_local) {
            tss[i_qpoint] = 1./scale;
          } else {
            tss[i_qpoint] = 1.;
            dt = std::min(dt, 1./scale);
          }
        }
      }
      return _is_local ? 1. : dt;
    }
  };
};

}
#endif
