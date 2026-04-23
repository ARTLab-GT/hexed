#ifndef HEXED_STORAGE_PARAMS_HPP_
#define HEXED_STORAGE_PARAMS_HPP_

#include <vector>

namespace hexed {

//! \brief the parameters of the numerical scheme that are necessary to determine storage requirements
class Storage_params {
  public:
  //! \brief number of variables in the artificial viscosity advection equation
  static constexpr int n_advection(int row_size) {return row_size;}

  int n_stage; //!< \brief number of time integration stages
  int n_var; //!< \brief number of independent physical state variables
  int n_dim; //!< \brief number of dimensions
  int row_size; //!< \brief \ref basis_row_size "row size" of basis
  static constexpr int n_forcing = 1; //!< \brief number of artificial viscosity forcing variables
  static constexpr int n_offset = 2;

  int n_qpoint() const; //!< \brief number of quadrature points per element
  int n_face_qpoint() const; //!< \brief number of quadrature points on each element face
  int n_dof() const; //!< \brief total number of physical degrees of freedom per element
  int size() const; //!< \brief total number of values that must be stored per element (including stages)
  int n_vertices() const; //!< \brief number of vertices of each element
  int n_var_numeric() const; //!< \brief number of _numerical_ variables (as opposed to physical state variables)
  int n_dof_numeric() const; //!< \brief number of numerical degrees of freedom
  int face_size(bool is_def, bool aligned = false) const;
  //! \brief Shape of the `Array` required to hold the physical state variables
  std::vector<int> physical_shape() const;
  //! \brief Shape of the `Array` required to hold the full numerical state variables
  std::vector<int> numerical_shape() const;

  static constexpr int tss_offset(int n_var) {return n_var + 0;}
  static constexpr int bulk_av_offset(int n_var) {return n_var + 1;}
  static constexpr int laplacian_av_offset(int n_var) {return n_var + 2;}
  static constexpr int forcing_offset(int n_var) {return n_var + 3;}
  static constexpr int advection_offset(int n_var) {return n_var + 3 + n_forcing;}

  static constexpr int residual_cache_offset(int n_var, int row_size) {
    return advection_offset(n_var) + n_offset*n_advection(row_size);
  }

  static constexpr int face_normal_offset(int n_dim, int n_var, int row_size) {
    return std::max(2*n_var, n_dim + n_advection(row_size));
  }
};

//! \relates Storage_params
bool operator==(Storage_params, Storage_params);
//! \relates Storage_params
bool operator!=(Storage_params, Storage_params);
//! \relates Storage_params
std::string to_string(Storage_params);

}
#endif
