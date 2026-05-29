#ifndef HEXED_HDF5_UTILS_HPP_
#define HEXED_HDF5_UTILS_HPP_

#include <hdf5.h>
#include <string>
#include "utils.hpp"

//! \brief Convenience wrappers for some common and verbose HDF5 operations.
namespace hexed::hdf5_utils {

//! \brief Fetches the HDF5 C type ID that describes the type `T`.
template <typename T> hid_t type();
template<> hid_t type<double>();
template<> hid_t type<Int>();
template<> hid_t type<int>();

//! \brief Adds a scalar attribute `attr_name` with value `value` to `obj`.
template <typename T>
void add_attr(hid_t obj, std::string attr_name, T value) {
  hsize_t dim = 1;
  hid_t dsp = H5Screate_simple(1, &dim, nullptr);
  hid_t attr = H5Acreate(obj, attr_name.c_str(), type<T>(), dsp, H5P_DEFAULT, H5P_DEFAULT);
  H5Awrite(attr, type<T>(), &value);
  H5Aclose(attr);
  H5Sclose(dsp);
}

//! \brief Returns the value of attribute `attr_name` from `obj`.
template <typename T>
T get_attr(hid_t obj, std::string attr_name) {
  hid_t attr = H5Aopen(obj, attr_name.c_str(), H5P_DEFAULT);
  T value;
  H5Aread(attr, type<T>(), &value);
  H5Aclose(attr);
  return value;
}

//! \brief Returns the value of attribute `attr_name` from HDF5 file named `file_name`.
template <typename T>
T get_attr(std::string file_name, std::string attr_name) {
  hid_t file = H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  T value = get_attr<T>(file, attr_name);
  H5Fclose(file);
  return value;
}

//! \brief Writes an entry to a 2D HDF5 DataSet.
template <typename T>
void write(hid_t dset, Int row, Int col, T value) {
  hsize_t dims[2] {1, 1};
  hid_t mspace = H5Screate_simple(2, dims, nullptr);
  hsize_t offset[2] {hsize_t(row), hsize_t(col)};
  hsize_t stride[2] {1, 1};
  hsize_t block[2]  {1, 1};
  hid_t fspace = H5Dget_space(dset);
  H5Sselect_hyperslab(fspace, H5S_SELECT_SET, offset, stride, dims, block);
  H5Dwrite(dset, type<T>(), mspace, fspace, H5P_DEFAULT, &value);
  H5Sclose(fspace);
  H5Sclose(mspace);
}

//! \brief Reads an entry from a 2D HDF5 DataSet.
template <typename T>
T read(hid_t dset, Int row, Int col) {
  hsize_t dims[2] {1, 1};
  hid_t mspace = H5Screate_simple(2, dims, nullptr);
  hsize_t offset[2] {hsize_t(row), hsize_t(col)};
  hsize_t stride[2] {1, 1};
  hsize_t block[2]  {1, 1};
  hid_t fspace = H5Dget_space(dset);
  H5Sselect_hyperslab(fspace, H5S_SELECT_SET, offset, stride, dims, block);
  T data;
  H5Dread(dset, type<T>(), mspace, fspace, H5P_DEFAULT, &data);
  H5Sclose(fspace);
  H5Sclose(mspace);
  return data;
}

herr_t error_handler(hid_t estack, void* client_data);

}
#endif
