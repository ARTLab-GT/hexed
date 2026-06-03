#include <hexed/hdf5_utils.hpp>

namespace hexed::hdf5_utils {

template<> hid_t type<double>() {return H5T_NATIVE_DOUBLE;}
template<> hid_t type<Int>()    {return H5T_NATIVE_LONG;}
template<> hid_t type<int>()    {return H5T_NATIVE_INT;}

herr_t error_handler(hid_t estack, void* client_data) {
  H5Eprint2(estack, static_cast<FILE*>(client_data));
  HEXED_THROW("I/O operation failed in HDF5 library (stack trace printed to `stderr`)") throw;
}

}
