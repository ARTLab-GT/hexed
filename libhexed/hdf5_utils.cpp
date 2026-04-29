#include <hexed/hdf5_utils.hpp>

namespace hexed::hdf5_utils {

template<> hid_t type<double>() {return H5T_NATIVE_DOUBLE;}
template<> hid_t type<Int>()    {return H5T_NATIVE_LONG;}
template<> hid_t type<int>()    {return H5T_NATIVE_INT;}

}
