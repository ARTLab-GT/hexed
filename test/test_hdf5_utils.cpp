#include <catch2/catch_all.hpp>
#include <hexed/hdf5_utils.hpp>
#include <hexed/Mpi.hpp>

TEST_CASE("hdf5_utils") {
  if (hexed::world_rank() == 0) {
    {
      hid_t file = H5Fcreate("hdf5_test.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      hexed::hdf5_utils::add_attr(file, "ubiquitous", 6);
      hexed::hdf5_utils::add_attr<hexed::Int>(file, "mendacious", (hexed::Int)7);
      hexed::hdf5_utils::add_attr(file, "polyglottal", 0.42);
      REQUIRE(hexed::hdf5_utils::get_attr<int>(file, "ubiquitous") == 6);
      REQUIRE(hexed::hdf5_utils::get_attr<hexed::Int>(file, "mendacious") == 7);
      REQUIRE(hexed::hdf5_utils::get_attr<double>(file, "polyglottal") == Catch::Approx(0.42));
      hsize_t dims[2] = {3, 2};
      hid_t dsp = H5Screate_simple(2, dims, nullptr);
      hid_t dset = H5Dcreate(file, "/some_data", hexed::hdf5_utils::type<double>(), dsp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      H5Sclose(dsp);
      hexed::hdf5_utils::write(dset, 0, 0, 0.0);
      hexed::hdf5_utils::write(dset, 0, 1, 0.1);
      hexed::hdf5_utils::write(dset, 1, 0, 0.2);
      hexed::hdf5_utils::write(dset, 1, 1, 0.3);
      hexed::hdf5_utils::write(dset, 2, 0, 0.4);
      hexed::hdf5_utils::write(dset, 2, 1, 0.5);
      REQUIRE(hexed::hdf5_utils::read<double>(dset, 0, 1) == Catch::Approx(.1));
      REQUIRE(hexed::hdf5_utils::read<double>(dset, 1, 0) == Catch::Approx(.2));
      REQUIRE(hexed::hdf5_utils::read<double>(dset, 2, 1) == Catch::Approx(.5));
      H5Dclose(dset);
      H5Fclose(file);
    }
    REQUIRE(hexed::hdf5_utils::get_attr<int>("hdf5_test.h5", "ubiquitous") == 6);
    REQUIRE(hexed::hdf5_utils::get_attr<hexed::Int>("hdf5_test.h5", "mendacious") == 7);
    REQUIRE(hexed::hdf5_utils::get_attr<double>("hdf5_test.h5", "polyglottal") == Catch::Approx(0.42));
  }
}
