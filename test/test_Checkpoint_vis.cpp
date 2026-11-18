#include <filesystem>
#include <fstream>
#include <catch2/catch_all.hpp>
#include <hexed/config.hpp>
#include <hexed/Accessible_mesh.hpp>
#include <hexed/Checkpoint_vis.hpp>
#include <hexed/Namespace.hpp>
#include <hexed/Interpreter.hpp>
#include <hexed/hdf5_utils.hpp>
#include <hexed/Mpi.hpp>

#if 0
namespace {

// Writes a `.state.h5` file matching the layout produced by `Solver::write_state`,
// with a spatially-uniform state (so the reconstructed flow variables have known values).
void write_uniform_state(std::string name, hexed::Storage_params params, int n_elem,
                         const std::vector<double>& state_vars) {
  std::string file_name = hexed::str_cat(name, ".rank", hexed::world_rank(), ".state.h5");
  hid_t file = H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  hsize_t n_var_numeric = params.n_var_numeric();
  hsize_t n_var = params.n_var;
  hsize_t n_qpoint = params.n_qpoint();
  hsize_t n_fqpoint = params.n_face_qpoint();
  hsize_t state_dims[3] {hsize_t(n_elem), n_var_numeric, n_qpoint};
  hsize_t flux_dims[4] {hsize_t(n_elem), hsize_t(2*params.n_dim), n_var, n_fqpoint};
  hid_t fspace = H5Screate_simple(3, state_dims, nullptr);
  hid_t state_dset = H5Dcreate(file, "state", H5T_NATIVE_DOUBLE, fspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Sclose(fspace);
  fspace = H5Screate_simple(4, flux_dims, nullptr);
  hid_t flux_dset = H5Dcreate(file, "face_flux", H5T_NATIVE_DOUBLE, fspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Sclose(fspace);
  // one element's numeric state, uniform over quadrature points
  std::vector<double> elem_state(n_var_numeric*n_qpoint, 0.);
  for (int i_var = 0; i_var < int(n_var); ++i_var) {
    for (hsize_t i_q = 0; i_q < n_qpoint; ++i_q) elem_state[i_var*n_qpoint + i_q] = state_vars[i_var];
  }
  std::vector<double> elem_flux(2*params.n_dim*n_var*n_fqpoint, 0.);
  hsize_t one_state[3] {1, n_var_numeric, n_qpoint};
  hsize_t one_flux[4] {1, hsize_t(2*params.n_dim), n_var, n_fqpoint};
  for (hsize_t i_elem = 0; i_elem < hsize_t(n_elem); ++i_elem) {
    hid_t mspace = H5Screate_simple(3, one_state, nullptr);
    hsize_t offset[3] {i_elem, 0, 0};
    hsize_t stride[3] {1, 1, 1};
    hid_t dspace = H5Dget_space(state_dset);
    H5Sselect_hyperslab(dspace, H5S_SELECT_SET, offset, stride, one_state, nullptr);
    H5Dwrite(state_dset, H5T_NATIVE_DOUBLE, mspace, dspace, H5P_DEFAULT, elem_state.data());
    H5Sclose(dspace);
    H5Sclose(mspace);
    mspace = H5Screate_simple(4, one_flux, nullptr);
    hsize_t foffset[4] {i_elem, 0, 0, 0};
    hsize_t fstride[4] {1, 1, 1, 1};
    dspace = H5Dget_space(flux_dset);
    H5Sselect_hyperslab(dspace, H5S_SELECT_SET, foffset, fstride, one_flux, nullptr);
    H5Dwrite(flux_dset, H5T_NATIVE_DOUBLE, mspace, dspace, H5P_DEFAULT, elem_flux.data());
    H5Sclose(dspace);
    H5Sclose(mspace);
  }
  H5Dclose(state_dset);
  H5Dclose(flux_dset);
  H5Fclose(file);
}

int count_csv_data_rows(std::string file_name) {
  std::ifstream f(file_name);
  if (!f) return -1;
  int n = 0;
  std::string line;
  std::getline(f, line); // header
  while (std::getline(f, line)) if (!line.empty()) ++n;
  return n;
}

}

TEST_CASE("Checkpoint_vis") {
  hexed::world_barrier();
  const int row_size = std::min(4, hexed::config::max_row_size);
  const int n_dim = 2;
  hexed::Storage_params params {2, n_dim + 2, n_dim, row_size}; // laminar 2D: n_var = n_dim + 2
  const std::string name = "checkpoint_vis_test";
  const double density = 1.225;
  const double energy = 2.5e5;
  const double momentum0 = 10.;
  const double momentum1 = -3.;
  int n_elem = 0;

  // Only rank 0 owns the (non-distributed) mesh, so it writes the single-rank checkpoint.
  if (hexed::world_rank() == 0) {
    hexed::Accessible_mesh mesh(params, hexed::laminar);
    std::vector<std::shared_ptr<hexed::Flow_bc>> bcs;
    for (int i = 0; i < 2*n_dim + 1; ++i) bcs.push_back(std::make_shared<hexed::Copy>());
    mesh.add_tree(bcs, 0.8, hexed::Mat<2>{0.1, 0.2});
    mesh.update([](hexed::Element&, int){return true;},
                [](hexed::Element&, int){return false;}); // one uniform refinement -> 4 elements
    n_elem = mesh.elements().size();
    REQUIRE(n_elem == 4);
    mesh.write(name); // writes .tree.h5 and .mesh.h5
    // state variable order: [momentum0, ..., momentum_{n-1}, density, energy]
    std::vector<double> state_vars {momentum0, momentum1, density, energy};
    write_uniform_state(name, params, n_elem, state_vars);
  }
  hexed::world_barrier();

  // Namespace supplying the visualization parameters, populated the same way the HIL preload would.
  auto space = std::make_shared<hexed::Namespace>();
  space->assign<std::string>("vis_field_vars",
    "velocity0 = momentum0/density; velocity1 = momentum1/density; pressure = 0.4*(energy - 0.5*(momentum0^2 + momentum1^2)/density); rho = density;");
  space->assign<double>("flow_time", 0.);

  hexed::Checkpoint_vis vis(name, space, /*max_batch=*/2); // small batch to exercise batching
  REQUIRE(vis.checkpoint_world_size() == 1);
  REQUIRE(vis.n_dim() == n_dim);

  const int n_sample = 5;
  vis.visualize_field("csv", name + "_field", space->get<std::string>("vis_field_vars"), n_sample, false);
  hexed::world_barrier();

  // Verify the output on the rank that actually processed the (single) checkpoint rank: vis rank 0.
  if (hexed::world_rank() == 0) {
    std::string out = (hexed::world_size() > 1 && HEXED_USE_MPI) ? name + "_field_rank0.csv" : name + "_field.csv";
    // when there is only one visualizing rank, no rank suffix is appended
    if (hexed::world_size() == 1) out = name + "_field.csv";
    REQUIRE(std::filesystem::exists(out));
    int n_rows = count_csv_data_rows(out);
    // one row per sample node: n_elem * n_sample^n_dim
    REQUIRE(n_rows == 4*n_sample*n_sample);
    // check the first data row's values: columns are pos0,pos1, then the vis vars in namespace order
    std::ifstream f(out);
    std::string header, first;
    std::getline(f, header);
    std::getline(f, first);
    // parse comma-separated doubles
    std::vector<double> vals;
    std::stringstream ss(first);
    std::string tok;
    while (std::getline(ss, tok, ',')) vals.push_back(std::stod(tok));
    // header should contain the position and variable names
    REQUIRE(header.find("pressure") != std::string::npos);
    REQUIRE(header.find("velocity0") != std::string::npos);
    // find the pressure column from the header
    std::vector<std::string> cols;
    std::stringstream hs(header);
    while (std::getline(hs, tok, ',')) cols.push_back(tok);
    auto col_index = [&](std::string cname) {
      return int(std::find(cols.begin(), cols.end(), cname) - cols.begin());
    };
    double expected_pressure = 0.4*(energy - 0.5*(momentum0*momentum0 + momentum1*momentum1)/density);
    CHECK(vals[col_index("rho")] == Catch::Approx(density));
    CHECK(vals[col_index("velocity0")] == Catch::Approx(momentum0/density));
    CHECK(vals[col_index("velocity1")] == Catch::Approx(momentum1/density));
    CHECK(vals[col_index("pressure")] == Catch::Approx(expected_pressure));
  }
  hexed::world_barrier();
}
#endif
