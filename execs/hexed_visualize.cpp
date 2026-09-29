#include <filesystem>
#include <string>
#include <vector>
#include <algorithm>

#include <hexed/config.hpp>
#include <hexed/Input.hpp>
#include <hexed/Checkpoint_vis.hpp>
#include <hexed/Mpi.hpp>
#include <hexed/assert.hpp>
#include <hexed/hdf5_utils.hpp>
#include <hexed/Printer.hpp>

namespace {

// The suffix appended to a checkpoint prefix to form the tree file written by simulation rank 0.
const std::string tree_suffix = ".rank0.tree.h5";

// Splits a checkpoint prefix (e.g. "dir/iter0000040000") into its directory part (with trailing
// separator, e.g. "dir/") and its base name (e.g. "iter0000040000").
void split_prefix(const std::string& prefix, std::string& dir, std::string& base) {
  std::filesystem::path p(prefix);
  base = p.filename().string();
  std::string parent = p.parent_path().string();
  dir = parent.empty() ? "" : parent + "/";
}

// Finds the base names of all checkpoints in `directory` (non-recursive), sorted for reproducibility.
// A checkpoint is identified by the presence of its "<base>.rank0.tree.h5" file.
std::vector<std::string> find_checkpoints(const std::string& directory) {
  std::vector<std::string> bases;
  for (const auto& entry : std::filesystem::directory_iterator(directory)) {
    if (!entry.is_regular_file() && !entry.is_symlink()) continue;
    std::string fname = entry.path().filename().string();
    if (fname.size() > tree_suffix.size()
        && fname.compare(fname.size() - tree_suffix.size(), tree_suffix.size(), tree_suffix) == 0) {
      bases.push_back(fname.substr(0, fname.size() - tree_suffix.size()));
    }
  }
  std::sort(bases.begin(), bases.end());
  return bases;
}

// Visualizes a single checkpoint given its directory and base name.
void visualize_one(hexed::Input& input, const std::string& dir, const std::string& base) {
  if (hexed::world_rank() == 0) hexed::printers::info(hexed::str_cat("Visualizing checkpoint `", dir, base, "`...\n"));
  // `Checkpoint_vis::visualize` reads `working_dir` from the namespace and writes files named
  // "field<base>" into it, so point `working_dir` at this checkpoint's directory.
  input.inter.variables->assign<std::string>("working_dir", dir);
  hexed::Checkpoint_vis vis(dir + base, input.inter.variables);
  vis.visualize(base);
}

}

int main(int argc, char* argv[]) {
  hexed::Mpi mpi(argc, argv);
  H5Eset_auto2(H5E_DEFAULT, hexed::hdf5_utils::error_handler, nullptr);
  #if HEXED_THREADED
  omp_set_num_threads(std::min(omp_get_max_threads(), hexed::config::n_threads));
  #endif
  HEXED_ASSERT(argc == 2, "`hexed_visualize` accepts exactly one argument (a checkpoint prefix or a directory).",
               hexed::assert::User_error);
  std::string arg = argv[1];

  // Load the standard visualization parameters (`vis_field_vars`, `vis_vtkhdf`, etc.) the same way a
  // simulation would, so the output matches what the simulation would have produced.
  hexed::Input input;
  input.subspace();

  if (std::filesystem::is_directory(arg)) {
    std::string dir = arg;
    if (dir.back() != '/') dir += "/";
    std::vector<std::string> bases = find_checkpoints(dir);
    HEXED_ASSERT(!bases.empty(), hexed::str_cat("No checkpoints found in directory `", dir, "`."),
                 hexed::assert::User_error);
    for (const std::string& base : bases) visualize_one(input, dir, base);
  } else {
    // treat the argument as a checkpoint file prefix
    HEXED_ASSERT(std::filesystem::exists(arg + tree_suffix),
                 hexed::str_cat("`", arg, "` is neither a directory nor a checkpoint prefix (expected `",
                                arg, tree_suffix, "`)."),
                 hexed::assert::User_error);
    std::string dir, base;
    split_prefix(arg, dir, base);
    visualize_one(input, dir, base);
  }
  if (hexed::world_rank() == 0) hexed::printers::info("done\n");
  return 0;
}
