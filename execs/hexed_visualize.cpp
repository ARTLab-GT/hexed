#include <filesystem>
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

// Resolves a checkpoint's rank-0 tree file to its physical file, then returns the target's base prefix.
// Thus an input alias such as `latest` produces output named for the underlying `iterNNN` checkpoint.
std::string output_base(const std::string& dir, const std::string& input_base) {
  std::filesystem::path tree_path = dir + input_base + tree_suffix;
  std::filesystem::path resolved = std::filesystem::canonical(tree_path);
  std::string fname = resolved.filename().string();
  HEXED_ASSERT(fname.size() > tree_suffix.size()
               && fname.compare(fname.size() - tree_suffix.size(), tree_suffix.size(), tree_suffix) == 0,
               hexed::str_cat("Checkpoint tree file `", resolved.string(), "` has an invalid name."),
               hexed::assert::User_error);
  return fname.substr(0, fname.size() - tree_suffix.size());
}

// Finds the base names of all checkpoints in `directory` (non-recursive), sorted for reproducibility.
// A checkpoint is identified by the presence of its "<base>.rank0.tree.h5" file.
std::vector<std::string> find_checkpoints(const std::string& directory) {
  std::vector<std::string> bases;
  for (const auto& entry : std::filesystem::directory_iterator(directory)) {
    if (entry.is_symlink() || !entry.is_regular_file()) continue;
    std::string fname = entry.path().filename().string();
    if (fname.size() > tree_suffix.size()
        && fname.compare(fname.size() - tree_suffix.size(), tree_suffix.size(), tree_suffix) == 0) {
      bases.push_back(fname.substr(0, fname.size() - tree_suffix.size()));
    }
  }
  std::sort(bases.begin(), bases.end());
  return bases;
}

// Visualizes a single checkpoint given its directory and input base name.
void visualize_one(hexed::Input& input, const std::string& dir, const std::string& input_base,
                   const std::string& load_after) {
  std::string vis_base = output_base(dir, input_base);
  if (hexed::world_rank() == 0) {
    hexed::printers::info(hexed::str_cat("Visualizing checkpoint `", dir, input_base, "` as `", vis_base, "`...\n"));
  }
  input.subspace();
  // Load the status file if available. If it is not, try to load whatever the latest status file is.
  std::string status_file = dir + input_base + ".status.hil";
  std::string latest_status_file = dir + "latest.status.hil";
  if (std::filesystem::exists(status_file)) {
    input.inter.exec("$read {" + status_file + "}");
  } else if (std::filesystem::exists(latest_status_file)) {
    input.inter.exec("$read {" + latest_status_file + "}");
  } else {
    HEXED_THROW(hexed::str_cat("No status file. Neither `", status_file, "` nor `", latest_status_file, "` exists."),
                hexed::assert::User_error)
  }
  if (!load_after.empty()) input.inter.exec("$read {" + load_after + "}");
  // `Checkpoint_vis::visualize` reads `working_dir` from the namespace and writes files named
  // "field<vis_base>" into it, so point `working_dir` at this checkpoint's directory.
  input.inter.variables->assign<std::string>("working_dir", dir);
  hexed::Checkpoint_vis vis(dir + input_base, input.inter.variables);
  vis.visualize(vis_base);
}

}

int main(int argc, char* argv[]) {
  hexed::Mpi mpi(argc, argv);
  H5Eset_auto2(H5E_DEFAULT, hexed::hdf5_utils::error_handler, nullptr);
  #if HEXED_THREADED
  omp_set_num_threads(std::min(omp_get_max_threads(), hexed::config::n_threads));
  #endif
  HEXED_ASSERT(argc == 2 || argc == 3,
               "`hexed_visualize` accepts a checkpoint prefix or directory and optional `--load_after=FILE.hil`.",
               hexed::assert::User_error);
  std::string arg;
  std::string load_after;
  const std::string load_after_prefix = "--load_after=";
  for (int i_arg = 1; i_arg < argc; ++i_arg) {
    std::string value = argv[i_arg];
    if (value.starts_with(load_after_prefix)) {
      HEXED_ASSERT(load_after.empty(), "`--load_after` may only be specified once.", hexed::assert::User_error);
      load_after = value.substr(load_after_prefix.size());
      HEXED_ASSERT(!load_after.empty(), "`--load_after` requires a HIL file name.", hexed::assert::User_error);
    } else {
      HEXED_ASSERT(arg.empty(), "Specify exactly one checkpoint prefix or directory.", hexed::assert::User_error);
      arg = value;
    }
  }
  HEXED_ASSERT(!arg.empty(), "Specify a checkpoint prefix or directory.", hexed::assert::User_error);
  if (!load_after.empty()) {
    HEXED_ASSERT(std::filesystem::exists(load_after),
                 hexed::str_cat("Load-after script `", load_after, "` not found."), hexed::assert::User_error);
  }

  try {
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
      for (const std::string& base : bases) visualize_one(input, dir, base, load_after);
    } else {
      // treat the argument as a checkpoint file prefix
      HEXED_ASSERT(std::filesystem::exists(arg + tree_suffix),
                   hexed::str_cat("`", arg, "` is neither a directory nor a checkpoint prefix (expected `",
                                  arg, tree_suffix, "`)."),
                   hexed::assert::User_error);
      std::string dir, base;
      split_prefix(arg, dir, base);
      visualize_one(input, dir, base, load_after);
    }
    if (hexed::world_rank() == 0) hexed::printers::info("done\n");
  } catch (const std::exception& e) {
    hexed::printers::error(hexed::str_cat("hexed_visualize failed on rank ", hexed::world_rank(), ": ", e.what(), "\n"));
    #if HEXED_USE_MPI
    MPI_Abort(MPI_COMM_WORLD, 1);
    #endif
    return 1;
  }
  return 0;
}
