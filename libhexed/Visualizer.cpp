#include <Visualizer.hpp>
#include <Xdmf_wrapper.hpp>
#include <Tecplot_file.hpp>
#include <Csv.hpp>
#include <Vtkhdf.hpp>
#include "config.hpp"

namespace hexed {

const std::string Visualizer::default_format = "vtkhdf";

std::unique_ptr<Visualizer> Visualizer::create(std::string format, int n_dim_geom, int n_dim_topo,
                                               std::string file_name, std::vector<std::string> variable_names,
                                               double time, elem_type elem_t, bool parallel,
                                               Int n_block, int row_size,
                                               Int n_unstruct_vert, Int n_unstruct_elem) {
  std::unique_ptr<Visualizer> visualizer;
  if (format == "default") format = default_format;
  if (format == "xdmf") {
    #if HEXED_USE_XDMF
    visualizer.reset(new Xdmf_wrapper(n_dim_geom, n_dim_topo, file_name, variable_names, time, elem_t));
    #else
    HEXED_ASSERT(false, "`format = xdmf` requires `USE_XDMF ON`");
    #endif
  } else if (format == "tecplot") {
    #if HEXED_USE_TECPLOT
    visualizer.reset(new Tecplot_file(file_name, n_dim_geom, n_dim_topo, variable_names, time));
    #else
    HEXED_ASSERT(false, "`format = tecplot` requires `USE_TECPLOT ON`");
    #endif
  } else if (format == "csv") {
    std::vector<std::string> all_names;
    for (int i_dim = 0; i_dim < n_dim_geom; ++i_dim) all_names.push_back("pos" + std::to_string(i_dim));
    all_names.insert(all_names.end(), variable_names.begin(), variable_names.end());
    visualizer.reset(new Csv(file_name, all_names));
  } else if (format == "vtkhdf") {
    visualizer.reset(new Vtkhdf(n_dim_geom, n_dim_topo, file_name, variable_names, time, elem_t, parallel,
                                n_block, row_size, n_unstruct_vert, n_unstruct_elem));
  } else HEXED_ASSERT(false, format_str(1000, "visualization format `%s` not recognized", format.c_str()));
  return visualizer;
}

}
