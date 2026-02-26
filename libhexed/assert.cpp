#include <hexed/assert.hpp>
#include <hexed/utils.hpp>

namespace hexed::assert {

std::string process_info() {
  return HEXED_USE_MPI ? str_cat("\n  Process ", world_rank(), " of ", world_size(), "\n") : "";
}

}
