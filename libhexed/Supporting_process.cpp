#include <hexed/config.hpp>
#if HEXED_USE_MPI
#include <mpi.h>
#endif
#include <hexed/Supporting_process.hpp>
#include <hexed/utils.hpp>
#include <hexed/Printer.hpp>

namespace hexed {

Supporting_process::Supporting_process() {
  _inter.exec("$read {hexed.hil}");
  _synch_variables();
}

std::vector<std::string> parse(std::vector<char> raw) {
  std::vector<std::string> strs;
  char* c = raw.data();
  while (c < raw.data() + raw.size()) {
    strs.emplace_back(c);
    c += strs.back().size() + 1;
  }
  return strs;
}

template <typename T>
void assign(Namespace& space, std::vector<std::string> names, std::vector<T> values) {
  for (int i = 0; i < int(names.size()); ++i) {
    space.assign(names[i], values[i]);
  }
}

void Supporting_process::_synch_variables() {
  #if HEXED_USE_MPI
  std::vector<int> counts(7);
  MPI_Bcast(counts.data(), 7, MPI_INT, 0, MPI_COMM_WORLD);
  std::vector<int> ints(counts[0]);
  std::vector<double> doubles(counts[1]);
  std::vector<char> strings(counts[2]);
  std::vector<char> int_names(counts[3]);
  std::vector<char> double_names(counts[4]);
  std::vector<char> string_names(counts[5]);
  MPI_Bcast(ints.data(), counts[0], MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(doubles.data(), counts[1], MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(strings.data(), counts[2], MPI_CHAR, 0, MPI_COMM_WORLD);
  MPI_Bcast(int_names.data(), counts[3], MPI_CHAR, 0, MPI_COMM_WORLD);
  MPI_Bcast(double_names.data(), counts[4], MPI_CHAR, 0, MPI_COMM_WORLD);
  MPI_Bcast(string_names.data(), counts[5], MPI_CHAR, 0, MPI_COMM_WORLD);
  assign(*_inter.variables, parse(int_names), ints);
  assign(*_inter.variables, parse(double_names), doubles);
  assign(*_inter.variables, parse(string_names), parse(strings));
  #endif
}

}
