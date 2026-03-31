#include <fstream>
#include <hexed/read_csv.hpp>

namespace hexed {

Array<double> read_csv(std::string file_name) {
  // use a vector for accumulating the data as i suspect it may handle reallocation more efficiently
  std::vector<double> data;
  std::ifstream file(file_name);
  HEXED_ASSERT(file.good(), str_cat("Failed to open file `", file_name, "`."))
  std::string line;
  std::getline(file, line);
  Int cols = std::count(line.begin(), line.end(), ',') + 1;
  HEXED_ASSERT(cols > 0, str_cat("Nonpositive number of columns in `", file_name, "`."))
  Int rows = 0;
  bool header = false;
  while (true) {
    auto is_space = [](char c)->bool{return std::isspace(c);};
    if (!std::all_of(line.begin(), line.end(), is_space)) {
      auto begin = line.begin();
      for (int i_col = 0; i_col < cols; ++i_col) {
        auto end = std::find(begin, line.end(), ',');
        HEXED_ASSERT(begin < end, str_cat("Row ", rows, " doesn't have enough columns in `", file_name, "`."))
        std::string entry(begin, end);
        std::size_t pos;
        try {
          data.push_back(std::stod(entry, &pos));
          HEXED_ASSERT(std::all_of(begin + pos, end, [](char c)->bool{return std::isspace(c);}), "")
        } catch (...) {
          if (rows == 0) {
            header = true;
          } else {
            HEXED_THROW(str_cat("Could not convert `", entry, "` to floating-point number in `", file_name, "`."))
          }
        }
        begin = end + 1;
      }
      HEXED_ASSERT(std::all_of(begin, line.end(), is_space),
                   str_cat("Row ", rows, " has too many columns in `", file_name, "`."))
      ++rows;
    }
    if (file.eof()) break;
    std::getline(file, line);
  }
  return Array<double>({rows - header, cols}, data.data()).copy();
}

}
