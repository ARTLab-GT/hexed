#ifndef HEXED_READ_CSV_HPP_
#define HEXED_READ_CSV_HPP_

#include "math.hpp"
#include "Array.hpp"

namespace hexed {

/*! \brief Reads a CSV file to an `Array`.
 * \details Reads a table of data from an ASCII file in Comma Separated Value format.
 * Every row must have the same number of columns.
 * The file may optionally contain a single header line with a label for each column, which will be ignored.
 * After that, each entry must contain exactly one floating-point literal,
 * preceded and/or followed by zero or more spaces and/or tabs, and nothing else.
 * The first line will be interpreted as a header
 * iff it has at least one entry that is not a valid floating-point literal.
 * Thus trailing commas are not allowed, as this would be construed as an empty column.
 * File extension does not matter.
 * Blank lines are ignored.
 * Files that contain only a header will have 0 rows.
 * Files that contain no characters other than whitespace will result in an `Array` with 0 rows and 1 column.
 */
Array<double> read_csv(std::string file_name);

}
#endif
