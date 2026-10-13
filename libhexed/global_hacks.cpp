#include <hexed/global_hacks.hpp>
#ifdef HEXED_USE_GLOBAL_HACKS

namespace hexed::global_hacks {

std::map<std::string, int> debug_message;
Stopwatch_tree stopwatch("task");
std::vector<double> numbers(3, 0.0);

}
#endif
