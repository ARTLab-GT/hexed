#include <hexed/Deformed_element.hpp>
#include <hexed/math.hpp>
#include <hexed/Tree.hpp>

namespace hexed {

Deformed_element::Deformed_element(Storage_params params, Tree& t, int aniso_r_level)
: Element(params, t, true, aniso_r_level, true)
{}

}
