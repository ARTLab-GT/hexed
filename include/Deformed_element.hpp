#ifndef HEXED_DEFORMED_ELEMENT_HPP_
#define HEXED_DEFORMED_ELEMENT_HPP_

#include "Element.hpp"

namespace hexed {

/*! \brief Represents an Element which is not a perfect axis-aligned square/cube.
 * \note Jacobian matrix is nontrivial.
 */
class Deformed_element : public Element {
  public:
  Deformed_element(Storage_params, Tree&, int aniso_ref_level = 0);
};

}
#endif
