#ifndef HEXED_REMOTE_FACE_HPP_
#define HEXED_REMOTE_FACE_HPP_

#include <functional>
#include "config.hpp"
#include "Face.hpp"

namespace hexed {

class Remote_face : public Mortal {
  public:
  Remote_face(int rank, Storage_params, Int i_elem, int i_face);
  Remote_face(int rank, Face&);
  int rank() const;
  Int element_index() const;
  Int total_index();
  Int displacement() const;
  Face& face();
  bool is_associated() const;
  int mask() const;
  double nominal_area() const;
  void transfer(bool direction, Int start, Int stop);

  private:
  int _rank;
  Int _i_elem;
  Int _displacement;
  bool _is_assoc;
  int _mask;
  double _area;
  std::unique_ptr<Face> _associated;
  Reciprocal_ptr<Remote_face, Face> _connected;
};

}
#endif
