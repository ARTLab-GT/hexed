#ifndef HEXED_REMOTE_FACE_HPP_
#define HEXED_REMOTE_FACE_HPP_

#include <functional>
#include "config.hpp"
#include "Face.hpp"

namespace hexed {

class Remote_face : public Mortal {
  public:
  Remote_face(int rank, Storage_params, bool is_deformed, Int i_elem, int i_face);
  Remote_face(int rank, Face&);
  int rank() const;
  Int element_index() const;
  Int total_index();
  Face& face();
  int mask() const;
  double nominal_area() const;
  #if HEXED_USE_MPI
  void transfer(bool direction, std::function<Array<double>(Face&)>);
  #endif

  private:
  int _rank;
  Int _i_elem;
  bool _is_assoc;
  int _mask;
  double _area;
  std::unique_ptr<Face> _associated;
  Reciprocal_ptr<Remote_face, Face> _connected;
};

}
#endif
