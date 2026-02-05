#ifndef HEXED_SUPPORTING_PROCESS_HPP_
#define HEXED_SUPPORTING_PROCESS_HPP_

#include "Input.hpp"

namespace hexed {

class Supporting_process {
  public:
  Supporting_process();
  private:
  void _synch_variables();
  Input _input;
};

}
#endif
