#ifndef HEXED_DYNAMIC_WINDOW_HPP_
#define HEXED_DYNAMIC_WINDOW_HPP_

#include <set>
#include "utils.hpp"
#include "Mpi.hpp"

namespace hexed {

class Dynamic_window {
  public:
  class Segment {
    public:
    Segment(Dynamic_window&);
    Segment(const Segment&) = delete;
    Segment(Segment&&) = delete; //!< \brief This could be implemented, but hasn't been needed yet.
    Segment& operator=(const Segment&) = delete;
    Segment& operator=(Segment&&) = delete; //!< \brief This could be implemented, but hasn't been needed yet.
    virtual ~Segment();
    std::byte* data();
    Mpi_ptr mpi_address();
    Dynamic_window& window();
    private:
    Dynamic_window& _window;
    std::byte* _data;
    Int _block;
  };

  Dynamic_window(Int segment_size, Int initial_blocks, int growth_factor);
  Dynamic_window(const Dynamic_window&) = delete;
  Dynamic_window(Dynamic_window&&) = delete; //!< \brief This could be implemented, but hasn't been needed yet.
  Dynamic_window& operator=(const Dynamic_window&) = delete;
  Dynamic_window& operator=(Dynamic_window&&) = delete; //!< \brief This could be implemented, but hasn't been needed yet.
  virtual ~Dynamic_window();
  inline Segment alloc_segment() {return Segment(*this);}
  inline Int n_gaps() const {return _gaps.size();}
  Int capacity() const;
  inline Int segment_size() const {return _seg_sz;}
  static void lock(int rank, bool exclusive);
  static void unlock(int rank);

  private:
  void _allocate();
  void _free();
  Int _seg_sz;
  Int _curr_sz;
  int _growth;
  Int _pos;
  std::vector<std::byte*> _data;
  std::set<std::pair<Int, Int>> _gaps;
};


}
#endif
