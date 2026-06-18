#include <hexed/Dynamic_window.hpp>

namespace hexed {

Dynamic_window::Segment::Segment(Dynamic_window& win)
: _window{win}
{
  if (win._gaps.empty()) {
    if (win._pos >= win._curr_sz) {
      win._curr_sz *= win._growth;
      win._allocate();
      win._pos = 0;
    }
    _data = win._data.back() + win._pos;
    win._pos += win._seg_sz;
    _block = win._data.size() - 1;
  } else {
    auto pair = win._gaps.extract(win._gaps.begin()).value();
    _block = pair.first;
    _data = win._data[_block] + pair.second;
  }
}

Dynamic_window::Segment::~Segment() {
  _window._gaps.insert({_block, _data - _window._data[_block]});
  while (_window._gaps.count(std::make_pair<Int, Int>(_window._data.size() - 1, _window._pos - _window._seg_sz))) {
    _window._pos -= _window._seg_sz;
    _window._gaps.erase(--_window._gaps.end());
    if (_window._pos <= 0) _window._free();
  }
}

std::byte* Dynamic_window::Segment::data() {return _data;}

Mpi_ptr Dynamic_window::Segment::mpi_address() {
  return get_mpi_address(_data);
}

Dynamic_window& Dynamic_window::Segment::window() {return _window;}

Dynamic_window::Dynamic_window(Int segment_size, Int initial_blocks, int growth_factor)
: _seg_sz{segment_size}
, _curr_sz{segment_size*initial_blocks}
, _growth{growth_factor}
, _pos{0}
{
  _allocate();
}

Dynamic_window::~Dynamic_window() {
  while (!_data.empty()) _free();
}

Int Dynamic_window::capacity() const {
  Int c = 0;
  Int sz = _curr_sz;
  for (Int i = 0; i < Int(_data.size()); ++i) {
    c += sz;
    sz /= _growth;
  }
  return c;
}

void Dynamic_window::lock(int rank, bool exclusive) {
  #if HEXED_USE_MPI
  MPI_Win_lock(exclusive ? MPI_LOCK_EXCLUSIVE : MPI_LOCK_SHARED, rank, 0, Mpi::dynamic_window());
  #endif
}

void Dynamic_window::unlock(int rank) {
  #if HEXED_USE_MPI
  MPI_Win_unlock(rank, Mpi::dynamic_window());
  #endif
}

void Dynamic_window::_allocate() {
  std::byte* d;
  #if HEXED_USE_MPI
  HEXED_ASSERT(MPI_Alloc_mem(_curr_sz, MPI_INFO_NULL, &d) == MPI_SUCCESS, "MPI allocation failed.")
  MPI_Win_attach(Mpi::dynamic_window(), d, _curr_sz);
  #else
  d = new std::byte [_curr_sz];
  #endif
  _data.push_back(d);
}

void Dynamic_window::_free() {
  #if HEXED_USE_MPI
  MPI_Win_detach(Mpi::dynamic_window(), _data.back());
  MPI_Free_mem(_data.back());
  #else
  delete [] _data.back();
  #endif
  _data.pop_back();
  _curr_sz /= _growth;
  _pos = _curr_sz;
}

}
