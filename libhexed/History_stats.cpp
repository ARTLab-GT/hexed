#include <hexed/History_stats.hpp>

namespace hexed {

History_stats::History_stats(double iter_frac, Int max_n_sample)
: _iter_frac{iter_frac}
, _max_n_sample{max_n_sample}
, _lhs(_max_n_sample, 3)
, _rhs(_max_n_sample)
{
  reset();
}

void History_stats::add_sample(Int iter, double value) {
  HEXED_ASSERT(iter >= 0, "Iteration values must be nonnegative.")
  HEXED_ASSERT(iter > _last_iter, "Iteration values must be increasing.")
  if ((_sz && iter < _add_threshold) || !std::isfinite(value)) return;
  // everything below will happen only if `iteration` is large enough to merit adding a sample
  Int add_iter = (_start + _sz)%_max_n_sample; // index at which to add the newest sample
  // add sample
  _last_iter = iter;
  _lhs(add_iter, all) << .5*iter*iter, double(iter), 1.;
  _rhs(add_iter) = value;
  ++_sz;
  // if the number of samples has exceeded the desired window size, forget the oldest one
  while ((_sz > 0) && (_sz > _max_n_sample - 2 || _lhs(_start, 1) < iter*(1 - _iter_frac))) {
    // since the system is overconstrained, we can forget rows by simply setting both sides to 0
    _lhs(_start, all).setZero();
    _rhs(_start) = 0.;
    _start = (_start + 1)%_max_n_sample;
    --_sz;
  }
  // adjust the threshold for adding the next sample in a way that will keep it representing
  // roughly the last `_iter_frac` fraction of the iteraions
  _add_threshold = std::max(iter + .5, _add_threshold*(1. + _iter_frac/_max_n_sample));
  // recompute curve fit
  Mat<3> soln = _lhs.colPivHouseholderQr().solve(_rhs);
  _smoothed = .5*soln(0)*iter*iter + soln(1)*iter + soln(2);
  _trend = soln(0)*iter + soln(1);
  _curve = soln(0);
}

void History_stats::reset() {
  _start = 0;
  _sz = 0;
  _add_threshold = 1.;
  _smoothed = std::nan("");
  _trend = std::nan("");
  _curve = std::nan("");
  _last_iter = -1;
  _lhs.setZero();
  _rhs.setZero();
}

}
