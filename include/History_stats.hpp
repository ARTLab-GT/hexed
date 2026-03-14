#ifndef HEXED_HISTORY_STATS_HPP_
#define HEXED_HISTORY_STATS_HPP_

#include "math.hpp"

namespace hexed {

/*! \brief Computes statistics about the convergence history of some variable.
 */
class History_stats {
  public:
  //! \param iteration_fraction What fraction of the iterations should be included in the curve fit
  //! \param max_n_sample Maximum number of samples to store. Memory and CPU time are O(`max_n_sample`).
  History_stats(double iteration_fraction, Int max_n_sample = 100);
  //! \brief Adds a new sample point and updates the curve fit to include it.
  //! \details `iter` must be nonnegative
  //! and strictly greater than the `iter` value passed to the last `add_sample` call.
  void add_sample(Int iter, double value);
  //! \brief Retrieves the `iteration_fraction` argument passed to the \ref History_stats "constructor".
  double iteration_fraction() const {return _iter_frac;}
  //! \brief The number of sample points currently stored
  inline Int n_sample() const {return _sz;}
  //! \brief The value of `iter` passed to the last `add_sample()` call
  inline Int last_iter() const {return _last_iter;}
  //! \brief The `value` passed to the last `add_sample()` call
  inline double last_value() const {return _sz ? _rhs((_start + _sz - 1)%_max_n_sample) : std::nan("");}
  //! \brief The value of the curve fit at the last iteration (`last_iter()`).
  inline double smoothed() const {return _smoothed;}
  //! \brief The derivative of the curve fit with respect to iteration count at the last iteration (`last_iter()`)
  inline double trend() const {return _trend;}
  //! \brief The second derivative of the curve fit with respect to iteration count
  //! at the last iteration (`last_iter()`)
  inline double curvature() const {return _curve;}
  void reset(); //!< \brief Clears the sample history.

  private:
  double _iter_frac;
  Int _max_n_sample;
  double _smoothed;
  double _trend;
  double _curve;
  Int _last_iter;
  Mat<dyn, dyn> _lhs;
  Mat<> _rhs;
  Int _min_samples; // minimum number of samples required for conclusive min/max
  Int _start; // index of the oldest sample
  Int _sz; // current number of samples stored
  double _add_threshold; // the next sample stored will be the first one whose iteration exceeds this value
};

}
#endif
