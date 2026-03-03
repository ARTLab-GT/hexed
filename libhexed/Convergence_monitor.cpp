#include <hexed/Convergence_monitor.hpp>

namespace hexed {

Convergence_monitor::Convergence_monitor(double iter_frac)
: _value(iter_frac)
, _noise(iter_frac)
{}

void Convergence_monitor::add_sample(Int iter, double value) {
  _value.add_sample(iter, value);
  _noise.add_sample(iter, 2*std::abs(value - _value.smoothed()));
}

bool Convergence_monitor::converged(math::Tolerance trend_tol, math::Tolerance curvature_tol,
                                    math::Tolerance noise_tol) const {
  double iter_factor = iteration_fraction()*last_iter();
  bool trend_conv = std::abs(trend()*iter_factor) < trend_tol.rel*std::abs(smoothed()) + trend_tol.abs;
  bool curv_conv = std::abs(curvature()*iter_factor*iter_factor)
                   < curvature_tol.rel*std::abs(smoothed()) + curvature_tol.abs;
  bool noise_conv = noise() < noise_tol.rel*std::abs(smoothed()) + noise_tol.abs;
  bool noise_trend_conv = std::abs(noise_trend()*iter_factor) < trend_tol.rel*noise();
  bool noise_curv_conv = std::abs(noise_curvature()*iter_factor*iter_factor) < curvature_tol.rel*noise();
  return trend_conv && curv_conv && (noise_conv || (noise_trend_conv && noise_curv_conv));
}

void Convergence_monitor::reset() {
  _value.reset();
  _noise.reset();
}

}
