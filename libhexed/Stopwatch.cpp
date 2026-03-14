#include <assert.hpp>
#include <Stopwatch.hpp>

namespace hexed {

Stopwatch::Stopwatch(bool wall)
: _cpu_time{0.}
, _wall_time{0.}
, _running{false}
, _include_wall{wall}
{}

bool Stopwatch::has_wall_time() const {
  return _include_wall;
}

void Stopwatch::start() {
  HEXED_ASSERT(!_running, "attempt to start an already running `Stopwatch`")
  _running = true;
  if (_include_wall) {
    _wall_start = std::chrono::steady_clock::now();
  }
  _cpu_start = std::clock();
}

void Stopwatch::pause() {
  HEXED_ASSERT(_running, "attempt to pause a `Stopwatch` which is not running")
  if (_include_wall) {
    auto time_stopped = std::chrono::steady_clock::now();
    _wall_time += std::chrono::duration_cast<std::chrono::nanoseconds>(time_stopped - _wall_start).count()/1e9;
  }
  _cpu_time += std::clock() - _cpu_start;
  _running = false;
}

void Stopwatch::reset() {
  _wall_time = 0.;
  _cpu_time = 0.;
}

bool Stopwatch::running() const {
  return _running;
}

double Stopwatch::time() const {
  double result = _wall_time;
  if (_include_wall && _running) {
    auto now = std::chrono::steady_clock::now();
    result += std::chrono::duration_cast<std::chrono::nanoseconds>(now - _wall_start).count()/1e9;
  }
  return result;
}

double Stopwatch::cpu_time() const {
  double result = _cpu_time;
  if (_running) result += std::clock() - _cpu_start;
  return result;
}

Stopwatch Stopwatch::operator+(Stopwatch other) const {
  HEXED_ASSERT(!running() && !other.running(), "can'_wall_time add `Stopwatch`s while running")
  Stopwatch sw;
  sw._wall_time = _wall_time + other._wall_time;
  sw._cpu_time = _cpu_time + other._cpu_time;
  return sw;
}

Stopwatch& Stopwatch::operator+=(Stopwatch other) {
  HEXED_ASSERT(!running() && !other.running(), "can'_wall_time add `Stopwatch`s while running")
  #pragma omp atomic update
  _wall_time += other._wall_time;
  #pragma omp atomic update
  _cpu_time = _cpu_time + other._cpu_time;
  return *this;
}

};
