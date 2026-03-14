#ifndef HEXED_STOPWATCH_HPP_
#define HEXED_STOPWATCH_HPP_

#include <chrono>
#include <ctime>
#include "utils.hpp"

namespace hexed {

/*! \brief A class for conveniently measuring execution time.
 * \details Measures wall clock time.
 * Can be started and stopped multiple times.
 */
class Stopwatch {
  double _cpu_time;
  double _wall_time;
  bool _running;
  bool _include_wall;
  std::chrono::steady_clock::time_point _wall_start;
  std::clock_t _cpu_start;

  public:
  //! \brief RAII-style operation of a stopwatch
  class Operator {
    Stopwatch& sw;
    public:
    Operator(Stopwatch& stopwatch) : sw{stopwatch} {sw.start();} //!< starts the stopwatch
    ~Operator() {sw.pause();} //!< stops the stopwatch
  };

  Stopwatch(bool include_wall_time = true);
  bool has_wall_time() const; //!< \brief Whether this `Stopwatch` measures the wall clock time.
  //! \brief Starts measuring time.
  //! \details Throws an exception if already running.
  void start();
  //! \brief pauses measurement and updates `time()`
  //! \details Throws an exception if not running.
  void pause();
  void reset(); //!< \brief resets `time()` to zero
  bool running() const; //!< \brief `false` if the stopwatch has been `stop`ped since the last time it was `start`ed
  /*! \brief Wall-clock time currently on the stopwatch.
   * \details Specifically, the total elapsed time between `start()`s and `stop()`s since the last `reset()`,
   * plus time since last `start()` if `running()`.
   * If the `Stopwatch` was constructed with `include_wall_time = false`, `time()` will return 0.
   */
  double time() const;
  //! \brief CPU time currently on the stopwatch.
  //! \details Specifically, this is the time measured with `std::clock()` (and __not__ divided by `CLOCKS_PER_SEC`).
  //! On Linux systems, this should be the number of clock cycles, and it will be summed for all threads.
  double cpu_time() const;
  //! \brief Adds `time()` and `cpu_time()` and throws if either argument is running.
  Stopwatch operator+(Stopwatch other) const;
  Stopwatch& operator+=(Stopwatch other);
};

}
#endif
