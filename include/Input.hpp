#ifndef HEXED_INPUT_HPP_
#define HEXED_INPUT_HPP_

#include "Interpreter.hpp"
#include "Solver.hpp"

namespace hexed {

//! \brief Translates input parameters into C++ objects.
//! \details Doesn't create Heisenberg variables or run iterations.
class Input {
  public:
  Input();
  //! \brief Make a sub-namespace for all new user-created variables.
  void subspace();
  void create_solver();
  Turbulence_model turb();
  Solver& solver();
  Transport_model transport_model(std::string name);
  void synch_variables();
  std::string iteration_suffix();
  void visualize(std::string suffix);
  std::shared_ptr<Flow_bc> make_bc(std::string name);
  std::vector<std::shared_ptr<Flow_bc>> make_extremal_bcs();
  void update();
  void write_performance();
  inline Stopwatch_tree& stopwatch() {return _stopwatch;}

  Interpreter inter;

  private:
  std::unique_ptr<Solver> _solver;
  Stopwatch_tree _stopwatch;
};

enum class Mpi_orders {balance, synch, visualize, compute_residuals, update, proceed};

}
#endif
