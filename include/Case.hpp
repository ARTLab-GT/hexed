#ifndef HEXED_CASE_HPP_
#define HEXED_CASE_HPP_

#include <fstream>
#include "Solver.hpp"
#include "Input.hpp"
#include "History_stats.hpp"
#include "Convergence_monitor.hpp"

namespace hexed {

//! \todo This is clearly an iceberg class.
class Case {
  public:
  Case(std::string input_script); //! \brief Constructor for the root process.
  Case(); //! \brief Constructor for non-root processes.
  Case(const Case&) = delete;
  ~Case();

  private:
  Solver& _solver();
  int _vari(std::string name);
  double _vard(std::string name);
  std::string _vars(std::string name);
  Mat<> _get_vector(std::string name, int size);
  void _set_vector(std::string name, Mat<>);
  std::shared_ptr<Flow_bc> _make_bc(std::string name);
  std::vector<std::shared_ptr<Flow_bc>> _make_extremal_bcs();
  std::shared_ptr<Surface_geom> _make_geom(); // empty `shared_ptr` if no geometry
  std::string _input_data_file();
  std::string _assignment(std::string var_name);
  std::function<bool(Element&, int)> _ref_crit(std::string name);
  void _update_monitors();
  void _cheap_barrier();
  void _send_orders(std::string);
  void _exec_orders();
  void _create_heisenbergs();
  template <typename T>
  void _create_heisenberg(std::string name, bool parallel, std::function<T()> action) {
    _input.inter.variables->create(name, new Namespace::Heisenberg<T>([this, name, parallel, action]() {
      if (parallel) {
        if (_can_send_orders && world_rank() == 0) _send_orders(name);
      } else {
        HEXED_ASSERT(world_rank() == 0, "Serial Heisenberg variable `" + name + "` evaluated on a non-root process.")
      }
      bool old_cso = _can_send_orders;
      _can_send_orders = false;
      T result = action();
      _can_send_orders = old_cso;
      return result;
    }));
  }
  void _handle_exception(const assert::Exception&);

  Input _input;
  std::unique_ptr<std::ofstream> _output_file; // anything printed to cout will also be printed here
  std::unique_ptr<std::ofstream> _log_file; // used to log information that will not be printed to the console
  std::time_t _start_time;
  std::vector<std::string> _monitor_vars;
  std::vector<std::string> _print_vars;
  std::vector<Convergence_monitor> _monitors;
  Convergence_monitor _log_residual_hist;
  bool _can_send_orders;
};

}
#endif
