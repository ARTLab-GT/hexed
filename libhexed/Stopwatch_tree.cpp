#include <hexed/Stopwatch_tree.hpp>
#include <hexed/utils.hpp>
#include <hexed/Mpi.hpp>

namespace hexed {

Stopwatch_tree::Starter::Starter(Stopwatch_tree& t, int work_units) : _tree{t} {
  if (_tree._parent) if (!_tree._parent->_stopwatch.running()) {
    _parent = std::make_unique<Starter>(*_tree._parent);
  }
  #pragma omp atomic update
  _tree.work_units_completed += work_units;
  _tree.start();
}

Stopwatch_tree::Thread_starter::Thread_starter(Stopwatch_tree& t, int work_units)
: _tree{t}
, _watch(_tree._stopwatch.has_wall_time())
{
  HEXED_ASSERT(!_tree.running(), "Cannot create a `Thread_starter` from a running `Stopwatch_tree`.")
  #pragma omp atomic update
  _tree.work_units_completed += work_units;
  _watch.start();
}

Stopwatch_tree::Thread_starter::~Thread_starter() {
  _watch.pause();
  _tree._stopwatch += _watch;
}

Stopwatch_tree::Stopwatch_tree(std::string work_unit_name_arg, std::map<std::string, Stopwatch_tree> init_children,
                               bool include_wall_time)
: work_unit_name{work_unit_name_arg}, _stopwatch(include_wall_time), _children{init_children}, _parent{nullptr}
{}

int Stopwatch_tree::work_units(bool sum_ranks) const {
  int wuc = work_units_completed;
  #if HEXED_USE_MPI
  if (sum_ranks) {
    int send_buf = wuc;
    MPI_Allreduce(&send_buf, &wuc, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
  #endif
  return wuc;
}

double Stopwatch_tree::wall_time() const {
  return _stopwatch.time();
}

double Stopwatch_tree::cpu_time(bool sum_ranks) const {
  double cpu_time = _stopwatch.cpu_time();
  #if HEXED_USE_MPI
  if (sum_ranks) {
    double send_buf = cpu_time;
    MPI_Allreduce(&send_buf, &cpu_time, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
  #endif
  return cpu_time;
}

std::string Stopwatch_tree::report(bool sum_ranks) const {
  return _indented_report("", sum_ranks);
}

Stopwatch_tree& Stopwatch_tree::operator[](std::string name) {
  HEXED_ASSERT(_children.contains(name), format_str(1000, "no child named `%s`", name.c_str()));
  return _children.at(name);
}

Stopwatch_tree& Stopwatch_tree::emplace(std::string name, std::string work_unit, bool include_wall_time) {
  HEXED_ASSERT(!_children.contains(name), format_str(1000, "child named `%s` already exists", name.c_str()));
  _children.emplace(name, Stopwatch_tree(work_unit, {}, include_wall_time));
  _children.at(name)._parent = this;
  return (*this)[name];
}

void Stopwatch_tree::start() {
  if (_parent) {
    HEXED_ASSERT(_parent->_stopwatch.running(), str_cat("Stopwatch ", _path(), " started before its parent."))
  }
  try {
    _stopwatch.start();
  } catch (const assert::Exception& except) {
    HEXED_THROW(str_cat("Stopwatch ", _path(), ": ", except.message()))
  }
}

void Stopwatch_tree::pause() {
  if (_parent) {
    HEXED_ASSERT(_parent->_stopwatch.running(), str_cat("Stopwatch ", _path(), " paused after its parent."))
  }
  try {
    _stopwatch.pause();
  } catch (const assert::Exception& except) {
    HEXED_THROW(str_cat("Stopwatch ", _path(), ": ", except.message()))
  }
}

Stopwatch::Operator Stopwatch_tree::oper() {
  if (_parent) {
    HEXED_ASSERT(_parent->_stopwatch.running(), str_cat("Stopwatch ", _path(), " started before its parent."))
  }
  try {
    return Stopwatch::Operator(_stopwatch);
  } catch (const assert::Exception& except) {
    HEXED_THROW(str_cat("Stopwatch ", _path(), ": ", except.message()))
    throw;
  }
}

std::string Stopwatch_tree::_path() {
  if (_parent) {
    for (auto& pair : _parent->_children) {
      if (&pair.second == this) return _parent->_path() + "[" + pair.first + "]";
    }
    HEXED_THROW("Parent/child relationship violated.")
  }
  return "";
}

std::string Stopwatch_tree::_time_string(int denom, bool sum_ranks) const {
  std::string wall_string = _stopwatch.has_wall_time() ? str_cat(wall_time()/denom) : "";
  return str_cat("[", wall_string, "|", cpu_time(sum_ranks)/denom, "]");
}

std::string Stopwatch_tree::_indented_report(std::string indent, bool sum_ranks) const {
  std::string rpt;
  if (work_unit_name.empty()) {
    rpt = "Total:\n";
  } else {
    int wuc = work_units(sum_ranks);
    rpt = str_cat(wuc, " ", work_unit_name, "s completed in ", _time_string(1, sum_ranks));
    if (wuc) {
      rpt += str_cat(" at ", _time_string(wuc, sum_ranks), " per ", work_unit_name);
    }
    rpt += "\n";
  }
  for (auto& child : _children) {
    std::string child_rpt = child.second._indented_report(indent + "    ", sum_ranks);
    rpt += indent + "    " + child.first + ": " + child_rpt;
  }
  return rpt;
}

}
