#include <hexed/Stopwatch_tree.hpp>
#include <hexed/utils.hpp>

namespace hexed {

Stopwatch_tree::Starter::Starter(Stopwatch_tree& t) : _tree{t} {
  if (_tree._parent) if (!_tree._parent->_stopwatch.running()) {
    _parent = std::make_unique<Starter>(*_tree._parent);
  }
  _tree.start();
}

std::string Stopwatch_tree::_time_string(int denom) const {
  double cpu_time = _stopwatch.cpu_time();
  #if HEXED_USE_MPI
  double send_buf = cpu_time;
  MPI_Allreduce(&send_buf, &cpu_time, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  #endif
  return str_cat("[", _stopwatch.has_wall_time() ? str_cat(_stopwatch.time()/denom) : "", "|", cpu_time/denom, "]");
}

std::string Stopwatch_tree::_indented_report(std::string indent) const {
  std::string rpt;
  if (work_unit_name.empty()) {
    rpt = "Total:\n";
  } else {
    int wuc = work_units_completed;
    #if HEXED_USE_MPI
    int send_buf = wuc;
    MPI_Allreduce(&send_buf, &wuc, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    #endif
    rpt = str_cat(wuc, " ", work_unit_name, "s completed in ", _time_string(1));
    if (wuc) {
      rpt += str_cat(" at ", _time_string(wuc), " per ", work_unit_name);
    }
    rpt += "\n";
  }
  for (auto& child : _children) {
    std::string child_rpt = child.second._indented_report(indent + "    ");
    rpt += indent + "    " + child.first + ": " + child_rpt;
  }
  return rpt;
}

Stopwatch_tree::Stopwatch_tree(std::string work_unit_name_arg, std::map<std::string, Stopwatch_tree> init_children,
                               bool include_wall_time)
: work_unit_name{work_unit_name_arg}, _stopwatch(include_wall_time), _children{init_children}, _parent{nullptr}
{}

std::string Stopwatch_tree::report() const {
  std::string header =
    "Performance Report\n"
    "Times are reported as [w|c] where:\n"
    "- w is the wall-clock time for thread 0 of process 0 in seconds.\n"
    "  If w is omitted, this indicates that wall-clock time was not recorded for this routine.\n"
    "- c is the total number of CPU ticks for all threads of all process.\n"
  ;
  return header + _indented_report("");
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

}
