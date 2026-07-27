#ifndef HEXED_STOPWATCH_TREE_HPP_
#define HEXED_STOPWATCH_TREE_HPP_

#include <map>
#include <string>
#include <memory>
#include "Stopwatch.hpp"

namespace hexed {

/*! \brief A tree structure of `Stopwatch` objects.
 * \details Can acquire a hierarchical breakdown of the time spent on nested tasks
 * and display it in a human-readable format.
 */
class Stopwatch_tree {
  public:
  class Starter {
    public:
    Starter(Stopwatch_tree&, int work_units = 0);
    Starter(const Starter&) = delete;
    Starter(Starter&&) = default;
    inline ~Starter() {_tree.pause();}
    private:
    Stopwatch_tree& _tree;
    std::unique_ptr<Starter> _parent;
  };

  class Thread_starter {
    public:
    Thread_starter(Stopwatch_tree&, int work_units = 0);
    Thread_starter(const Thread_starter&) = delete;
    Thread_starter(Thread_starter&&) = delete;
    ~Thread_starter();
    private:
    Stopwatch_tree& _tree;
    Stopwatch _watch;
  };

  int work_units_completed = 0;
  std::string work_unit_name;
  Stopwatch_tree(std::string work_unit_name_arg, std::map<std::string, Stopwatch_tree> init_children = {},
                 bool include_wall_time = true);
  //! \brief If `sum_ranks == false`, returns `work_units_completed`. If `true`, sums over all ranks.
  //! \details If `sum_ranks == true`, this must be called on all ranks or the process will hang.
  int work_units(bool sum_ranks = true) const;
  //! \brief Wall clock time on this rank.
  //! \details Does not include MPI collectives, so it can be called on any rank at any time.
  double wall_time() const;
  /*! \brief Number of CPU ticks.
   * \details This will include all CPU ticks on all threads.
   * If `sum_ranks == true`, the CPU ticks will be aggregated over all MPI ranks.
   * In this case, it must be called on all ranks or the process will hang.
   */
  double cpu_time(bool sum_ranks = true) const;
  //! \brief returns a string with a human-readable summary of the timing data
  std::string report(bool sum_ranks = true) const;
  //! \brief shortcut to access the child named `name`
  Stopwatch_tree& operator[](std::string name);
  /*! \brief Adds a child with specified name and `work_unit_name`.
   * \details Child must not already exist.
   * Returns a reference to the constructed child.
   */
  Stopwatch_tree& emplace(std::string name, std::string work_unit, bool include_wall_time = true);
  void start(); //!< \brief Starts the `Stopwatch`.
  void pause(); //!< \brief Pauses the `Stopwatch`.
  inline bool running() const {return _stopwatch.running();}
  Stopwatch::Operator oper(); //!< \brief Returns a `Stopwatch::Operator` for the underlying `Stopwatch`.

  private:
  std::string _path();
  std::string _time_string(int denom, bool sum_ranks) const;
  Stopwatch _stopwatch;
  std::map<std::string, Stopwatch_tree> _children;
  Stopwatch_tree* _parent;
  std::string _indented_report(std::string indent, bool sum_ranks) const;
};

}
#endif
