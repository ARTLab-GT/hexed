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
    Starter(Stopwatch_tree&);
    Starter(const Starter&) = delete;
    Starter(Starter&&) = default;
    inline ~Starter() {_tree.pause();}
    private:
    Stopwatch_tree& _tree;
    std::unique_ptr<Starter> _parent;
  };

  int work_units_completed = 0;
  std::string work_unit_name;
  Stopwatch_tree(std::string work_unit_name_arg, std::map<std::string, Stopwatch_tree> init_children = {},
                 bool include_wall_time = true);
  //! \brief Total number of work units completed on all ranks.
  //! \details Includes MPI collectives, so it must be called on all ranks or the process will hang.
  int total_work_units() const;
  //! \brief Wall clock time on this rank.
  //! \details Does not include MPI collectives, so it can be called on any rank at any time.
  double wall_time() const;
  //! \brief Total number of CPU ticks on all ranks.
  //! \details Includes MPI collectives, so it must be called on all ranks or the process will hang.
  double total_cpu_time() const;
  //! \brief returns a string with a human-readable summary of the timing data
  std::string report() const;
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
  std::string _time_string(int denom) const;
  Stopwatch _stopwatch;
  std::map<std::string, Stopwatch_tree> _children;
  Stopwatch_tree* _parent;
  std::string _indented_report(std::string indent) const;
};

}
#endif
