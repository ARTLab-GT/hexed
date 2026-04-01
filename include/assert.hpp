#ifndef HEXED_ASSERT_HPP_
#define HEXED_ASSERT_HPP_

#include "config.hpp"
#include <stdexcept>
#include <vector>
#include <string>
#if HEXED_THREADED
#include <omp.h>
#endif
#include "format_str.hpp"

//! \file assert.hpp utilities for custom assertions

namespace hexed {

//! \brief utilities for custom assertions
namespace assert {

class Exception : public std::exception {
  public:
  inline Exception(std::string m) : _msg{m} {}
  virtual std::string name() const = 0;
  std::string message() const {return _msg;}
  inline const char* what() const noexcept override {return _msg.c_str();}
  private:
  std::string _msg;
};

//! \brief Represents a fatal problem in the numerics of the code (such as nonphysical values)
//! \details as opposed to, for example, an out-of-bounds error or user error
//! \see \ref numerical_error
class Numerical_exception : public Exception {
  public:
  inline std::string name() const override {return "Numerical exception";}
  Numerical_exception(std::string message) : Exception(message) {}
};

//! \brief Represents an exception which clearly results from a mistake made by the user.
class User_error : public Exception {
  public:
  inline std::string name() const override {return "User error";}
  inline User_error(std::string message) : Exception(message) {}
};

//! \brief Indicates that the user invoked functionality which should be implemented in the future but isn't yet.
class Not_implemented_error : public Exception {
  public:
  inline std::string name() const override {return "Feature-not-implemented error";}
  inline Not_implemented_error(std::string message) : Exception(message) {}
};

//! \brief Indicates that a situation has been encountered which should not be possible, regardless of user input.
//! \details In other words, a bug has been caught.
class Internal_error : public Exception {
  public:
  inline std::string name() const override {return "Internal error";}
  inline Internal_error(std::string message) : Exception(message) {}
};

/*! \brief Indicates an exception caused by some kind of fixed-size resource has been exhausted.
 * \details For example, a buffer has been overflowed or recursion depth cap exceeded.
 * This implies that the error can, in principle be avoided by allocating more resources,
 * but most likely the underlying cause is a bug.
 */
class Overflow_error : public Internal_error {
  public:
  inline std::string name() const override {return "Internal error (overflow)";}
  inline Overflow_error(std::string message) : Internal_error(message) {}
};

//! throws a `std::runtime_error` with message `message`, wrapped in a `#pragma omp critical` if necessary.
//! Used in \ref HEXED_ASSERT
template <typename except_t = Internal_error>
void throw_critical(const char* message) {
  #if HEXED_THREADED
  if (omp_get_level()) {
    // if this is in a parallel region, only let one thread throw
    // or else instead of the error message all you see is "terminate called recursively"
    #pragma omp critical(hexed_throw)
    throw except_t(message);
  } else
  #endif
  {
    // if not in a parallel region, don't use the pragma cause that messes up try/catch
    throw except_t(message);
  }
}

std::string process_info();

} // namespace assert
} // namespace hexed

/*! \brief Throws an exception with an informative error message.
 * \details Throws an exception with a message
 * that includes `message` plus some additional info for debugging.
 * Works inside single-threaded regions as well as OpenMP parallel regions.
 * If desired, supply the type of exception as the third argument.
 * Exception type must be constructible from a string.
 * Defaults to `std::runtime_error`.
 * \note This macro expands to a block enclosed in `{}`, so it does not require a `;` after it.
 */
#define HEXED_THROW(message, ...) { \
  hexed::assert::throw_critical<__VA_ARGS__>(hexed::format_str( \
    "%s\n" \
    "  At: line %d of `%s`\n" \
    "  In: %s%s", \
    std::string(message).c_str(), __LINE__, __FILE__, __PRETTY_FUNCTION__, \
    hexed::assert::process_info().c_str() \
  ).c_str()); \
}

/*! \brief Assert something with an informative error message.
 * \details If `expression` is false, throws an exception with `HEXED_THROW`.
 * `message` and an optional third argument are passed to `HEXED_THROW`.
 * \note This macro expands to a block enclosed in `{}`, so it does not require a `;` after it.
 */
#define HEXED_ASSERT(expression, message, ...) { \
  if (!(expression)) { \
    HEXED_THROW(hexed::format_str( \
      "%s\n" \
      "  Assertion `%s` failed in `%s`.", \
      std::string(message).c_str(), #expression, __FUNCTION__) \
      __VA_OPT__(,) __VA_ARGS__ \
    ); \
  } \
}

#endif
