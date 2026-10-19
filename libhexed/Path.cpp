#include <cstdlib>
#include <hexed/config.hpp>
#include <hexed/Path.hpp>

namespace hexed {

Path::Path(path subdir)
: _paths{"/", "/local", "/usr", "/usr/local"} {
  const char* home = std::getenv("HOME");
  if (home) {
    _paths.emplace_back(home);
    _paths.emplace_back(_paths.back()/".local");
  }
  for (path& p : _paths) p /= subdir;
}

Path::path Path::find(path target, std::vector<path> extra_dirs) {
  // add pathes in `$HEXED_PATH`
  const char* env_hexedpath = std::getenv("HEXED_PATH");
  if (env_hexedpath) {
    std::string hexedpath = env_hexedpath;
    std::string::size_type start = 0;
    while (start < hexedpath.size()) {
      std::string::size_type end = std::min(hexedpath.find(":", start), hexedpath.size());
      extra_dirs.emplace_back(hexedpath.substr(start, end - start));
      start = end + 1;
    }
  }
  // search for `target`.
  // Note that search proceeds in reverse order, but if `target` is found later, it will override previous value.
  path found;
  for (std::vector<path>* dirs : {&_paths, &extra_dirs}) {
    for (path p : *dirs) {
      path candidate = p/target;
      if (std::filesystem::exists(candidate)) {
        found = candidate;
      }
    }
  }
  return found;
}

Path::path Path::exec_path() {return std::filesystem::canonical("/proc/self/exe");}

}
