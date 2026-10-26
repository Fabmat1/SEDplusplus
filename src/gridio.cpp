#include "gridio.hpp"

#include <sys/stat.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <unordered_map>

namespace sed {

namespace {

const char* const kPrefix = "@@SEDFIT_GRID";

bool broker_enabled() {
  static const bool on = [] {
    const char* v = std::getenv("SEDFIT_GRID_BROKER");
    return v && std::strcmp(v, "stdio") == 0;
  }();
  return on;
}

// remote path -> local copy; the broker's cache outlives this process, but
// asking again for a file already handed back is a wasted round trip
std::unordered_map<std::string, std::string>& localized() {
  static std::unordered_map<std::string, std::string> m;
  return m;
}

std::vector<std::string> split_tabs(const std::string& s) {
  std::vector<std::string> out;
  size_t start = 0;
  while (true) {
    const size_t tab = s.find('\t', start);
    out.push_back(s.substr(start, tab - start));
    if (tab == std::string::npos) break;
    start = tab + 1;
  }
  return out;
}

std::string ask(const std::string& verb,
                const std::vector<std::string>& paths) {
  // everything sedfit printed so far must reach the parent before the
  // request, and the request itself must not sit in a buffer
  std::fflush(stdout);
  std::string line = std::string(kPrefix) + "\t" + verb;
  for (const auto& p : paths) line += "\t" + p;
  line += "\n";
  std::fwrite(line.data(), 1, line.size(), stdout);
  std::fflush(stdout);

  std::string reply;
  if (!std::getline(std::cin, reply))
    throw std::runtime_error("grid broker closed the connection");
  if (!reply.empty() && reply.back() == '\r') reply.pop_back();
  return reply;
}

}  // namespace

bool is_remote_path(const std::string& path) {
  const size_t p = path.find("://");
  return p != std::string::npos && p > 0 && path.find('/') > p;
}

bool grid_path_exists(const std::string& path) {
  if (!is_remote_path(path)) {
    struct stat st;
    return stat(path.c_str(), &st) == 0;
  }
  if (localized().count(path)) return true;
  if (!broker_enabled()) return false;
  return ask("EXISTS", {path}) == "1";
}

std::string localize_grid_path(const std::string& path) {
  return localize_grid_paths({path}).front();
}

std::vector<std::string> localize_grid_paths(
    const std::vector<std::string>& paths) {
  std::vector<std::string> out(paths.size());
  std::vector<std::string> want;
  std::vector<size_t> want_idx;
  auto& cache = localized();
  for (size_t i = 0; i < paths.size(); ++i) {
    if (!is_remote_path(paths[i])) {
      out[i] = paths[i];
      continue;
    }
    auto it = cache.find(paths[i]);
    if (it != cache.end()) {
      out[i] = it->second;
      continue;
    }
    want.push_back(paths[i]);
    want_idx.push_back(i);
  }
  if (want.empty()) return out;

  if (!broker_enabled())
    throw std::runtime_error(
        "grid file " + want.front() +
        " is remote; streamed grids need a host application that serves "
        "them (SEDFIT_GRID_BROKER=stdio)");

  const auto f = split_tabs(ask("GET", want));
  if (f.empty() || f[0] != "OK") {
    const std::string why = f.size() > 1 ? f[1] : "no reply";
    throw std::runtime_error("could not fetch grid file " + want.front() +
                             ": " + why);
  }
  if (f.size() != want.size() + 1)
    throw std::runtime_error("grid broker returned " +
                             std::to_string(f.size() - 1) + " paths for " +
                             std::to_string(want.size()) + " requested");
  for (size_t k = 0; k < want.size(); ++k) {
    cache[want[k]] = f[k + 1];
    out[want_idx[k]] = f[k + 1];
  }
  return out;
}

}  // namespace sed
