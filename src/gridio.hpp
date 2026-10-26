// Grid file access that may go through a host application.
//
// Grid base paths may carry a scheme (e.g. "ssh://host/abs/path", as ASTRA
// writes them for grids streamed from a remote machine). sedfit has no
// transport of its own: when SEDFIT_GRID_BROKER=stdio is set, it asks its
// parent process for such files over stdin/stdout and then opens the local
// copy the parent hands back. Plain local paths never touch the broker, so
// sedfit run on its own behaves exactly as before.
//
// Protocol (one line each way, requests strictly sequential):
//   sedfit -> parent (stdout): "@@SEDFIT_GRID\tEXISTS\t<path>\n"
//   parent -> sedfit (stdin):  "1" or "0"
//   sedfit -> parent (stdout): "@@SEDFIT_GRID\tGET\t<path>[\t<path>...]\n"
//   parent -> sedfit (stdin):  "OK\t<local>[\t<local>...]" or "ERR\t<message>"
// A GET carries every file one interpolation stencil needs, so the parent
// can fetch them in one pipelined batch instead of a round trip per file.
#pragma once

#include <string>
#include <vector>

namespace sed {

// True for a path with a URL scheme ("ssh://...").
bool is_remote_path(const std::string& path);

// stat() for local paths, broker EXISTS for remote ones (false when no
// broker is configured).
bool grid_path_exists(const std::string& path);

// Local filesystem path to open for `path`: the path itself when local,
// otherwise the broker's local copy. Throws std::runtime_error on failure.
std::string localize_grid_path(const std::string& path);

// Batch form of localize_grid_path: one broker round trip for every remote
// path not localized before. Returns the local paths in input order.
std::vector<std::string> localize_grid_paths(
    const std::vector<std::string>& paths);

}  // namespace sed
