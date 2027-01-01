#include "portable.h"

#include <chrono>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <system_error>

namespace fs = std::filesystem;

int qstem_mkdir(const char *path) {
  std::error_code ec;
  fs::create_directories(fs::path(path), ec);
  return fs::is_directory(fs::path(path), ec) ? 1 : 0;
}

int qstem_move(const char *from, const char *to) {
  std::error_code ec;
  fs::rename(fs::path(from), fs::path(to), ec);
  if (ec) {  // e.g. across file systems
    fs::copy_file(fs::path(from), fs::path(to), fs::copy_options::overwrite_existing, ec);
    if (!ec) fs::remove(fs::path(from), ec);
  }
  return ec ? 0 : 1;
}

int qstem_remove(const char *path) {
  std::error_code ec;
  return fs::remove(fs::path(path), ec) ? 1 : 0;
}

int qstem_copy_to_folder(const char *file, const char *folder) {
  std::error_code ec;
  fs::path f(file);
  fs::copy_file(f, fs::path(folder) / f.filename(), fs::copy_options::overwrite_existing, ec);
  return ec ? 0 : 1;
}

void qstem_print_date() {
  std::time_t t = std::time(nullptr);
  char buf[64];
  std::strftime(buf, sizeof(buf), "%a %b %d %H:%M:%S %Y", std::localtime(&t));
  std::printf("%s\n", buf);
}

double qstem_walltime() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
