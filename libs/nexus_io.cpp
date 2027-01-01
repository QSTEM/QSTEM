/* nexus_io.cpp - see nexus_io.h */
#include "nexus_io.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>

static std::string g_configName, g_configText;

void nxsSetConfig(const std::string &fileName, const std::string &text) {
  g_configName = fileName;
  g_configText = text;
}

#ifndef QSTEM_HAVE_HDF5

bool nxsAvailable() { return false; }
bool nxsWrite(const char *, const void *, const NxsImageInfo &) { return false; }
bool nxsRead(const char *, void *, int, int, bool, NxsImageInfo *) { return false; }
bool nxsReadHeader(const char *, NxsImageInfo *) { return false; }

#else

#include <hdf5.h>

#ifndef QSTEM_VERSION
#define QSTEM_VERSION "3.0.0"
#endif

namespace {

struct Complex32 {
  float r, i;
};

hid_t complexType() {
  hid_t t = H5Tcreate(H5T_COMPOUND, sizeof(Complex32));
  H5Tinsert(t, "r", HOFFSET(Complex32, r), H5T_NATIVE_FLOAT);
  H5Tinsert(t, "i", HOFFSET(Complex32, i), H5T_NATIVE_FLOAT);
  return t;
}

void attrString(hid_t obj, const char *name, const std::string &value) {
  hid_t t = H5Tcopy(H5T_C_S1);
  H5Tset_size(t, value.size() > 0 ? value.size() : 1);
  H5Tset_strpad(t, H5T_STR_NULLTERM);
  H5Tset_cset(t, H5T_CSET_UTF8);
  hid_t s = H5Screate(H5S_SCALAR);
  hid_t a = H5Acreate2(obj, name, t, s, H5P_DEFAULT, H5P_DEFAULT);
  H5Awrite(a, t, value.c_str());
  H5Aclose(a);
  H5Sclose(s);
  H5Tclose(t);
}

void attrStrings(hid_t obj, const char *name, const std::vector<std::string> &values) {
  size_t len = 1;
  for (const std::string &v : values) len = v.size() + 1 > len ? v.size() + 1 : len;
  std::vector<char> buf(len * values.size(), 0);
  for (size_t k = 0; k < values.size(); k++) std::memcpy(&buf[k * len], values[k].c_str(), values[k].size());
  hid_t t = H5Tcopy(H5T_C_S1);
  H5Tset_size(t, len);
  H5Tset_cset(t, H5T_CSET_UTF8);
  hsize_t n = values.size();
  hid_t s = H5Screate_simple(1, &n, nullptr);
  hid_t a = H5Acreate2(obj, name, t, s, H5P_DEFAULT, H5P_DEFAULT);
  H5Awrite(a, t, buf.data());
  H5Aclose(a);
  H5Sclose(s);
  H5Tclose(t);
}

void attrInt(hid_t obj, const char *name, int v) {
  hid_t s = H5Screate(H5S_SCALAR);
  hid_t a = H5Acreate2(obj, name, H5T_NATIVE_INT, s, H5P_DEFAULT, H5P_DEFAULT);
  H5Awrite(a, H5T_NATIVE_INT, &v);
  H5Aclose(a);
  H5Sclose(s);
}

hid_t group(hid_t parent, const char *name, const char *nxClass) {
  hid_t g = H5Gcreate2(parent, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  attrString(g, "NX_class", nxClass);
  return g;
}

void fieldString(hid_t parent, const char *name, const std::string &value) {
  hid_t t = H5Tcopy(H5T_C_S1);
  H5Tset_size(t, value.size() > 0 ? value.size() : 1);
  H5Tset_cset(t, H5T_CSET_UTF8);
  hid_t s = H5Screate(H5S_SCALAR);
  hid_t d = H5Dcreate2(parent, name, t, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, value.c_str());
  H5Dclose(d);
  H5Sclose(s);
  H5Tclose(t);
}

hid_t fieldDouble(hid_t parent, const char *name, double value, const char *units = nullptr) {
  hid_t s = H5Screate(H5S_SCALAR);
  hid_t d = H5Dcreate2(parent, name, H5T_NATIVE_DOUBLE, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value);
  if (units) attrString(d, "units", units);
  H5Dclose(d);
  H5Sclose(s);
  return 0;
}

void fieldBool(hid_t parent, const char *name, bool value) {
  hid_t s = H5Screate(H5S_SCALAR);
  unsigned char v = value ? 1 : 0;
  hid_t d = H5Dcreate2(parent, name, H5T_NATIVE_UINT8, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Dwrite(d, H5T_NATIVE_UINT8, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v);
  H5Dclose(d);
  H5Sclose(s);
}

void field1D(hid_t parent, const char *name, const std::vector<double> &v, const char *units, const char *longName) {
  hsize_t n = v.size();
  hid_t s = H5Screate_simple(1, &n, nullptr);
  hid_t d = H5Dcreate2(parent, name, H5T_NATIVE_DOUBLE, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (n) H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data());
  if (units) attrString(d, "units", units);
  if (longName) attrString(d, "long_name", longName);
  H5Dclose(d);
  H5Sclose(s);
}

void field2D(hid_t parent, const char *name, const float *v, int ny, int nx, const char *longName,
             const char *units = nullptr) {
  hsize_t dims[2] = {(hsize_t)ny, (hsize_t)nx};
  hid_t s = H5Screate_simple(2, dims, nullptr);
  hid_t p = H5Pcreate(H5P_DATASET_CREATE);
  hsize_t chunk[2] = {dims[0], dims[1]};
  H5Pset_chunk(p, 2, chunk);
  H5Pset_deflate(p, 4);
  hid_t d = H5Dcreate2(parent, name, H5T_NATIVE_FLOAT, s, H5P_DEFAULT, p, H5P_DEFAULT);
  H5Dwrite(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, v);
  if (longName) attrString(d, "long_name", longName);
  if (units) attrString(d, "units", units);
  H5Dclose(d);
  H5Pclose(p);
  H5Sclose(s);
}

std::string isoTime() {
  std::time_t t = std::time(nullptr);
  char buf[64];
  std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%S%z", std::localtime(&t));
  std::string s(buf);
  if (s.size() > 5) s.insert(s.size() - 2, ":");  // +0100 -> +01:00 (ISO 8601)
  return s;
}

bool isDiffraction(const std::string &comment) {
  return comment.find("iffraction") != std::string::npos || comment.find("Average Array") != std::string::npos;
}

std::string lower(std::string s) {
  for (char &c : s) c = (char)std::tolower((unsigned char)c);
  return s;
}

}  // namespace

bool nxsAvailable() { return true; }

bool nxsWrite(const char *fileName, const void *data, const NxsImageInfo &info) {
  H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
  hid_t f = H5Fcreate(fileName, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (f < 0) return false;
  const int nx = info.nx, ny = info.ny;
  const bool diff = isDiffraction(info.comment);
  const bool stem = lower(info.comment).find("stem image") != std::string::npos;
  attrString(f, "default", "entry1");
  attrString(f, "NX_class", "NXroot");
  attrString(f, "creator", std::string("stem3 ") + QSTEM_VERSION);
  attrString(f, "file_name", fileName);
  attrString(f, "file_time", isoTime());

  hid_t entry = group(f, "entry1", "NXentry");
  attrString(entry, "default", "simulation");
  fieldString(entry, "definition", "NXem");
  fieldString(entry, "start_time", isoTime());
  fieldString(entry, "experiment_description", info.comment);

  hid_t sample = group(entry, "sample", "NXsample");
  fieldBool(sample, "is_simulation", true);
  fieldDouble(sample, "thickness", info.thickness, "angstrom");
  H5Gclose(sample);

  hid_t sim = group(entry, "simulation", "NXem_simulation");
  attrString(sim, "default", "results");
  hid_t prog = group(sim, "program1", "NXprogram");
  fieldString(prog, "program", "stem3 (QSTEM)");
  {
    hid_t d = H5Dopen2(prog, "program", H5P_DEFAULT);
    attrString(d, "version", QSTEM_VERSION);
    attrString(d, "url", "https://github.com/christophys/QSTEM");
    H5Dclose(d);
  }
  H5Gclose(prog);
  hid_t cfg = group(sim, "config", "NXparameters");
  if (!g_configText.empty()) fieldString(cfg, "configuration_file", g_configText);
  if (!g_configName.empty()) fieldString(cfg, "configuration_file_name", g_configName);
  fieldString(cfg, "description", info.comment);
  if (!info.params.empty() && !stem) field1D(cfg, "image_parameters", info.params, nullptr, "header parameters (.img format)");
  if (stem && info.params.size() >= 2) {
    fieldDouble(cfg, "number_of_averaged_runs", info.params[0]);
    fieldDouble(cfg, "relative_error", info.params[1]);
  }
  H5Gclose(cfg);

  hid_t res = group(sim, "results", "NXprocess");
  attrString(res, "default", "image1");
  hid_t img = group(res, "image1", "NXimage");
  attrString(img, "default", "image_2d");
  fieldString(img, "imaging_mode", stem ? "scanning transmission (STEM)" : diff ? "diffraction" : "image");
  fieldDouble(img, "thickness", info.thickness, "angstrom");

  hid_t nxd = group(img, "image_2d", "NXdata");
  // data, transposed to [iy][ix]
  std::vector<float> a((size_t)nx * ny), b;
  const float *src = static_cast<const float *>(data);
  std::string title;
  if (info.complex) {
    b.resize((size_t)nx * ny);
    std::vector<Complex32> c((size_t)nx * ny);
    for (int ix = 0; ix < nx; ix++)
      for (int iy = 0; iy < ny; iy++) {
        float re = src[2 * ((size_t)ix * ny + iy)], im = src[2 * ((size_t)ix * ny + iy) + 1];
        size_t k = (size_t)iy * nx + ix;
        a[k] = std::sqrt(re * re + im * im);
        b[k] = std::atan2(im, re);
        c[k] = {re, im};
      }
    field2D(nxd, "amplitude", a.data(), ny, nx, "amplitude |psi|");
    field2D(nxd, "phase", b.data(), ny, nx, "phase of psi", "rad");
    hsize_t dims[2] = {(hsize_t)ny, (hsize_t)nx};
    hid_t s = H5Screate_simple(2, dims, nullptr);
    hid_t t = complexType();
    hid_t d = H5Dcreate2(nxd, "wave_function", t, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, c.data());
    attrString(d, "long_name", "complex wave function psi");
    H5Dclose(d);
    H5Tclose(t);
    H5Sclose(s);
    attrString(nxd, "signal", "amplitude");
    attrStrings(nxd, "auxiliary_signals", {"phase"});
    title = "Wave function";
  } else {
    for (int ix = 0; ix < nx; ix++)
      for (int iy = 0; iy < ny; iy++) a[(size_t)iy * nx + ix] = src[(size_t)ix * ny + iy];
    field2D(nxd, "intensity", a.data(), ny, nx, stem ? "detector signal" : diff ? "diffraction intensity" : "intensity");
    attrString(nxd, "signal", "intensity");
    title = info.comment.empty() ? "Image" : info.comment;
    if (stem && info.params.size() >= 2 + (size_t)nx * ny) {
      std::vector<float> m2((size_t)nx * ny);
      for (int ix = 0; ix < nx; ix++)
        for (int iy = 0; iy < ny; iy++) m2[(size_t)iy * nx + ix] = (float)info.params[2 + (size_t)ix * ny + iy];
      field2D(nxd, "intensity_squared_mean", m2.data(), ny, nx, "mean of the squared signal over the TDS runs");
    }
  }
  fieldString(nxd, "title", title);
  attrStrings(nxd, "axes", {"axis_y", "axis_x"});
  attrInt(nxd, "axis_y_indices", 0);
  attrInt(nxd, "axis_x_indices", 1);
  std::vector<double> xs(nx), ys(ny);
  for (int i = 0; i < nx; i++) xs[i] = diff ? (i - nx / 2) * info.dx : i * info.dx;
  for (int i = 0; i < ny; i++) ys[i] = diff ? (i - ny / 2) * info.dy : i * info.dy;
  const char *unit = diff ? "1/angstrom" : "angstrom";
  field1D(nxd, "axis_x", xs, unit, diff ? "k_x (1/angstrom)" : (stem ? "scan position x (angstrom)" : "x (angstrom)"));
  field1D(nxd, "axis_y", ys, unit, diff ? "k_y (1/angstrom)" : (stem ? "scan position y (angstrom)" : "y (angstrom)"));
  H5Gclose(nxd);
  H5Gclose(img);
  H5Gclose(res);
  H5Gclose(sim);
  fieldString(entry, "end_time", isoTime());
  H5Gclose(entry);
  H5Fclose(f);
  return true;
}

namespace {
bool readString(hid_t loc, const char *name, std::string &out) {
  if (H5Lexists(loc, name, H5P_DEFAULT) <= 0) return false;
  hid_t d = H5Dopen2(loc, name, H5P_DEFAULT);
  hid_t t = H5Dget_type(d);
  bool ok = false;
  if (H5Tis_variable_str(t) > 0) {
    char *s = nullptr;
    hid_t mt = H5Tcopy(H5T_C_S1);
    H5Tset_size(mt, H5T_VARIABLE);
    if (H5Dread(d, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, &s) >= 0 && s) {
      out = s;
      ok = true;
      H5free_memory(s);
    }
    H5Tclose(mt);
  } else {
    size_t n = H5Tget_size(t);
    std::vector<char> buf(n + 1, 0);
    ok = H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) >= 0;
    out = buf.data();
  }
  H5Tclose(t);
  H5Dclose(d);
  return ok;
}
double readDouble(hid_t loc, const char *name, double dflt) {
  if (H5Lexists(loc, name, H5P_DEFAULT) <= 0) return dflt;
  hid_t d = H5Dopen2(loc, name, H5P_DEFAULT);
  double v = dflt;
  H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v);
  H5Dclose(d);
  return v;
}
}  // namespace

bool nxsReadHeader(const char *fileName, NxsImageInfo *info) {
  H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
  hid_t f = H5Fopen(fileName, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (f < 0) return false;
  bool ok = false;
  const char *path = "/entry1/simulation/results/image1/image_2d";
  if (H5Lexists(f, "/entry1", H5P_DEFAULT) > 0 && H5Lexists(f, "/entry1/simulation", H5P_DEFAULT) > 0 &&
      H5Lexists(f, "/entry1/simulation/results/image1", H5P_DEFAULT) > 0 && H5Lexists(f, path, H5P_DEFAULT) > 0) {
    hid_t g = H5Gopen2(f, path, H5P_DEFAULT);
    info->complex = H5Lexists(g, "wave_function", H5P_DEFAULT) > 0;
    hid_t d = H5Dopen2(g, info->complex ? "wave_function" : "intensity", H5P_DEFAULT);
    hid_t s = H5Dget_space(d);
    hsize_t dims[2] = {0, 0};
    H5Sget_simple_extent_dims(s, dims, nullptr);
    info->ny = (int)dims[0];
    info->nx = (int)dims[1];
    H5Sclose(s);
    H5Dclose(d);
    auto step = [&](const char *ax) {
      hid_t a = H5Dopen2(g, ax, H5P_DEFAULT);
      hid_t sp = H5Dget_space(a);
      hssize_t n = H5Sget_simple_extent_npoints(sp);
      std::vector<double> v(n > 0 ? n : 1, 0.0);
      H5Dread(a, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v.data());
      H5Sclose(sp);
      H5Dclose(a);
      return n > 1 ? v[1] - v[0] : 1.0;
    };
    info->dx = step("axis_x");
    info->dy = step("axis_y");
    H5Gclose(g);
    info->thickness = readDouble(f, "/entry1/simulation/results/image1/thickness", 0);
    readString(f, "/entry1/simulation/config/description", info->comment);
    info->params.clear();
    if (H5Lexists(f, "/entry1/simulation/config/image_parameters", H5P_DEFAULT) > 0) {
      hid_t p = H5Dopen2(f, "/entry1/simulation/config/image_parameters", H5P_DEFAULT);
      hid_t sp = H5Dget_space(p);
      hssize_t n = H5Sget_simple_extent_npoints(sp);
      info->params.resize(n);
      if (n) H5Dread(p, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, info->params.data());
      H5Sclose(sp);
      H5Dclose(p);
    }
    ok = true;
  }
  H5Fclose(f);
  return ok;
}

bool nxsRead(const char *fileName, void *data, int nx, int ny, bool complex, NxsImageInfo *info) {
  NxsImageInfo tmp;
  if (!info) info = &tmp;
  if (!nxsReadHeader(fileName, info)) return false;
  if (info->nx != nx || info->ny != ny || info->complex != complex) return false;
  hid_t f = H5Fopen(fileName, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (f < 0) return false;
  hid_t g = H5Gopen2(f, "/entry1/simulation/results/image1/image_2d", H5P_DEFAULT);
  bool ok;
  float *dst = static_cast<float *>(data);
  if (complex) {
    std::vector<Complex32> c((size_t)nx * ny);
    hid_t t = complexType();
    hid_t d = H5Dopen2(g, "wave_function", H5P_DEFAULT);
    ok = H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, c.data()) >= 0;
    H5Dclose(d);
    H5Tclose(t);
    for (int ix = 0; ix < nx; ix++)
      for (int iy = 0; iy < ny; iy++) {
        dst[2 * ((size_t)ix * ny + iy)] = c[(size_t)iy * nx + ix].r;
        dst[2 * ((size_t)ix * ny + iy) + 1] = c[(size_t)iy * nx + ix].i;
      }
  } else {
    std::vector<float> a((size_t)nx * ny);
    hid_t d = H5Dopen2(g, "intensity", H5P_DEFAULT);
    ok = H5Dread(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, a.data()) >= 0;
    H5Dclose(d);
    for (int ix = 0; ix < nx; ix++)
      for (int iy = 0; iy < ny; iy++) dst[(size_t)ix * ny + iy] = a[(size_t)iy * nx + ix];
  }
  H5Gclose(g);
  H5Fclose(f);
  return ok;
}

#endif
