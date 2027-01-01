/*
 * nexus_io.h - NeXus (NXem, HDF5) output of stem3 results.
 *
 * Every file has a default plot (NeXus "default" attributes down to an NXdata
 * group): the image, the diffraction pattern or, for wave functions, the
 * amplitude (with the phase as auxiliary signal).  Layout:
 *
 *   /entry1                         NXentry, definition = NXem
 *     sample                        NXsample, is_simulation = true
 *     simulation                    NXem_simulation
 *       program1                    NXprogram (stem3 and version)
 *       config                      NXparameters (the .qsc configuration file, parameters of the image)
 *       results/image1              NXimage
 *         image_2d                  NXdata (default plot); axes in angstrom or 1/angstrom
 *
 * The array is stored with y as first and x as second index (x horizontal).
 * Without HDF5 support (QSTEM_HAVE_HDF5 undefined) the functions return false.
 */
#ifndef QSTEM_NEXUS_IO_H
#define QSTEM_NEXUS_IO_H

#include <string>
#include <vector>

struct NxsImageInfo {
  int nx = 0, ny = 0;
  bool complex = false;
  double dx = 1, dy = 1;  // pixel size (angstrom, or 1/angstrom for diffraction patterns)
  double thickness = 0;   // angstrom
  std::vector<double> params;
  std::string comment;
};

/* true if this stem3 was built with HDF5 */
bool nxsAvailable();
/* the configuration file text stored in every output file */
void nxsSetConfig(const std::string &fileName, const std::string &text);
/* data: nx*ny floats or complex floats (pairs), index [ix][iy] with iy fastest */
bool nxsWrite(const char *fileName, const void *data, const NxsImageInfo &info);
/* reads the image into data (same layout); info receives the header */
bool nxsRead(const char *fileName, void *data, int nx, int ny, bool complex, NxsImageInfo *info);
bool nxsReadHeader(const char *fileName, NxsImageInfo *info);

#endif
