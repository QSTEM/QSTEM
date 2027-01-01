/*
 * cif_reader.h - reads crystal structures from CIF files (Crystallographic
 * Information File, IUCr) for stem3.
 *
 * The asymmetric unit is expanded with the symmetry operations of the file
 * (_space_group_symop_operation_xyz or _symmetry_equiv_pos_as_xyz) into the
 * full unit cell.  Atoms that fall onto the same position are merged.
 */
#ifndef QSTEM_CIF_READER_H
#define QSTEM_CIF_READER_H

#include <string>
#include <vector>

struct CifAtom {
  int Znum = 0;
  double x = 0, y = 0, z = 0;  // fractional coordinates in [0,1)
  double B = 0.5;              // Debye-Waller factor B = 8 pi^2 <u^2> in A^2
  double occ = 1.0;            // occupancy
  double q = 0.0;              // charge (from the type symbol, e.g. O2-)
  std::string label;
};

struct CifStructure {
  double a = 0, b = 0, c = 0, alpha = 90, beta = 90, gamma = 90;  // A and degrees
  double M[3][3] = {{0}};  // rows: lattice vectors a, b, c in Cartesian coordinates (a along x, b in the xy plane)
  std::vector<CifAtom> atoms;  // full unit cell
  std::string name;            // data block name or chemical formula
  int nSymops = 0;
  std::string error;           // empty if the file was read
};

/* read the first data block of a CIF file and expand it to the full unit cell */
CifStructure readCIF(const std::string &fileName);
/* same, from the text of a CIF file */
CifStructure parseCIF(const std::string &text);

#endif
