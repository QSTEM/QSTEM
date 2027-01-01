/* cif_reader.cpp - see cif_reader.h */
#include "cif_reader.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>

namespace {

const char *kElements[] = {
    "",   "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",  "S",
    "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
    "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po",
    "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf"};
const int kNumElements = 98;

std::string lower(std::string s) {
  for (char &ch : s) ch = (char)std::tolower((unsigned char)ch);
  return s;
}

/* element and charge from a type symbol or label such as "Sr", "Ti4+", "O2-", "O1", "Fe3" */
int elementOf(const std::string &sym, double *charge) {
  std::string s;
  size_t i = 0;
  while (i < sym.size() && std::isalpha((unsigned char)sym[i])) s += sym[i++];
  if (s.empty()) return 0;
  // try two letters, then one
  for (int len = (int)std::min<size_t>(2, s.size()); len >= 1; len--) {
    std::string e = s.substr(0, len);
    e[0] = (char)std::toupper((unsigned char)e[0]);
    if (len == 2) e[1] = (char)std::tolower((unsigned char)e[1]);
    for (int z = 1; z <= kNumElements; z++) {
      if (e == kElements[z]) {
        if (charge) {
          *charge = 0;
          std::string rest = sym.substr(i);
          if (!rest.empty() && (rest.back() == '+' || rest.back() == '-')) {
            double v = rest.size() > 1 ? std::atof(rest.c_str()) : 1.0;
            if (v == 0) v = 1.0;
            *charge = rest.back() == '-' ? -v : v;
          }
        }
        return z;
      }
    }
  }
  return 0;
}

/* number without standard uncertainty: "3.905(2)" -> 3.905; "." and "?" -> NaN */
double number(const std::string &s) {
  if (s.empty() || s == "." || s == "?") return NAN;
  std::string t = s.substr(0, s.find('('));
  char *end = nullptr;
  double v = std::strtod(t.c_str(), &end);
  if (end == t.c_str()) return NAN;
  return v;
}

/* tokenizer for CIF 1.1 */
std::vector<std::string> tokenize(const std::string &text) {
  std::vector<std::string> tok;
  std::istringstream in(text);
  std::string line;
  bool inText = false;
  std::string textField;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (inText) {
      if (!line.empty() && line[0] == ';') {
        tok.push_back(textField);
        inText = false;
        line = line.substr(1);
      } else {
        textField += line + "\n";
        continue;
      }
    } else if (!line.empty() && line[0] == ';') {
      inText = true;
      textField = line.substr(1);
      continue;
    }
    size_t i = 0;
    while (i < line.size()) {
      char ch = line[i];
      if (std::isspace((unsigned char)ch)) {
        i++;
        continue;
      }
      if (ch == '#') break;
      if (ch == '\'' || ch == '"') {
        // quoted string: ends at a matching quote followed by white space or end of line
        size_t j = i + 1;
        while (j < line.size() && !(line[j] == ch && (j + 1 == line.size() || std::isspace((unsigned char)line[j + 1]))))
          j++;
        tok.push_back(line.substr(i + 1, j - i - 1));
        i = j + 1;
        continue;
      }
      size_t j = i;
      while (j < line.size() && !std::isspace((unsigned char)line[j])) j++;
      tok.push_back(line.substr(i, j - i));
      i = j;
    }
  }
  return tok;
}

struct Symop {
  double R[3][3] = {{0}};
  double t[3] = {0};
};

/* parse "x,y,z", "-x+1/2, y, -z", "1/2+x,-y,z" ... */
bool parseSymop(const std::string &op, Symop &s) {
  std::string t;
  for (char ch : op)
    if (!std::isspace((unsigned char)ch) && ch != '\'' && ch != '"') t += (char)std::tolower((unsigned char)ch);
  std::vector<std::string> parts;
  std::string cur;
  for (char ch : t) {
    if (ch == ',') {
      parts.push_back(cur);
      cur.clear();
    } else
      cur += ch;
  }
  parts.push_back(cur);
  if (parts.size() != 3) return false;
  for (int r = 0; r < 3; r++) {
    const std::string &p = parts[r];
    size_t i = 0;
    while (i < p.size()) {
      double sign = 1;
      while (i < p.size() && (p[i] == '+' || p[i] == '-')) {
        if (p[i] == '-') sign = -sign;
        i++;
      }
      if (i >= p.size()) break;
      if (p[i] == 'x' || p[i] == 'y' || p[i] == 'z') {
        s.R[r][p[i] - 'x'] += sign;
        i++;
      } else {
        // number or fraction, possibly followed by *x
        size_t j = i;
        while (j < p.size() && (std::isdigit((unsigned char)p[j]) || p[j] == '.' || p[j] == '/')) j++;
        std::string num = p.substr(i, j - i);
        double v;
        size_t slash = num.find('/');
        if (slash != std::string::npos)
          v = std::atof(num.substr(0, slash).c_str()) / std::atof(num.substr(slash + 1).c_str());
        else
          v = std::atof(num.c_str());
        i = j;
        if (i < p.size() && p[i] == '*') i++;
        if (i < p.size() && (p[i] == 'x' || p[i] == 'y' || p[i] == 'z')) {
          s.R[r][p[i] - 'x'] += sign * v;
          i++;
        } else
          s.t[r] += sign * v;
      }
    }
  }
  return true;
}

double wrap(double v) {
  v -= std::floor(v);
  if (v >= 1.0 - 1e-9) v = 0.0;
  return v;
}

}  // namespace

CifStructure parseCIF(const std::string &text) {
  CifStructure cs;
  std::vector<std::string> tok = tokenize(text);
  std::map<std::string, std::string> items;                       // single items
  std::map<std::string, std::vector<std::string>> loopColumns;    // loop columns by tag
  bool seenData = false;
  size_t i = 0;
  while (i < tok.size()) {
    const std::string &t = tok[i];
    std::string lt = lower(t);
    if (lt.compare(0, 5, "data_") == 0) {
      if (seenData) break;  // only the first data block
      seenData = true;
      cs.name = t.substr(5);
      i++;
    } else if (lt == "loop_") {
      std::vector<std::string> tags;
      i++;
      while (i < tok.size() && !tok[i].empty() && tok[i][0] == '_') tags.push_back(lower(tok[i++]));
      std::vector<std::vector<std::string>> cols(tags.size());
      size_t k = 0;
      while (i < tok.size() && (tok[i].empty() || tok[i][0] != '_') && lower(tok[i]) != "loop_" && lower(tok[i]).compare(0, 5, "data_") != 0) {
        if (!tags.empty()) cols[k % tags.size()].push_back(tok[i]);
        k++;
        i++;
      }
      for (size_t c = 0; c < tags.size(); c++) loopColumns[tags[c]] = cols[c];
    } else if (!t.empty() && t[0] == '_') {
      std::string tag = lt;
      i++;
      if (i < tok.size()) items[tag] = tok[i++];
    } else
      i++;
  }
  if (!seenData && items.empty()) {
    cs.error = "not a CIF file (no data block)";
    return cs;
  }
  auto item = [&](const char *tag) -> double {
    auto it = items.find(tag);
    return it == items.end() ? NAN : number(it->second);
  };
  cs.a = item("_cell_length_a");
  cs.b = item("_cell_length_b");
  cs.c = item("_cell_length_c");
  cs.alpha = item("_cell_angle_alpha");
  cs.beta = item("_cell_angle_beta");
  cs.gamma = item("_cell_angle_gamma");
  if (std::isnan(cs.alpha)) cs.alpha = 90;
  if (std::isnan(cs.beta)) cs.beta = 90;
  if (std::isnan(cs.gamma)) cs.gamma = 90;
  if (std::isnan(cs.a) || std::isnan(cs.b) || std::isnan(cs.c)) {
    cs.error = "cell lengths (_cell_length_a/b/c) missing";
    return cs;
  }
  auto f = items.find("_chemical_formula_sum");
  if (f != items.end()) cs.name = f->second;

  // lattice vectors
  const double d2r = 3.14159265358979323846 / 180.0;
  double ca = std::cos(cs.alpha * d2r), cb = std::cos(cs.beta * d2r), cg = std::cos(cs.gamma * d2r);
  double sg = std::sin(cs.gamma * d2r);
  cs.M[0][0] = cs.a;
  cs.M[1][0] = cs.b * cg;
  cs.M[1][1] = cs.b * sg;
  cs.M[2][0] = cs.c * cb;
  cs.M[2][1] = cs.c * (ca - cb * cg) / sg;
  double z2 = cs.c * cs.c - cs.M[2][0] * cs.M[2][0] - cs.M[2][1] * cs.M[2][1];
  cs.M[2][2] = z2 > 0 ? std::sqrt(z2) : 0;

  // symmetry operations
  std::vector<Symop> ops;
  for (const char *tag : {"_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz",
                          "_space_group_symop.operation_xyz"}) {
    auto it = loopColumns.find(tag);
    if (it == loopColumns.end()) {
      auto one = items.find(tag);
      if (one != items.end()) {
        Symop s;
        if (parseSymop(one->second, s)) ops.push_back(s);
      }
      continue;
    }
    for (const std::string &op : it->second) {
      Symop s;
      if (parseSymop(op, s)) ops.push_back(s);
    }
    if (!ops.empty()) break;
  }
  if (ops.empty()) {
    Symop id;
    id.R[0][0] = id.R[1][1] = id.R[2][2] = 1;
    ops.push_back(id);
  }
  cs.nSymops = (int)ops.size();

  // atom sites
  auto col = [&](std::initializer_list<const char *> tags) -> const std::vector<std::string> * {
    for (const char *t : tags) {
      auto it = loopColumns.find(t);
      if (it != loopColumns.end()) return &it->second;
    }
    return nullptr;
  };
  const std::vector<std::string> *X = col({"_atom_site_fract_x", "_atom_site.fract_x"});
  const std::vector<std::string> *Y = col({"_atom_site_fract_y", "_atom_site.fract_y"});
  const std::vector<std::string> *Z = col({"_atom_site_fract_z", "_atom_site.fract_z"});
  const std::vector<std::string> *type = col({"_atom_site_type_symbol", "_atom_site.type_symbol"});
  const std::vector<std::string> *label = col({"_atom_site_label", "_atom_site.label"});
  const std::vector<std::string> *occ = col({"_atom_site_occupancy", "_atom_site.occupancy"});
  const std::vector<std::string> *uiso = col({"_atom_site_u_iso_or_equiv", "_atom_site.u_iso_or_equiv"});
  const std::vector<std::string> *biso = col({"_atom_site_b_iso_or_equiv", "_atom_site.b_iso_or_equiv"});
  if (!X || !Y || !Z || (!type && !label)) {
    cs.error = "no atom sites with fractional coordinates (_atom_site_fract_x/y/z)";
    return cs;
  }
  // anisotropic displacement parameters: use the mean of U11, U22, U33 where Uiso is missing
  std::map<std::string, double> uAniso;
  const std::vector<std::string> *alabel = col({"_atom_site_aniso_label"});
  const std::vector<std::string> *u11 = col({"_atom_site_aniso_u_11"});
  const std::vector<std::string> *u22 = col({"_atom_site_aniso_u_22"});
  const std::vector<std::string> *u33 = col({"_atom_site_aniso_u_33"});
  if (alabel && u11 && u22 && u33)
    for (size_t k = 0; k < alabel->size() && k < u11->size() && k < u22->size() && k < u33->size(); k++)
      uAniso[(*alabel)[k]] = (number((*u11)[k]) + number((*u22)[k]) + number((*u33)[k])) / 3.0;

  const double tol = 1e-3;
  for (size_t k = 0; k < X->size(); k++) {
    CifAtom base;
    base.label = label && k < label->size() ? (*label)[k] : "";
    std::string sym = type && k < type->size() ? (*type)[k] : base.label;
    base.Znum = elementOf(sym, &base.q);
    if (base.Znum == 0 && label) base.Znum = elementOf(base.label, &base.q);
    if (base.Znum == 0) {
      cs.error = "unknown element in atom site '" + sym + "'";
      return cs;
    }
    double fx = number((*X)[k]), fy = number((*Y)[k]), fz = number((*Z)[k]);
    if (std::isnan(fx) || std::isnan(fy) || std::isnan(fz)) continue;
    double o = occ && k < occ->size() ? number((*occ)[k]) : NAN;
    base.occ = std::isnan(o) ? 1.0 : o;
    double B = NAN;
    if (uiso && k < uiso->size()) B = 8 * 3.14159265358979323846 * 3.14159265358979323846 * number((*uiso)[k]);
    if (std::isnan(B) && biso && k < biso->size()) B = number((*biso)[k]);
    if (std::isnan(B) && uAniso.count(base.label))
      B = 8 * 3.14159265358979323846 * 3.14159265358979323846 * uAniso[base.label];
    base.B = (std::isnan(B) || B <= 0) ? 0.5 : B;
    std::vector<CifAtom> mine;
    for (const Symop &s : ops) {
      CifAtom a = base;
      a.x = wrap(s.R[0][0] * fx + s.R[0][1] * fy + s.R[0][2] * fz + s.t[0]);
      a.y = wrap(s.R[1][0] * fx + s.R[1][1] * fy + s.R[1][2] * fz + s.t[1]);
      a.z = wrap(s.R[2][0] * fx + s.R[2][1] * fy + s.R[2][2] * fz + s.t[2]);
      bool dup = false;
      for (const CifAtom &b : mine) {
        double dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
        dx -= std::round(dx);
        dy -= std::round(dy);
        dz -= std::round(dz);
        if (std::fabs(dx) < tol && std::fabs(dy) < tol && std::fabs(dz) < tol) {
          dup = true;
          break;
        }
      }
      if (!dup) mine.push_back(a);
    }
    cs.atoms.insert(cs.atoms.end(), mine.begin(), mine.end());
  }
  if (cs.atoms.empty()) cs.error = "no atoms found";
  return cs;
}

CifStructure readCIF(const std::string &fileName) {
  std::ifstream in(fileName, std::ios::binary);
  if (!in) {
    CifStructure cs;
    cs.error = "cannot open " + fileName;
    return cs;
  }
  std::stringstream ss;
  ss << in.rdbuf();
  return parseCIF(ss.str());
}
