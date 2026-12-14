#pragma once
#include "scf_bhns_offgrid.hpp"
#include "scf_bhns_archive.hpp"
#include <sstream>
#include <unistd.h>

namespace bhns_check {
template <class Eos, class Field>
void write_samples(const Kadath::Space_bhns& sp, const Field& fields,
                   const Surface* surface, const Kadath::System_of_eqs& sys, const bhns_io::Arguments& args) {
  const auto curvature = sys.give_val_def("A");
  const auto velocity = sys.give_val_def("U");
  std::ifstream input(args.points);
  if (!input) throw std::runtime_error("cannot read Cartesian sample points");
  std::string tmp = args.csv.string() + ".tmp.XXXXXX";
  const int fd = mkstemp(tmp.data());
  if (fd < 0) throw std::runtime_error("cannot create sample output");
  close(fd);
  struct Temporary {
    std::filesystem::path path;
    ~Temporary() {
      std::error_code e;
      std::filesystem::remove(path, e);
    }
  } temporary{tmp};
  std::ofstream csv(tmp);
  csv.exceptions(std::ios::failbit | std::ios::badbit);
  csv << std::setprecision(17)
      << "x,y,z,region,psi,lapse,beta_x,beta_y,beta_z,H,phi,rho,pressure,"
         "U_x,U_y,U_z,K_xx,K_xy,K_xz,K_yy,K_yz,K_zz\n";
  std::string line;
  size_t n = 0;
  while (std::getline(input, line)) {
    const auto hash = line.find('#');
    if (hash != std::string::npos) line.resize(hash);
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream row(line);
    row >> std::ws;
    if (row.eof()) continue;
    Vec x;
    if (!(row >> x[0] >> x[1] >> x[2]) || !(row >> std::ws).eof() || !std::isfinite(dot(x, x)))
      throw std::runtime_error("expected three finite Cartesian coordinates");
    ++n;
    const auto location = locate(sp, x, surface);
    const auto& [d, q] = location;
    csv << x[0] << "," << x[1] << "," << x[2] << ",";
    if (d == sp.BH || d == sp.ADAPTEDBH) {
      csv << "excision";
      for (int j = 0; j < 18; ++j) csv << ",nan";
      csv << "\n";
      continue;
    }
    const auto a = physical_at(sp, fields, location);
    double rho = 0., pressure = 0.;
    if (a.fluid) {
      rho = EOS<Eos, DENSITY>::get(std::exp(a.H));
      pressure = EOS<Eos, PRESSURE>::get(std::exp(a.H));
    }
    csv << (a.fluid ? "star" : "vacuum") << "," << a.psi << "," << a.lapse;
    for (double b : a.beta) csv << "," << b;
    csv << "," << a.H << "," << a.phi << "," << rho << "," << pressure;
    for (int i = 1; i <= 3; ++i) csv << "," << (a.fluid ? interpolate(velocity(i), d, q) : 0.);
    for (int i = 1; i <= 3; ++i)
      for (int j = i; j <= 3; ++j)
        csv << "," << interpolate(curvature(i, j), d, q) / (a.psi * a.psi);
    csv << "\n";
  }
  if (input.bad() || !n) throw std::runtime_error("missing or unreadable sample points");
  csv.close();
  std::filesystem::create_hard_link(temporary.path, args.csv);
}
}  // namespace bhns_check
