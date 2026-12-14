#pragma once
#include "scf_bhns_spin.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>  // mkdtemp
#include <vector>

namespace bhns_io {
namespace fs = std::filesystem;
using Spin = std::array<double, 6>;
struct Orbit {
  int archive_version = 2;
  double ax = 0., ay = 0., vz = 0., bernoulli = 0., orbital = 0.;
  Spin omega{};
  bool equilibrium = true, interpolant_continuity = true, vertical_balance = false;
  bool initial_guess = false;
  double orbital_x = 0.;
  std::optional<double> volume_mass_shift;
  int dropped_theta_modes = 0;
  std::optional<Spin> chi;
  std::array<double, 3> center{};
};
inline double number(std::istream& f) {
  double x;
  if (!(f >> x) || !std::isfinite(x)) throw std::runtime_error("invalid number in ID metadata");
  return x;
}
inline Orbit read_orbit(const fs::path& file) {
  std::ifstream f(file);
  std::string magic, mode;
  int version = 0;
  if (!(f >> magic >> version) || magic != "SCF_TILTED_BHNS" || (version != 1 && version != 2))
    throw std::runtime_error("unsupported or incomplete tilted BHNS archive");
  Orbit a;
  a.archive_version = version;
  a.interpolant_continuity = false;  // Original archives used (dp/drho)/h.
  a.ax = number(f);
  a.ay = number(f);
  a.vz = number(f);
  for (double& w : a.omega) w = number(f);
  f >> mode;
  if (mode == "equilibrium") {
    a.bernoulli = number(f);
    a.orbital = number(f);
  } else if (mode == "fixed-profile")
    a.equilibrium = false;
  else
    throw std::runtime_error("invalid stellar model in ID metadata");
  while (f >> mode) {
    if (mode == "chi" && !a.chi) {
      a.chi.emplace();
      for (double& v : *a.chi) v = number(f);
      for (double& c : a.center) c = number(f);
    } else if (mode == "interpolant_continuity" && a.equilibrium && !a.interpolant_continuity) {
      a.interpolant_continuity = true;
    } else if (mode == "orbital_x" && a.equilibrium && !a.vertical_balance) {
      a.vertical_balance = true;
      a.orbital_x = number(f);
    } else if (mode == "volume_mass_v1" && a.equilibrium && !a.volume_mass_shift) {
      a.volume_mass_shift = number(f);
    } else if (mode == "initial_guess" && !a.equilibrium && !a.initial_guess) {
      a.initial_guess = true;
    } else if (mode == "dropped_theta_modes") {
      if (!(f >> a.dropped_theta_modes) || a.dropped_theta_modes < 0)
        throw std::runtime_error("invalid angular truncation");
    } else
      throw std::runtime_error("unexpected ID metadata");
  }
  return a;
}
inline void write_orbit(const fs::path& file, const Orbit& a) {
  std::ofstream f(file);
  f.exceptions(std::ios::failbit | std::ios::badbit);
  f << std::setprecision(17) << "SCF_TILTED_BHNS 2\n" << a.ax << " " << a.ay << " " << a.vz << "\n";
  for (double w : a.omega) f << w << " ";
  if (a.equilibrium)
    f << "\nequilibrium " << a.bernoulli << " " << a.orbital << "\n";
  else
    f << "\nfixed-profile\n";
  if (a.chi) {
    f << "chi";
    for (double w : *a.chi) f << " " << w;
    for (double c : a.center) f << " " << c;
    f << "\n";
  }
  if (a.initial_guess) f << "initial_guess\n";
  if (a.equilibrium && a.interpolant_continuity) f << "interpolant_continuity\n";
  if (a.vertical_balance) f << "orbital_x " << a.orbital_x << "\n";
  if (a.volume_mass_shift) f << "volume_mass_v1 " << *a.volume_mass_shift << "\n";
  f.close();
}
struct Arguments {
  fs::path config, bundle, points, csv;
  fs::path fixed_profile_input, isolated_sources;
  std::optional<std::array<double, 2>> check_radii;
  std::optional<double> binary_excision_radius;
  Orbit state;
  bool reading = false;
};
inline Arguments arguments(int argc, char** argv) {
  const std::string usage =
      "scf_tilted_bhns seed.info output.id --chi-angles NS_mag NS_theta_deg NS_phi_deg BH_mag BH_theta_deg BH_phi_deg [options]\n"
      "scf_tilted_bhns seed.info output.id NSx NSy NSz BHx BHy BHz [--chi] [options]\n"
      "Both solve modes accept [--fixed-profile | --vertical-balance] [--volume-mass | --collocation-mass] [--legacy-continuity]\n"
      "The cold fixed-profile stage accepts --rotate-isolated isolated.sources [--binary-excision-radius R].\n"
      "For a free-surface solve the input may also be a native fixed-profile archive.\n"
      "scf_tilted_bhns output.id --check [R_NS R_BH]\nscf_tilted_bhns output.id --sample points.txt fields.csv";
  Arguments a;
  const bool check = (argc == 3 || argc == 5) && std::string(argv[2]) == "--check";
  if (check || (argc == 5 && std::string(argv[2]) == "--sample")) {
    a.reading = true;
    a.bundle = argv[1];
    a.config = a.bundle / "seed.info";
    a.state = read_orbit(a.bundle / "orbit");
    if (argc == 5 && check) {
      a.check_radii.emplace();
      for (int i = 0; i < 2; ++i) {
        const std::string arg = argv[3 + i];
        size_t end = 0;
        const double radius = std::stod(arg, &end);
        if (end != arg.size() || !std::isfinite(radius) || radius <= 0.)
          throw std::runtime_error("expected positive finite Cartesian sampling radii");
        (*a.check_radii)[i] = radius;
      }
    } else if (argc == 5) {
      a.points = argv[3];
      a.csv = argv[4];
      if (fs::exists(a.csv)) throw std::runtime_error("sample output exists");
    }
    return a;
  }
  if (argc < 9) throw std::runtime_error(usage);
  a.config = argv[1];
  a.bundle = argv[2];
  if (fs::exists(a.bundle)) throw std::runtime_error("output ID directory already exists");
  Spin inputs{};
  size_t count = 0;
  bool chi_components = false, chi_angles = false, collocation_mass = false;
  for (int i = 3; i < argc; ++i) {
    const std::string flag = argv[i];
    if (flag == "--chi")
      chi_components = true;
    else if (flag == "--chi-angles")
      chi_angles = true;
    else if (flag == "--vertical-balance")
      a.state.vertical_balance = true;
    else if (flag == "--volume-mass")
      a.state.volume_mass_shift = 0.;
    else if (flag == "--collocation-mass")
      collocation_mass = true;
    else if (flag == "--legacy-continuity")
      a.state.interpolant_continuity = false;
    else if (flag == "--rotate-isolated") {
      if (++i == argc || !a.isolated_sources.empty()) throw std::runtime_error(usage);
      a.isolated_sources = argv[i];
    } else if (flag == "--binary-excision-radius") {
      if (++i == argc || a.binary_excision_radius) throw std::runtime_error(usage);
      std::istringstream value(argv[i]);
      const auto radius = number(value);
      if (radius <= 0. || !(value >> std::ws).eof()) throw std::runtime_error("invalid binary excision radius");
      a.binary_excision_radius = radius;
    } else if (flag == "--fixed-profile")
      a.state.equilibrium = false;
    else if (flag != "--equilibrium") {
      if (flag.compare(0, 2, "--") == 0 || count == inputs.size()) throw std::runtime_error(usage);
      size_t end = 0;
      const double value = std::stod(flag, &end);
      if (end != flag.size() || !std::isfinite(value)) throw std::runtime_error("invalid spin argument");
      inputs[count++] = value;
    }
  }
  if (count != inputs.size()) throw std::runtime_error(usage);
  if (chi_components && chi_angles) throw std::runtime_error("choose either --chi or --chi-angles");
  if (chi_angles) {
    if (inputs[3] >= 1.) throw std::runtime_error("black-hole target requires |chi| < 1");
    a.state.chi.emplace();
    for (size_t i : {0u, 3u}) {
      const auto chi = bhns_spin::cartesian({inputs[i], inputs[i + 1], inputs[i + 2]});
      std::copy(chi.begin(), chi.end(), a.state.chi->begin() + i);
    }
  } else if (chi_components) {
    a.state.chi = inputs;
  } else {
    a.state.omega = inputs;
  }
  if (a.state.vertical_balance && !a.state.equilibrium) throw std::runtime_error("vertical balance requires a free surface");
  if (a.state.volume_mass_shift && !a.state.equilibrium) throw std::runtime_error("volume mass control requires a free surface");
  if (a.state.volume_mass_shift && collocation_mass) throw std::runtime_error("choose one stellar mass quadrature");
  if (a.state.equilibrium && !collocation_mass) a.state.volume_mass_shift = 0.;
  if (a.binary_excision_radius && a.isolated_sources.empty()) throw std::runtime_error("excision override requires isolated input");
  if (!a.isolated_sources.empty() && (!a.state.chi || a.state.equilibrium || fs::is_directory(a.config)))
    throw std::runtime_error("rotated isolated input requires a fresh fixed-profile solve with spin targets");
  if (fs::is_directory(a.config)) {
    const auto fixed = read_orbit(a.config / "orbit");
    if (!a.state.equilibrium || fixed.equilibrium || fixed.initial_guess || fixed.archive_version != 2)
      throw std::runtime_error("expected a native fixed-profile archive as the initial guess for a free surface");
    a.fixed_profile_input = a.config;
    a.config /= "seed.info";
    a.state.ax = fixed.ax;
    a.state.ay = fixed.ay;
    a.state.vz = fixed.vz;
    a.state.center = fixed.center;
    // If angular velocities are prescribed, retain the new prescribed values.
    if (a.state.chi) a.state.omega = fixed.omega;
  }
  return a;
}

// Publish the directory only after all fields, metadata and EOS have closed.
template <class Writer>
void save(const Arguments& args, const fs::path& eos, const Orbit& orbit, Writer fields) {
  std::string name = args.bundle.string() + ".tmp.XXXXXX";
  if (!mkdtemp(name.data()))
    throw std::runtime_error("cannot create staging directory for " + args.bundle.string());
  const fs::path tmp(name);
  try {
    fs::copy_file(args.config, tmp / "seed.info");
    fs::copy_file(eos, tmp / "eos.table");
    write_orbit(tmp / "orbit", orbit);
    FILE* f = std::fopen((tmp / "fields.dat").c_str(), "wb");
    if (!f) throw std::runtime_error("cannot open field output");
    try {
      fields(f);
    } catch (...) {
      std::fclose(f);
      throw;
    }
    bool bad = std::ferror(f);
    if (std::fclose(f) || bad) throw std::runtime_error("writing the spectral data failed");
    if (fs::exists(args.bundle)) throw std::runtime_error("output ID directory already exists");
    fs::rename(tmp, args.bundle);
  } catch (...) {
    std::error_code ec;
    fs::remove_all(tmp, ec);
    throw;
  }
}
}  // namespace bhns_io
