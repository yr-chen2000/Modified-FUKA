// Prepare one private run from a Boost INFO file. No spectral data are inputs.
#include <boost/property_tree/info_parser.hpp>
#include "../src/scf_bhns_archive.hpp"
#include <iostream>

namespace fs = std::filesystem;
using boost::property_tree::ptree;

bool enabled(const ptree& p, const std::string& key) {
  const auto value = p.get<std::string>(key);
  if (value == "on") return true;
  if (value == "off") return false;
  throw std::runtime_error(key + " must be on or off");
}

int main(int argc, char** argv) {
  try {
    if (argc != 4) throw std::runtime_error("usage: prepare_cold BINARY.info NEW_RUN PROJECT_EOS_DIR");
    const fs::path input = fs::canonical(argv[1]), run = fs::absolute(argv[2]);
    ptree p;
    boost::property_tree::read_info(input.string(), p);
    if (p.get<std::string>("binary.ns1.eostype") != "Cold_Table")
      throw std::runtime_error("the Test4 full-space solver requires Cold_Table");

    const int n = p.get<int>("binary.res");
    if (n < 5 || n % 2 == 0) throw std::runtime_error("binary.res must be odd and >= 5");
    for (const auto* key : {"binary.ns1.res", "binary.bh2.res"}) {
      const int co = p.get<int>(key);
      if (co < 9 || co % 2 == 0)
        throw std::runtime_error(std::string(key) + ": Stable starts at 9 and increases by 2");
    }

    // Share Test4's own target validation and angle convention.
    std::vector<std::string> tokens{"scf_tilted_bhns", "initbin.info",
                                    (run / "data.id").string(), "--chi-angles"};
    for (const auto* body : {"ns", "bh"}) {
      const auto& spin = p.get_child(std::string("tilted.") + body);
      for (const auto* key : {"chi", "theta_deg", "phi_deg"})
        tokens.push_back(spin.get<std::string>(key));
    }
    if (enabled(p, "tilted.vertical_balance")) tokens.emplace_back("--vertical-balance");
    tokens.emplace_back(enabled(p, "tilted.volume_mass") ? "--volume-mass" : "--collocation-mass");
    std::vector<char*> args;
    for (auto& token : tokens) args.push_back(token.data());
    bhns_io::arguments(static_cast<int>(args.size()), args.data());

    const fs::path requested = p.get<std::string>("binary.ns1.eosfile");
    if (requested.empty()) throw std::runtime_error("empty binary.ns1.eosfile");
    fs::path eos = input.parent_path() / requested;
    if (!fs::is_regular_file(eos) && !requested.has_parent_path()) {
      eos = input.parent_path() / "eos" / requested;
      if (!fs::is_regular_file(eos)) eos = fs::path(argv[3]) / requested;
    }
    eos = fs::canonical(eos);
    if (!fs::is_regular_file(eos)) throw std::runtime_error("expected a regular EOS table");

    if (!fs::create_directory(run)) throw std::runtime_error("run directory already exists: " + run.string());
    fs::create_directory(run / "eos");
    fs::copy_file(eos, run / "eos" / requested.filename());
    fs::copy_file(input, run / "request.info");
    // Stable solves positive spins about its z axis. The binary directions are
    // applied to the resulting fields on the native full-polar grid.
    p.put("binary.ns1.chi", p.get<std::string>("tilted.ns.chi"));
    p.put("binary.bh2.chi", p.get<std::string>("tilted.bh.chi"));
    const auto horizon = p.get_optional<double>("tilted.binary_excision_radius");
    if (horizon && (!std::isfinite(*horizon) || *horizon <= 0.))
      throw std::runtime_error("binary_excision_radius must be finite and positive");
    std::ofstream seed_flags(run / "seed.args");
    seed_flags.exceptions(std::ios::failbit | std::ios::badbit);
    seed_flags << "--rotate-isolated\nisolated.sources\n";
    if (horizon) seed_flags << "--binary-excision-radius\n" << std::setprecision(17) << *horizon << '\n';
    seed_flags.close();
    p.erase("tilted");
    p.put("binary.ns1.eosfile", requested.filename().string());
    p.put("sequence_controls.sequences", "on");
    p.put("sequence_controls.centralized_cos", "off");
    boost::property_tree::write_info((run / "cold.info").string(), p);
    std::ofstream flags;
    flags.exceptions(std::ios::failbit | std::ios::badbit);
    flags.open(run / "tilted.args");
    for (size_t i = 3; i < tokens.size(); ++i) flags << tokens[i] << '\n';
    flags.close();
    std::cout << "Fresh run " << run << "; EOS " << eos << "; binary N=" << n << '\n';
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
