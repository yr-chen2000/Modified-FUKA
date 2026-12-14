#define PWPOLY_SETUP

#include "cold_mitbag.hh"
#include "cold_mitbag_implementation.hh"

#include "Margherita_EOS.h"
#include "margherita.hh"
#include <fstream>
#include <string>
#include <cmath>

namespace Kadath {
namespace Margherita {

inline void Margherita_setup_mitbag(std::string mitbag_file) {
  std::ifstream f(mitbag_file);

  if(!f.is_open()){
    std::cerr << "File: " << mitbag_file << " cannot be opened\n";
    std::_Exit(EXIT_FAILURE);
  }

  std::string descr;

  auto skip_comments = [&]() {
    auto peek_c = f.peek();
    while(peek_c == '#' || peek_c == '\n') {
      std::getline(f, descr, '\n');
      peek_c = f.peek();
    }
  };

  auto skip_and_grab = [&](auto& val) {
    skip_comments();
    f >> descr >> val;
  };

  // The first entry selects the form:
  //   Bag: B                          -> MIT bag model
  //   cs2: a, e_surface: e_s, h_surface: h_s  (geometrised) -> linear (Zdunik) EOS
  double first;
  skip_and_grab(first);
  // (the form is decided afresh at every init: a previous ZM or linear setup must not survive)
  Cold_MITBag::linear = false;
  Cold_MITBag::zm = false;

  if(descr == "cs2:") {
    Cold_MITBag::linear = true;
    Cold_MITBag::cs2 = first;
    skip_and_grab(Cold_MITBag::e_surface);
    skip_and_grab(Cold_MITBag::hmin);
    Cold_MITBag::rhomin = Cold_MITBag::e_surface / Cold_MITBag::hmin;

    #ifdef DEBUG
    printf("Linear quark EOS: cs2=%.15e, e_surface=%.15e, rhomin=%.15e, hmin=%.15e\n",
           Cold_MITBag::cs2, Cold_MITBag::e_surface, Cold_MITBag::rhomin, Cold_MITBag::hmin);
    #endif
    return;
  }

  Cold_MITBag::linear = false;
  Cold_MITBag::zm = false;
  Cold_MITBag::Bag = first;

  // Optional "lambda2: <lambda^2, geometrised energy density>" -> Zhang-Mann interacting quark matter
  skip_comments();
  const auto after_bag = f.tellg();
  std::string next;
  if((f >> next) && next == "lambda2:") {
    f >> Cold_MITBag::lambda2;
    if(!(Cold_MITBag::lambda2 > 0.)) {
      std::cerr << "lambda2 must be positive (omit it for the MIT bag model)\n";
      std::_Exit(EXIT_FAILURE);
    }
    Cold_MITBag::zm = true;
    Cold_MITBag::zm_a = 4.0 * Cold_MITBag::lambda2 / (9.0 * M_PI * M_PI);
    Cold_MITBag::zm_xs = -2.0 + std::sqrt(9.0 + 4.0 * Cold_MITBag::Bag / Cold_MITBag::zm_a);
    Cold_MITBag::hmin = 1.0;
    Cold_MITBag::rhomin = Cold_MITBag::zm_energy__x(Cold_MITBag::zm_xs);  // h_s = 1: rho_s = e_s

    #ifdef DEBUG
    printf("Zhang-Mann quark EOS: Bag=%.15e, lambda2=%.15e, x_s=%.15e, rhomin=%.15e\n",
           Cold_MITBag::Bag, Cold_MITBag::lambda2, Cold_MITBag::zm_xs, Cold_MITBag::rhomin);
    #endif
    return;
  }
  f.clear();
  f.seekg(after_bag);

  // Derive K and surface quantities from the bag constant
  Cold_MITBag::K = std::pow(1.0 / (256.0 * Cold_MITBag::Bag), 1.0 / 3.0);
  Cold_MITBag::rhomin = std::pow(Cold_MITBag::Bag / Cold_MITBag::K, 3.0 / 4.0);
  Cold_MITBag::hmin = 4.0 * Cold_MITBag::K * std::pow(Cold_MITBag::rhomin, 1.0 / 3.0);

  #ifdef DEBUG
  printf("MIT Bag Model: Bag=%.15e, K=%.15e, rhomin=%.15e, hmin=%.15e\n",
         Cold_MITBag::Bag, Cold_MITBag::K, Cold_MITBag::rhomin, Cold_MITBag::hmin);
  #endif
}

}
}
