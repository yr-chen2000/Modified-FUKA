// Standalone TOV driver for the Margherita EOS framework.
//
// Select the EOS type by setting EOS_CASE below (or pass -DEOS_CASE=<n> to the
// compiler):
//   1  Cold_PWPoly    piecewise polytrope          (e.g. sly4.polytrope)
//   3  Cold_Table     tabulated cold NS EOS        (e.g. SLy.lorene)
//
// The TOV integrator in tov.hh detects the stellar surface generically (see solve()).
#ifndef EOS_CASE
#define EOS_CASE 3
#endif

// PWPOLY_SETUP gives this standalone build its own single copy of the (non-template)
// static members of Cold_PWPoly. The full FUKA build leaves these undefined and links
// them from src/Utilities/EOS/eos.cpp.
#define PWPOLY_SETUP
#include "cold_pwpoly.hh"
#include "cold_pwpoly_implementation.hh"
#include "cold_table.hh"
#include "cold_table_implementation.hh"
#include "Margherita_EOS.h"
#include "setup_polytrope.cc"
#include "setup_cold_table.cc"
#include "tov.hh"
#include <memory>

int main() {
  using namespace Kadath::Margherita;

#if EOS_CASE == 1
  using eos_t = Cold_PWPoly;
  Margherita_setup_polytrope("../../../eos/sly4.polytrope");
#elif EOS_CASE == 3
  using eos_t = Cold_Table;
  setup_Cold_Table("../../../eos/SLy.lorene", 2000);
#else
#error "Unknown EOS_CASE"
#endif

  auto tov = std::make_unique<MargheritaTOV<eos_t>>();
  // Solve for a target ADM mass by varying the central density.
  tov->solve_for_MADM(0.5);
  std::cout << *tov << std::endl;
  return 0;
}
