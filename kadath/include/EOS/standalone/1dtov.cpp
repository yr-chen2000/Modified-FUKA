// Standalone TOV driver for the Margherita EOS framework.
//
// Select the EOS type by setting EOS_CASE below (or pass -DEOS_CASE=<n> to the
// compiler). All four EOS families are supported:
//   1  Cold_PWPoly    piecewise polytrope          (e.g. sly4.polytrope)
//   2  Cold_MITBag    analytic MIT bag quark star  (e.g. mit.bag)
//   3  Cold_Table     tabulated cold NS EOS        (e.g. SLy.lorene)
//   4  Cold_Table_QS  tabulated cold quark star    (e.g. SS3.lorene, QS.lorene)
//
// The quark-star cases (2 and 4) have a finite surface density: the pressure
// floors at a finite value at the stellar surface rather than dropping to zero.
// The TOV integrator in tov.hh detects this generically (see solve()).
#ifndef EOS_CASE
#define EOS_CASE 4
#endif

// PWPOLY_SETUP / MITBAG_SETUP give this standalone build its own single copy of
// the (non-template) static members of Cold_PWPoly and Cold_MITBag. The full
// FUKA build leaves these undefined and links them from src/Utilities/EOS/eos.cpp.
#define PWPOLY_SETUP
#define MITBAG_SETUP
#include "cold_pwpoly.hh"
#include "cold_pwpoly_implementation.hh"
#include "cold_mitbag.hh"
#include "cold_mitbag_implementation.hh"
#include "cold_table.hh"
#include "cold_table_implementation.hh"
#include "Margherita_EOS.h"
#include "setup_polytrope.cc"
#include "setup_mitbag.cc"
#include "setup_cold_table.cc"
#include "tov.hh"
#include <memory>

int main() {
  using namespace Kadath::Margherita;

#if EOS_CASE == 1
  using eos_t = Cold_PWPoly;
  Margherita_setup_polytrope("../../../eos/sly4.polytrope");
#elif EOS_CASE == 2
  using eos_t = Cold_MITBag;
  Margherita_setup_mitbag("../../../eos/mit.bag");
#elif EOS_CASE == 3
  using eos_t = Cold_Table;
  setup_Cold_Table("../../../eos/SLy.lorene", 2000);
#elif EOS_CASE == 4
  using eos_t = Cold_Table_QS;
  setup_Cold_Table("../../../eos/SS3.lorene", 2000);
#else
#error "Unknown EOS_CASE"
#endif

  auto tov = std::make_unique<MargheritaTOV<eos_t>>();
  // Solve for a target ADM mass by varying the central density.
  tov->solve_for_MADM(0.5);
  std::cout << *tov << std::endl;
  return 0;
}
