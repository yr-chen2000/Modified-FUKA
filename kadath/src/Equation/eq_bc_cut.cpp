/*
    Boundary condition dealiased in the angular modes (Eq_bc_cut): the rows of the theta
    coefficients j >= ntheta - tcut and of the phi modes m > mcut carry a linear condition in
    place of the nonlinear one. This is a projected boundary condition, not a guarantee that
    nonlinear products evaluated on the original grid are alias-free. The two conditions are exported
    separately and the rows picked by mode. The selected rows constrain the raw coefficients
    of the linear expression, with Galerkin partner terms removed. Part of Kadath (GPL v3).
*/
#include "system_of_eqs.hpp"
#include "ope_eq.hpp"
#include "term_eq.hpp"
#include "scalar.hpp"
#include "tensor.hpp"
#include "adapted.hpp"
#include <stdexcept>
#include <string>
#include <vector>

namespace Kadath {
Eq_bc_cut::Eq_bc_cut(const Domain* zedom, int dd, int bb, Ope_eq* so, Ope_eq* lin, int tc, int mc) : Equation(zedom, dd, 2), bound(bb), tcut(tc), mcut(mc) {
	parts[0] = so ;
	parts[1] = lin ;
}

Eq_bc_cut::~Eq_bc_cut() {
}

namespace {
int mode_order(const Tensor& layout, const Array<int>& ind, int nd) {
  if (layout.get_valence() == 0 && layout.is_m_order_affected())
    return layout.get_parameters()->get_m_order();
  int order = 0;
  if (layout.get_valence() > 0 && layout.get_basis().get_basis(nd) == SPHERICAL_BASIS)
    for (int i = 0; i < layout.get_valence(); ++i) order += ind(i) != 1;
  return order;
}

// Removing only the partner coefficients from the linear expression makes
// its boundary export return raw angular coefficients (a_j rather than
// a_j - c*a_partner). Keep the partners where they have their own test row.
Tensor linear_modes(const Tensor& lin, const Tensor& layout, int nd) {
  Tensor result(lin);
  const Dim_array dims = layout.get_space().get_domain(nd)->get_nbr_coefs();
  for (int c = 0; c < result.get_n_comp(); ++c) {
    const Array<int> ind = result.indices(c);
    Val_domain& v = result.set(ind).set_domain(nd);
    if (v.check_if_zero()) continue;
    v.coef();
    const int kmin = 2 * mode_order(layout, ind, nd) + 2;
    const auto* theta = layout(ind)(nd).get_base().get_base_1d(1);
    Index p(dims);
    for (int k = 0; k < dims(2) - 1; ++k) {
      if (k == 1) continue;
      const int bt = (*theta)(k);
      const bool sine = bt == SIN_EVEN || bt == SIN_ODD;
      if (k < kmin + (sine ? 2 : 0)) continue;
      p.set(1) = bt == SIN_EVEN ? 1 : 0; p.set(2) = k;
      for (int i = 0; i < dims(0); ++i) { p.set(0) = i; v.set_coef(p) = 0.; }
    }
  }
  return result;
}

// Enumerate the angular test modes in export_tau_boundary order. Exporting a
// coefficient mask is incorrect: e.g. a COS_ODD Galerkin row subtracts j=0,
// so an entire selected phi mode with mask coefficients 1 would cancel to 0.
std::vector<char> selected_rows(const Tensor& layout, int nd, int tcut, int mcut,
                               int n_cmp, Array<int>** p_cmp) {
  const Domain* domain = layout.get_space().get_domain(nd);
  const auto* outer = dynamic_cast<const Domain_shell_outer_adapted*>(domain);
  if (!outer && !dynamic_cast<const Domain_shell_inner_adapted*>(domain))
    throw std::invalid_argument("Eq_bc_cut requires a 3D adapted shell");
  const Dim_array dims = domain->get_nbr_coefs();
  std::vector<char> selected;
  const int nc = n_cmp < 0 ? layout.get_n_comp() : n_cmp;
  for (int c = 0; c < nc; ++c) {
    const Array<int> ind = n_cmp < 0 ? layout.indices(c) : *p_cmp[c];
    const int kmin = 2 * mode_order(layout, ind, nd) + 2;
    const auto* theta = layout(ind)(nd).get_base().get_base_1d(1);
    for (int k = 0; k < dims(2) - 1; ++k) {
      if (k == 1 || (outer && outer->bc_mcut >= 0 && k / 2 > outer->bc_mcut)) continue;
      for (int j = 0; j < dims(1); ++j) {
        bool present;
        switch ((*theta)(k)) {
          case COS_EVEN: present = j < dims(1) - drop_cos_even_nyquist_n() && (k < kmin || j != 0); break;
          case COS_ODD: present = j < dims(1) - 1 && (k < kmin || j != 0); break;
          case SIN_EVEN: present = j > 0 && j < dims(1) - 1 && (k < kmin + 2 || j != 1); break;
          case SIN_ODD: present = j < dims(1) - 1 && (k < kmin + 2 || j != 0); break;
          default: throw std::invalid_argument("Eq_bc_cut: unsupported theta basis");
        }
        if (present) selected.push_back(j >= dims(1) - tcut || (mcut >= 0 && k / 2 > mcut));
      }
    }
  }
  return selected;
}
}

// the rows of one condition, exported into a fresh array (zero where the export writes nothing)
Array<double> Eq_bc_cut::rows (const Tensor& t) const {
	Array<double> r (n_cond_tot) ;
	r = 0. ;
	// Zero derivatives can have no basis or a generic scalar basis. They still
	// occupy the rows established by the value expression, including for vector
	// components with a different parity (e.g. a zero Cartesian z variation).
	bool bases_defined = true;
	for (int c = 0; c < t.get_n_comp(); ++c) bases_defined &= t(t.indices(c))(ndom).get_base().is_def();
	if (bases_defined) {
		const Array<int> count = dom->nbr_conditions_boundary(t, ndom, bound, n_cmp_used, p_cmp_used);
		if (count.get_size(0) != n_cond->get_size(0))
			throw std::invalid_argument("Eq_bc_cut: incompatible boundary components");
		for (int i = 0; i < count.get_size(0); ++i) {
			const Array<int> ind = n_cmp_used < 0 ? t.indices(i) : *p_cmp_used[i];
			if (t(ind)(ndom).check_if_zero()) continue;
			if (count(i) != (*n_cond)(i)) throw std::invalid_argument("Eq_bc_cut: incompatible boundary bases dom=" + std::to_string(ndom)
				+ " component=" + std::to_string(i) + " count=" + std::to_string(count(i)) + " expected=" + std::to_string((*n_cond)(i))
				+ " zero=" + std::to_string(t(ind)(ndom).check_if_zero()));
		}
	}
	int pos = 0 ;
	dom->export_tau_boundary (t, ndom, bound, r, pos, *n_cond, n_cmp_used, p_cmp_used) ;
	return r ;
}

// the rows of the full condition, those of the modes above the cut taken from the linear one:
// each condition is exported on its own (so the Galerkin combinations stay within one condition)
void Eq_bc_cut::merge (const Tensor& full, const Tensor& lin, const Tensor& layout, Array<double>& sec, int& pos_res) const {
	const Array<double> rf (rows(full)), rl (rows(linear_modes(lin, layout, ndom)));
	const auto selected = selected_rows(layout, ndom, tcut, mcut, n_cmp_used, p_cmp_used);
	if (selected.size() != static_cast<size_t>(n_cond_tot))
		throw std::runtime_error("Eq_bc_cut: boundary row enumeration mismatch");
	for (int i=0 ; i<n_cond_tot ; i++)
		sec.set(pos_res+i) = selected[i] ? rl(i) : rf(i) ;
	pos_res += n_cond_tot ;
}

void Eq_bc_cut::export_val(int& conte, Term_eq** residus, Array<double>& sec, int& pos_res) const {
	assert (residus[conte]->get_type_data()==TERM_T) ;
	assert (residus[conte+1]->get_type_data()==TERM_T) ;
	merge (residus[conte]->get_val_t(), residus[conte+1]->get_val_t(), residus[conte]->get_val_t(), sec, pos_res) ;
	conte += 2 ;
}

void Eq_bc_cut::export_der(int& conte, Term_eq** residus, Array<double>& sec, int& pos_res) const {
	assert (residus[conte]->get_type_data()==TERM_T) ;
	assert (residus[conte+1]->get_type_data()==TERM_T) ;
	merge (residus[conte]->get_der_t(), residus[conte+1]->get_der_t(), residus[conte]->get_val_t(), sec, pos_res) ;
	conte += 2 ;
}

Array<int> Eq_bc_cut::do_nbr_conditions (const Tensor& tt) const {
	return dom->nbr_conditions_boundary (tt, ndom, bound, n_cmp_used, p_cmp_used) ;
}

bool Eq_bc_cut::take_into_account (int target) const {
	return (target==ndom) ;
}
}
