// The residual of FUKA's TOTAL system (hydrostatic_equilibrium_stage, built verbatim) at the
// loaded state, the largest ones printed per equation (fuka_check).
#include <algorithm>
#include <iomanip>
#include <vector>
template<class eos_t, typename config_t, typename space_t>
int bns_xcts_solver<eos_t, config_t, space_t>::total_residual_check() {
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  int exit_status = EXIT_SUCCESS;

  // get central values of the logarithmic enthalpy
	double loghc1 = bco_utils::get_boundary_val(space.NS1, logh, INNER_BC);
	double loghc2 = bco_utils::get_boundary_val(space.NS2, logh, INNER_BC);

  update_fields(cfields, coord_vectors, {}, xo, xc1, xc2);

  // first stage, baryonic mass fixing but without explicit corrections to the linear momentum at infinty
  if(rank == 0) std::cout << "############################" << std::endl
                          << "Total with mass fixing, chi = "
                          << bconfig(CHI, BCO1) << "," << bconfig(CHI, BCO2)
                          << " and q = " << bconfig(Q) << std::endl
                          << "############################" << std::endl;

  update_fields(cfields, coord_vectors, {}, xo, xc1, xc2);
  // setup a system of equations
  System_of_eqs syst (space, 0, ndom-1);

  // the actual solution fields of the equations, i.e.
  // conformal factor, lapse, shift and (logarithmic) enthalpy
  // set this first before running syst_init()
  syst.add_var("H", logh);
  
  // populate all the boiler-plate constants, variables, and definitions
  syst_init(syst);

  // center of mass on the x-axis connecting both companions
  // and orbital angular frequency parameter
  // in this case, both are fixed by the two central force-balance
  // equations
  syst.add_var("xaxis" , bconfig(COM));
  syst.add_var("ome"   , bconfig(GOMEGA));

  // central (logarithmic) enthalpy is a variable, fixed by the baryonic mass integral
  syst.add_var("Hc1", loghc1);
  syst.add_var("Hc2", loghc2);

  // orbital rotation vector field, corrected by the "center of mass" shift
  syst.add_def("Morb^i = mg^i + xaxis * ey^i");
  
  // full shift vector field, incoporating the orbital part
  syst.add_def("B^i= bet^i + ome * Morb^i");

  // the actual equations, defined differently in the different domains
  for (int d=0; d<ndom; d++) {
    // if outside the stellar domains, without matter sources
    // resort to the source-free constraint equations
    // and set matter (and velocity potential) to zero
    if((d >= space.ADAPTED2+1) || d == space.ADAPTED1+1){
      if(!bconfig.control(COROT_BIN))
        syst.add_eq_full(d, "phi= 0");

      syst.add_eq_full(d, "H  = Hs");

      syst.add_def(d,"eqP     = D^i D_i P + A_ij * A^ij / P^7 / 8");
      syst.add_def(d,"eqNP    = D^i D_i NP - 7. / 8. * NP / P^8 * A_ij * A^ij");
      syst.add_def(d,"eqbet^i = D_j D^j bet^i + D^i D_j bet^j / 3. - 2. * A^ij * D_j Ntilde");

    }
    // in case of the domains harboring the two stars
    // define all derived matter related quantities
    // and enforce the transformed contraint equations (i.e. multiplied by p / rho)
    else {
      // 3-velocity and first integral of the Euler equation
      // in case of corotation
      if(bconfig.control(COROT_BIN)) {
        syst.add_def(d, "U^i    = B^i / N");
        syst.add_def(d, "Usquare= P^4 * U_i * U^i");
        syst.add_def(d, "Wsquare= 1 / (1 - Usquare)");
        syst.add_def(d, "W      = sqrt(Wsquare)");
        syst.add_def(d, "firstint = log(h * N / W)");
      }
      // 3-velocity, (approximate) first integral of the Euler equation
      // and velocity potential equation
      // in case of irrotational or spinning companions
      else {
        syst.add_def(d, "Wsquare= eta^i * eta_i / h^2 / P^4 + 1.");
        syst.add_def(d, "W      = sqrt(Wsquare)");
        syst.add_def(d, "U^i    = eta^i / P^4 / h / W");
        syst.add_def(d, "Usquare= P^4 * U_i * U^i");
        syst.add_def(d, "V^i    = N * U^i - B^i");
        syst.add_def(d, "firstint = log(h * N / W + D_i phi * V^i)");
        syst.add_def(d, "eqphi  = P^6 * W * V^i * D_i H + dHdlnrho * D_i (P^6 * W * V^i)");
      }
      // source terms and constraint equations
      // delta = p / rho regularization of the sources (eos_t::use_delta_regularization)
      if constexpr (eos_t::use_delta_regularization) {
        syst.add_def(d, "Etilde = press * h * Wsquare - press * delta");
        syst.add_def(d, "Stilde = 3 * press * delta + (Etilde + press * delta) * Usquare");
        syst.add_def(d, "ptilde^i = press * h * Wsquare * U^i");
        syst.add_def(d, "eqP    = delta * D^i D_i P + A_ij * A^ij / P^7 / 8 * delta + 4piG / 2. * P^5 * Etilde");
        syst.add_def(d, "eqNP   = delta * D^i D_i NP - 7. / 8. * NP / P^8 * delta * A_ij *A^ij "
                               "- 4piG / 2. * N * P^5 * (Etilde + 2. * Stilde)");
        syst.add_def(d, "eqbet^i= delta * D_j D^j bet^i + delta * D^i D_j bet^j / 3. "
                               "- 2. * delta * A^ij * D_j Ntilde - 4. * 4piG * N * P^4 * ptilde^i");
      } else {
        syst.add_def(d, "Etilde = rho * h * Wsquare - press");
        syst.add_def(d, "Stilde = 3 * press + (Etilde + press) * Usquare");
        syst.add_def(d, "ptilde^i = rho * h * Wsquare * U^i");
        syst.add_def(d, "eqP    = D^i D_i P + A_ij * A^ij / P^7 / 8 + 4piG / 2. * P^5 * Etilde");
        syst.add_def(d, "eqNP   = D^i D_i NP - 7. / 8. * NP / P^8 * A_ij *A^ij "
                               "- 4piG / 2. * N * P^5 * (Etilde + 2. * Stilde)");
        syst.add_def(d, "eqbet^i= D_j D^j bet^i + D^i D_j bet^j / 3. "
                               "- 2. * A^ij * D_j Ntilde - 4. * 4piG * N * P^4 * ptilde^i");
      }

      // baryonic mass volume integrant
      syst.add_def(d, "intMb  = P^6 * rho * W");
      // quasi-local ADM mass volume integrant
      syst.add_def(d, "intM   = - D_i D^i P * 2. / 4piG");

    }
  }
  // add equations to the system and demand continuity
  // along the normal of the domains
  space.add_eq(syst, "eqNP= 0", "N", "dn(N)");
  space.add_eq(syst, "eqP= 0", "P", "dn(P)");
  space.add_eq(syst, "eqbet^i= 0", "bet^i", "dn(bet^i)");

  // boundary conditions at infinity
  syst.add_eq_bc(ndom-1, OUTER_BC, "N=1");
  syst.add_eq_bc(ndom-1, OUTER_BC, "P=1");
  syst.add_eq_bc(ndom-1, OUTER_BC, "bet^i=0");

  // boundary conditions defining the boundary of the adapted domains, i.e. vanishing matter
  syst.add_eq_bc(space.ADAPTED1, OUTER_BC, "H = Hs");
  syst.add_eq_bc(space.ADAPTED2, OUTER_BC, "H = Hs");

  // in case of irrotational or spinning companions
  // solve also for the velocity potential
  if(!bconfig.control(COROT_BIN)) {
    // boundary conditions at the stellar surface,
    // i.e. where the velocity potential equation becomes
    // degenerate
    syst.add_eq_bc(space.ADAPTED1, OUTER_BC, "V^i * D_i H = 0");
    syst.add_eq_bc(space.ADAPTED2, OUTER_BC, "V^i * D_i H = 0");

    // add the equation and the matchings to the system
    // in case of the stellar domains
    for(int i = space.NS1; i < space.ADAPTED1; ++i) {
      syst.add_eq_vel_pot(i, 2, "eqphi = 0", "phi=0");
      syst.add_eq_matching(i, OUTER_BC, "phi");
      syst.add_eq_matching(i, OUTER_BC, "dn(phi)");
    }
    syst.add_eq_vel_pot(space.ADAPTED1, 2, "eqphi = 0", "phi=0");

    for(int i = space.NS2; i < space.ADAPTED2; ++i) {
      syst.add_eq_vel_pot(i, 2, "eqphi = 0", "phi=0");
      syst.add_eq_matching(i, OUTER_BC, "phi");
      syst.add_eq_matching(i, OUTER_BC, "dn(phi)");
    }
    syst.add_eq_vel_pot(space.ADAPTED2, 2, "eqphi = 0", "phi=0");

    // in case the frequency parameter of the star is not fixed by hand
    // solve for the given dimensionless spin through the quasi-local
    // spin surface integral
    if(std::isnan(bconfig.set(FIXED_BCOMEGA, BCO1)))
      space.add_eq_int_outer_sphere_one(syst, "integ(intS1) / Madm1 / Madm1 = chi1");

    if(std::isnan(bconfig.set(FIXED_BCOMEGA, BCO2)))
      space.add_eq_int_outer_sphere_two(syst, "integ(intS2) / Madm2 / Madm2 = chi2");
  }

  // force-balance equations at the center of each star
  // to fix the orbital frequency as well as the "center of mass"
  // (the latter can get very inaccurate in extreme configurations
  // with large residual linear momenta, for which the next stage is given)
  Index posori1 (space.get_domain(space.NS1)->get_nbr_points());
  syst.add_eq_val(space.NS1, "ex^i * D_i H", posori1);

  Index posori2 (space.get_domain(space.NS2)->get_nbr_points());
  syst.add_eq_val(space.NS2, "ex^i * D_i H", posori2);

  // add the first integral to get (approximate) hydrostatic equilibrium
  syst.add_eq_first_integral(space.NS1, space.ADAPTED1, "firstint", "H - Hc1");
  syst.add_eq_first_integral(space.NS2, space.ADAPTED2, "firstint", "H - Hc2");

  // fix the central enthalpy by baryonic mass volume integrals
  space.add_eq_int_volume(syst, space.NS1, space.ADAPTED1, "integvolume(intMb) = Mb1");
  space.add_eq_int_volume(syst, space.NS2, space.ADAPTED2, "integvolume(intMb) = Mb2");

  // compute a quasi-local approximation of the ADM component masses
  space.add_eq_int_volume(syst, space.NS1, space.ADAPTED1, "integvolume(intM) = qlMadm1");
  space.add_eq_int_volume(syst, space.NS2, space.ADAPTED2, "integvolume(intM) = qlMadm2");

  // print initial diagnostics
  if (rank==0)
    print_diagnostics(syst, 0, 0);

  Array<double> errs (syst.check_equations()) ;
  const auto& eqi = syst.get_eq_int_list() ;
  const auto& eql = syst.get_eq_list() ;
  const int nint = errs.get_size(0) - (int) eql.size() ;
  std::vector<std::pair<double, int>> order ;
  double mx = 0. ;
  for (int i=0 ; i<errs.get_size(0) ; i++) { order.emplace_back(errs(i), i) ; mx = std::max(mx, errs(i)) ; }
  std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first > b.first ; }) ;
  if (rank==0) {
    std::cout << "TOTALCHECK max residual " << std::setprecision(4) << mx << " over " << errs.get_size(0) << " equations" << std::endl ;
    for (int k=0 ; k<std::min<int>(30, (int) order.size()) ; k++) {
      const int i = order[k].second ;
      std::string name ;
      if (i < nint) { if (i < (int) eqi.size()) { auto [e, d, b] = eqi[i] ; name = e + " dom " + std::to_string(d) ; } else name = "eq_int " + std::to_string(i) ; }
      else { auto [e, d, b] = eql[i - nint] ; name = e + " dom " + std::to_string(d) + " bc " + std::to_string(b) ; }
      std::cout << "TOTALCHECK   " << std::setprecision(4) << order[k].first << "  " << name << std::endl ;
    }
  }
  return exit_status;
}
