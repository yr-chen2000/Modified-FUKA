/*
 * Copyright 2022
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 *
 * Author: 
 * Samuel D. Tootle <tootle@itp.uni-frankfurt.de>
 * L. Jens Papenfort <papenfort@th.physik.uni-frankfurt.de>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#pragma once
#include <functional>

#include "kadath_bin_ns.hpp"
#include "Configurator/config_binary.hpp"
#include "bco_utilities.hpp"
#include "Solvers/bns_xcts/bns_separation_seed.hpp"

using namespace Kadath;
using bin_space_t = Space_bin_ns;

// importer (optional): replaces Scalar::import of the seven fields (not in the
// translated import), e.g. a version sharing the points out over MPI ranks when
// every rank calls this; root: prints and writes the result (the other callers
// run it on rank 0 only)
template<typename config_t>
int bns_xcts_regrid(config_t& bconfig, std::string output_fname,
                    const std::function<void(Scalar&, const Scalar&)>& importer = {}, bool root = true) {
  int exit_status = EXIT_SUCCESS;
  auto import_field = [&](Scalar& to, const Scalar& from) { if(importer) importer(to, from); else to.import(from); };

  //file containing KADATH fields must have same name as config file with only the extension being different
  std::string kadath_filename = bconfig.space_filename();
  if(!fs::exists(kadath_filename)) {
    std::cerr << "File: " << kadath_filename << " not found.\n\n";
    std::_Exit(EXIT_FAILURE);
  }

	FILE* fin = fopen(kadath_filename.c_str(), "r") ;
	bin_space_t old_space(fin) ;
  Scalar old_conf  (old_space, fin) ;
  Scalar old_lapse (old_space, fin) ;
  Vector old_shift (old_space, fin) ;
  Scalar old_logh  (old_space, fin) ;
  Scalar old_phi   (old_space, fin) ;

	fclose(fin) ;

  const std::array<int, 2> old_adapted_doms{old_space.ADAPTED1, old_space.ADAPTED2};
  const std::array<int, 2> old_nuc_doms{old_space.NS1, old_space.NS2};

  std::array<const Domain_shell_outer_adapted*, 2> old_outer_adapted;
  std::array<const Domain_shell_inner_adapted*, 2> old_inner_adapted;

  for(int i = 0; i < 2; ++i){
    int const d = old_adapted_doms[i];
    old_outer_adapted[i] = dynamic_cast<const Domain_shell_outer_adapted*>(old_space.get_domain(d));
    old_inner_adapted[i] = dynamic_cast<const Domain_shell_inner_adapted*>(old_space.get_domain(d+1));
  }

  int res = bconfig.set(BIN_RES);
  if((res % 2) == 0){
    if(root) std::cout << "New Resolution is invalid.  Must be odd (9,11,13,etc)" << std::endl;
    std::_Exit(EXIT_FAILURE);
  }
  int ndim = 3;
	int ndom = old_space.get_nbr_domains() ;
  
  if(root) std::cout << "Resolution of old space: "
    << old_space.get_domain(0)->get_nbr_points()(0) << " (r), "
    << old_space.get_domain(0)->get_nbr_points()(1) << " (theta), "
    << old_space.get_domain(0)->get_nbr_points()(2) << " (phi)" << std::endl;
  if(root) std::cout << "Resolution of new space: "
    << res << " (r), "
    << res << " (theta), "
    << res - 1 << " (phi)" << std::endl;

  int type_coloc = old_space.get_type_base();

  //start Update config vars
  std::array<double, 2> r_min;
  double r_max_tot = 0.;
  
	if(root) std::cout << "Rmin/max: " << std::endl;
  for(int i = 0; i < 2; ++i) {
    int const dom = old_adapted_doms[i];

    //array of {rmin, rmax}
    auto [ rmin, rmax ] = bco_utils::get_rmin_rmax(old_space, dom);
	  if(root) std::cout << rmin << " " << rmax << std::endl;

    bconfig.set(RIN , i) = 0.5 * rmin; // bconfig(RIN, i); //0.5 * rmin;
    bconfig.set(FIXED_R, i) = rmin;
    // the inner shells (n_inner_shells) are placed below RMID (set_NS_bounds):
    // RMID must follow the deformed surface, as in bhns_xcts_regrid, otherwise
    // they reach outside a tidally elongated star (rmin < isolated radius)
    bconfig.set(RMID, i) = rmin;

    r_max_tot = (rmax > r_max_tot) ? rmax : r_max_tot;
  }
  bconfig.set(ROUT, BCO1) = (bconfig(DIST) / 2. - r_max_tot) / 3. + r_max_tot;
  bconfig.set(ROUT, BCO2) = (bconfig(DIST) / 2. - r_max_tot) / 3. + r_max_tot;
  //end updating config vars

  //create old radius scalar field
  Scalar old_space_radius(old_space);
  old_space_radius.annule_hard();

  for(int d = 0; d < ndom; ++d){
    old_space_radius.set_domain(d) = old_space.get_domain(d)->get_radius();
  }

  //Get adapted domain radii
  for(int i = 0; i < 2; ++i) {
    int const dom = old_adapted_doms[i];
    old_space_radius.set_domain(dom)   = old_outer_adapted[i]->get_outer_radius();
    
  }
  old_space_radius.std_base();
  //end create old radius scalar fields

  std::vector<double> out_bounds(1+bconfig(OUTER_SHELLS));
  std::vector<double> NS1_bounds(3+bconfig(NINSHELLS,BCO1));
  std::vector<double> NS2_bounds(3+bconfig(NINSHELLS,BCO2));

  /*space needs to be able fixed to add shells*/
  for(int e = 0; e < out_bounds.size(); ++e)
    out_bounds[e] = bconfig(REXT) * (1. + e * 0.25);

  bco_utils::set_NS_bounds(NS1_bounds, bconfig, BCO1);
  bco_utils::set_NS_bounds(NS2_bounds, bconfig, BCO2);
  
  if(root) std::cout << "Bounds:" << std::endl;
  if(root) bco_utils::print_bounds("NS1", NS1_bounds);
  if(root) bco_utils::print_bounds("NS2", NS2_bounds);


  bin_space_t space (type_coloc, bconfig(DIST), NS1_bounds, NS2_bounds, out_bounds, res);
	ndom = space.get_nbr_domains() ;

  Base_tensor basis(space, CARTESIAN_BASIS);

  const std::array<int, 2> new_adapted_doms{space.ADAPTED1, space.ADAPTED2};
  const std::array<int, 2> new_nuc_doms{space.NS1, space.NS2};
  const std::array<double, 2> xc{space.get_domain(space.NS1)->get_center()(1), space.get_domain(space.NS2)->get_center()(1)};

  std::array<const Domain_shell_outer_adapted*, 2> new_outer_adapted;
  std::array<const Domain_shell_inner_adapted*, 2> new_inner_adapted;

  for(int i = 0; i < 2; ++i){
    auto& d = new_adapted_doms[i];
    new_outer_adapted[i] = dynamic_cast<const Domain_shell_outer_adapted*>(space.get_domain(d));
    new_inner_adapted[i] = dynamic_cast<const Domain_shell_inner_adapted*>(space.get_domain(d+1));
  }

  for(int i = 0; i < 2; ++i)
  {
		int const dom = old_adapted_doms[i];

    //Updated mapping for NS
    bco_utils::interp_adapted_mapping(new_inner_adapted[i], dom, old_space_radius);
    bco_utils::interp_adapted_mapping(new_outer_adapted[i], dom, old_space_radius);
    
    //interpolate old_phi field outside of the star for import
    bco_utils::update_adapted_field(old_phi, dom, dom+1, old_inner_adapted[i], INNER_BC);
	}

  if(root) std::cout << "xc1: " << xc[0] << std::endl;
  if(root) std::cout << "xc2: " << xc[1] << std::endl;

  //start Create new fields
  Scalar conf(space);
  conf = 1.;
	conf.std_base();

  Scalar lapse(space);
  lapse = 1.;
	lapse.std_base();

  Vector shift(space, CON, basis);
  for (int i = 1; i <= 3; i++)
    shift.set(i).annule_hard();
  shift.std_base();

  Scalar logh(space);
  logh.annule_hard();
	logh.std_base();

  Scalar phi(space);
  phi.annule_hard();
	phi.std_base();
  //end Create new fields

  //start Import fields
  if(bns_separation_seed::centers_changed(old_space, space)) {
    // A star centre moved (DIST changed): a plain import would read the old
    // fields at the wrong place. Translate each star with its centre instead,
    // and move the rotation axis with them.
    const double dcom = bns_separation_seed::mean_center_shift(old_space, space);
    if(root) std::cout << "Translated import: separation "
              << bns_separation_seed::separation(old_space) << " -> "
              << bns_separation_seed::separation(space)
              << ", NS1 centre " << bco_utils::get_center(old_space, old_space.NS1) << " -> "
              << bco_utils::get_center(space, space.NS1)
              << ", NS2 centre " << bco_utils::get_center(old_space, old_space.NS2) << " -> "
              << bco_utils::get_center(space, space.NS2)
              << ", COM shift " << dcom << std::endl;
    bconfig.set(COM) += dcom;
    bns_separation_seed::blend_fields(old_space, space, bconfig,
                                      old_conf, old_lapse, old_shift, old_logh, old_phi,
                                      conf, lapse, shift, logh, phi);
  } else {
  import_field(conf, old_conf);
  import_field(lapse, old_lapse);
  import_field(logh, old_logh);
  import_field(phi, old_phi);

  import_field(shift.set(1), old_shift(1));
  import_field(shift.set(2), old_shift(2));
  import_field(shift.set(3), old_shift(3));
  }
  //end Import fields

  //start - outside the stars: velocity potential zero, matter at its surface value
  // (log(h_cut), 0 without a cut)
  const double h_cut = bconfig.template eos<double>(HCUT, BCO1);
  const double logh_surf = (h_cut > 0.) ? std::log(h_cut) : 0.;
  auto vacuum = [&](int i) {
    phi.set_domain(i).annule_hard();
    if (logh_surf == 0.) logh.set_domain(i).annule_hard();
    else logh.set_domain(i) = logh_surf;
  };
  for(auto& dom : new_adapted_doms)
    vacuum(dom+1);
  for(int i = space.OUTER; i < ndom; ++i)
    vacuum(i);
  //end - outside the stars

  lapse.std_base();
  conf.std_base();
  logh.std_base();
  shift.std_base();
  phi.std_base();

  bconfig.set_filename(output_fname);
  if(root) bco_utils::save_to_file(space, bconfig, conf, lapse, shift, logh, phi);
  return exit_status;
}
