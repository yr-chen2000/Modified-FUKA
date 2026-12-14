/*
    Copyright 2017 Philippe Grandclement

    This file is part of Kadath.

    Kadath is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Kadath is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Kadath.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef __HEADCPP_HPP_
#define __HEADCPP_HPP_

#include <iomanip>
#include <iostream>
#include <fstream>
#include <typeinfo>
#include <cmath>
#include "stdlib.h"
#define PRECISION 1e-14

using namespace std ;

namespace Kadath {
/// KADATH_DROP_COS_EVEN_NYQUIST=1: the highest cos-even theta coefficient of 3-d spherical
/// domains is no longer a degree of freedom (as already the case for the three other
/// theta bases); its equations are dropped and the transform zeroes it.
bool drop_cos_even_nyquist() ;
int drop_cos_even_nyquist_n() ;   ///< number of dropped cos-even theta modes (0 = feature off)

  using std::cos ;
  using std::sin ;
  using std::sqrt ;
  using std::pow ;

  using std::log10 ;
  using std::log ;
  using std::exp ;
  using std::acos ;
  using std::asin ;

  using std::abs ;
  using std::fabs ;
  using std::max ;
  using std::min ;

  using std::cos;
  using std::sin;
  using std::tan ;
  using std::atan ;
  using std::atanh ; 
  using std::cosh;
  using std::sinh;

}
#endif
