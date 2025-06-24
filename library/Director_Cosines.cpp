//
// Created by Antonio Cicchella on 03/10/24.
//

#include "Director_Cosines.h"
#include <array>
#include <My_Vector_Operations.h>
#include <gsl/gsl_rng.h>

void found_director_cosines( std::array<double, 3 > & director_cosines, gsl_rng* rng ) {
   for( auto& eta : director_cosines ) {
       eta = 2*gsl_rng_uniform(rng) - 1 ;
   }
    double magnitude = Modulus( director_cosines ) ;
    for ( auto& i : director_cosines  ) {
        i /= magnitude ;
    }

}