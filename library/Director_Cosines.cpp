//
// Created by Antonio Cicchella on 03/10/24.
//

#include "Director_Cosines.h"
#include <array>
#include <My_Vector_Operations.h>
#include <gsl/gsl_rng.h>
#include <cmath>
#include <Box_Muller.h>

/*void found_director_cosines( std::array<double, 3 > &director_cosines, gsl_rng* rng ) {
   for( auto &eta : director_cosines ) {
       eta = 2*gsl_rng_uniform(rng) - 1 ;
   }
    double magnitude = Modulus( director_cosines ) ;
    for ( auto& i : director_cosines  ) {
        i /= magnitude ;
    }

}*/
//This new function has to take into account the fact that the function I was using is not sampling points with spherical simmetry but with 
//a cubic one. This would lead to asimmetry of point amongst the intersection of the cube side. 

//The most convenient way to do this is the direct sampling
//So I can do less call to random variables.
//The idea is that in an isotropic distribution I can write cos(\theta)= 2*U_1 - 1
//and phi = 2*U_2*PI. In this way I will be sampling directly on the unit sphere.


void found_director_cosines( std::array<double, 3 > &director_cosines, gsl_rng* rng ) {
   double U1 = 2*gsl_rng_uniform(rng)-1; //costheta
   double U2 = gsl_rng_uniform(rng); //phi
   director_cosines[0] = std::sqrt(1-U1*U1)*std::cos(2*std::acos(-1)*U2);
   director_cosines[1] = std::sqrt(1-U1*U1)*std::sin(2*std::acos(-1)*U2);
   director_cosines[2] = U1 ;

}

/*I need to do a test with gaussian distribution*/

/*void found_director_cosines( std::array<double, 3 > &director_cosines, gsl_rng* rng ) {
   for(auto &a: director_cosines){
      a = ac_box_muller(0,1,rng) ;
   }
   double M = Modulus(director_cosines) ;
   for(auto &a: director_cosines){
      a /= M ; 
   }
}*/
