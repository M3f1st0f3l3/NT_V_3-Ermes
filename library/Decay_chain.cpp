//
// Created by Antonio Cicchella on 06/08/24.
//

#include "Decay_chain.h"
#include <vector>
#include <cstdio>
#include <iostream>

enum isotopes {
   O16 = 0,
   Th232 = 1,
   Th233 = 2,
   Pa233 = 3,
   U233 = 4
};

double Delta_lambda_productory( const std::vector<double>& lambda, size_t k, size_t m, size_t j ){
  double Delta = 1 ;
  if( m < j && j <= lambda.size() ){
   for( size_t i = m; i <= j; i++){
     if( i != k ){
       Delta *= (lambda[i] - lambda[k]) ;
     }
   }
  }
  else{ printf("Out of index") ;}
  return Delta ;
}

double First_internal_Sum( const std::vector<double>& lambda, size_t m, size_t j, double time ) {
  double Sum = 0 ;
  for( size_t i = m ; i <= j ; i++ ) {
    Sum += exp(-lambda[i]*time )/Delta_lambda_productory( lambda, i, m, j ) ;
  }
  return Sum;
}

double Lambda_productory ( const std::vector<double>& lambda, size_t m, size_t j ) {
  double Productory = 1 ;
  if( j == 1 ) {
    Productory *= lambda[0] ;
  }
  if(j != 1) {
    for( size_t i = m; i < j ; i++ ) {
      Productory *=  lambda[i] ;
    }
  }

  return Productory ;
}

double External_Sum( const std::vector<double>& lambda, const std::vector<double>& N_at_0 , size_t j, double time ) {
  double Sum = 0 ;
  if( j == 1 ) {
    Sum += N_at_0[0]*Lambda_productory( lambda, 0, j )*First_internal_Sum( lambda, 0, j, time) ;
  }
  if( j != 1) {
    for( size_t m = 0; m < j; m++ ) {
      Sum += N_at_0[m]*Lambda_productory( lambda, m, j )*First_internal_Sum( lambda, m, j, time) ;
    }
  }
  return Sum ;
}

double N_at_T (const std::vector<double>& lambda, const std::vector<double>& N_at_0, double time, size_t i ) {
  double N_of_t = 0 ;
  if( i == 0 ) {
    N_of_t += N_at_0[0]*exp(-lambda[0]*time) ;
  }
  if( i == 1 ) {
    N_of_t += N_at_0[1]*exp(-lambda[1]*time) + External_Sum( lambda, N_at_0, i, time ) ;
  }
  if( i > 1 ) {
    double dummy = 0 ;
    for ( size_t j = 0; j < i; j++) {
      dummy += External_Sum( lambda, N_at_0, j, time ) ;
    }
    N_of_t +=  N_at_0[i]*exp(-lambda[i]*time) + dummy ;
  }
  
  if ( N_of_t > 0.01)
  {
    return N_of_t ;
  }
  return 0.0 ;
}

double decay_const_lambda( double mean_life ) {
  return 1 / mean_life ;
}

double mean_life(double half_life) {
  return half_life/log(2) ;
}

void decay_const_array( const std::vector <double>& half_lifes, std::vector <double >& decay_constants ) {
  size_t lenght = half_lifes.size();
  std::vector <double> Mean_Life(lenght) ;
  for( size_t i = 0; i < lenght; i++ ) {
    Mean_Life[i] = mean_life( half_lifes[i] ) ;
    decay_constants[i] = decay_const_lambda( Mean_Life[i] ) ;
  }
}

void decay_chain( double* & Exhausted_Nuclei, double* & New_Nuclei_Produced, std::vector<double> & Initial_N, const std::vector <double >& decay_constant, double time ) {

  std::array<double, 2> Nuclei_beta_decay = {} ;

  Nuclei_beta_decay[0] = N_at_T( decay_constant, Initial_N, time, 0) ;
  Nuclei_beta_decay[1] = N_at_T( decay_constant, Initial_N, time, 1) ;

  New_Nuclei_Produced[Th233] = Nuclei_beta_decay[0] ;
  New_Nuclei_Produced[Pa233] = Nuclei_beta_decay[1] ;

  New_Nuclei_Produced[U233] = std::abs(Initial_N[0] + Initial_N[1] - Nuclei_beta_decay[1] - Nuclei_beta_decay[0]) ;

}