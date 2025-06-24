//
// Created by Antonio Cicchella on 06/08/24.
//

#ifndef DECAY_CHAIN_H
#define DECAY_CHAIN_H
#include <vector>

double Delta_lambda_productory( const std::vector<double>& lambda, size_t i, size_t m, size_t j ) ;

double First_internal_Sum( const std::vector<double>& lambda, size_t m, size_t j, double time ) ;

double Lambda_productory ( const std::vector<double>& lambda, size_t m, size_t j );

double External_Sum( const std::vector<double>& lambda, const std::vector<double>& N_at_0, size_t j, double time ) ;

double N_at_T (const std::vector<double>& lambda, const std::vector<double>& N_at_0, double time, size_t i ) ;

double decay_const_lambda( double ) ;

double mean_life( double ) ;

void decay_const_array(const std::vector <double>& half_lifes, std::vector <double >& decay_constants ) ;

void decay_chain( double* & Exhausted_Nuclei, double* & New_Nuclei_Produced, std::vector<double> & Initial_N, const std::vector <double >& decay_constant, double time ) ;

#endif //DECAY_CHAIN_H
