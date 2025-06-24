//
// Created by Antonio Cicchella on 04/08/24.
//

#ifndef FILL_MATRICES_H
#define FILL_MATRICES_H
#include <armadillo>
#include <gsl/gsl_rng.h>

void Fill_Mat( arma::mat & Matrice, std::array <std::string, 5>& elements, std::array <std::string, 3>& kind_of_reactions, std::string &directory, std::string &prefix, std::string &ending, double E_residual, gsl_rng* rng );


void Fill_Array_by_Mat( arma::mat Matrice, std::array <double, 5>& Arr, size_t M, size_t N ) ;


void FIll_Probability_Mat (arma::mat & Probability_Matrix, arma::mat X_sections, const std::array <double, 5> & total_X_sections, size_t M, size_t N  ) ;


#endif //FILL_MATRICES_H
