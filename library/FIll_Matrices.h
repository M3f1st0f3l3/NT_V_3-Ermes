//
// Created by Antonio Cicchella on 04/08/24.
//
#pragma once
#ifndef FILL_MATRICES_H
#define FILL_MATRICES_H
#include <armadillo>
#include <gsl/gsl_rng.h>
#include <array>

template <std::size_t n, std::size_t m>
void Fill_Mat( arma::mat & Matrice, std::array <std::string, 5>& elements, std::array <std::string, 4>& kind_of_reactions, std::string &directory, std::string &prefix, std::string &ending, double E_residual, std::array<std::array<int,n >, m> &Indexes_Matrix, gsl_rng* rng ) {
    for (int i = 0; i < elements.size(); i++)
    {
        for (int j = 0; j < kind_of_reactions.size(); j++)
        {
            std::string filename = directory + prefix + elements[i] + kind_of_reactions[j] + ending; // NOLINT(*-inefficient-string-concatenation)
            Matrice(i, j) = cross_section_from_file(filename, E_residual, Indexes_Matrix[i][j], rng);
        }
    }
};


void Fill_Array_by_Mat( arma::mat Matrice, std::array <double, 5>& Arr, size_t M, size_t N ) ;


void FIll_Probability_Mat (arma::mat & Probability_Matrix, arma::mat X_sections, const std::array <double, 5> & total_X_sections, size_t M, size_t N  ) ;


#endif //FILL_MATRICES_H
