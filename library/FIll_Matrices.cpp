//
// Created by Antonio Cicchella on 04/08/24.
//

#include "FIll_Matrices.h"
#include <string>
#include <armadillo>
#include <NT_utility.h>
#include <gsl/gsl_rng.h>


void Fill_Mat( arma::mat & Matrice, std::array <std::string, 5>& elements, std::array <std::string, 4>& kind_of_reactions, std::string &directory, std::string &prefix, std::string &ending, double E_residual, gsl_rng* rng ) {
    for (int i = 0; i < elements.size(); i++)
    {
        for (int j = 0; j < kind_of_reactions.size(); j++)
        {
            std::string filename = directory + prefix + elements[i] + kind_of_reactions[j] + ending; // NOLINT(*-inefficient-string-concatenation)
            Matrice(i, j) = cross_section_from_file(filename, E_residual, rng);
        }
    }
};


void Fill_Array_by_Mat( arma::mat Matrice, std::array <double, 5>& Arr, size_t M, size_t N) {
     //Defining a function which fills arrays from matrices. In this particular case each array element is the sum of the rows elements of a matrix

    //Control line
    if( M != Arr.size()) {
        std::cerr << "Index out of range" << std::endl ;
    }
    for (int i = 0; i < M ; i++)
    {
        double dummy = 0;
        for (int j = 0; j < N ; j++)
        {
            dummy += Matrice(i, j);
        }
        Arr[i] = dummy;
    }
};


void FIll_Probability_Mat (arma::mat & Probability_Matrix, arma::mat X_sections, const std::array <double, 5> & total_X_sections, size_t M, size_t N  ) {
    for (int i = 0; i < M ; i++)
    {
        for (int j = 0; j < N ; j++)
        {
            double fraction_control_parameter = 0 ;
            if( total_X_sections[i] <= 0.00001 )  {
                double control_value = sqrt(std::acos(-1)/2);
                fraction_control_parameter = total_X_sections[i] + control_value;
            } else {
                fraction_control_parameter = total_X_sections[i] ;
            }

            Probability_Matrix(i, j) = X_sections(i, j) / fraction_control_parameter ;

        }
    }
}
