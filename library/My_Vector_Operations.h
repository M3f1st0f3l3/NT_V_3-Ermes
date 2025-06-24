//
// Created by Antonio Cicchella on 13/08/24.
//

#ifndef MY_VECTOR_OPERATIONS_H
#define MY_VECTOR_OPERATIONS_H
#include <vector>
#include <array>

void index_from_vectors(const std::vector<double>& mean_neutrons, std::vector<double>& index, const double Neutrons_from_fissions ) ;

double vector_mean( const std::vector <double>& vec ) ;

void unrelate_vector ( std::vector <double>& r, std::vector <double>& theta, const std::vector <double>& y, const std::vector <double>& z ) ;

void print_vector( const std::vector <double>& vector) ;

double Modulus( std::array <double, 3> & vector ) ;

void fill_pair_from_file ( std::vector < std::pair <double, double> >& to_fill, const std::string & file ) ;


#endif //MY_VECTOR_OPERATIONS_H
