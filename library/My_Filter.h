//
// Created by Antonio Cicchella on 10/08/24.
//
#pragma once
#ifndef MY_FILTER_H
#define MY_FILTER_H
#include <vector>

void write_file( const std::vector <double>& x, const std::vector <double>& y, const std::vector <double>& z, const std::vector <double>& index, const std::vector <double>& emitted_neutrons, const std::array <double, 5>& Position_Intervals, std::vector <double>& x_new,  double Neutrons_from_fissions, std::string& filename, size_t j ) ;

void angular_and_position_filter( const std::vector <double> &x, const std::vector <double> &y, const std::vector <double> &z, const std::vector<double>& emitted_neutrons, double Neutrons_from_fissions , const std::vector<double> &index, std::string& filename ) ;

void Complete_Filter( double** Neutrons_from_fissions, size_t m, size_t n, std::string& filename, std::string& file_reduced) ;


void Filtered_DATA( std::string& filename, std::string& file_reduced, double** Neutrons_from_fissions ) ;


#endif //MY_FILTER_H
