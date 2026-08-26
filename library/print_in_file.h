//Created by Antonio Cicchella the 27/12/24

#pragma once
#ifndef PRINT_IN_FILE_H
#define PRINT_IN_FILE_H

#include <armadillo>
#include <fstream>
#include <string>
#include <array>

void core_printing (std::ofstream& file, std::string& filename ) ;
void write_in_file(std::ofstream& file, size_t &index, std::array<double, 3> &positionx, double &Neutrons_produced, double &E_residual, double &mean_neutrons ) ;
void write_in_file(std::ofstream& file, size_t &index, std::array<double, 3> &position, double &Neutrons_produced, double &E_residual, double &mean_neutrons, const unsigned int reaction_channel_index ) ;
void write_in_file(std::ofstream&file, size_t &index, std::array<double, 3> &position, double &Neutrons_produced, std::pair<double,double> &coupled_energies, const unsigned int reaction_channel_index) ;
void print_Matrices( arma::mat & matrice ) ;

#endif
