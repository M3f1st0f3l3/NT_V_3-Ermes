//Created by Antonio Cicchella the 27/12/24

#pragma once
#ifndef PRINT_IN_FILE_H
#define PRINT_IN_FILE_H

#include <armadillo>
#include <fstream>
#include <string>

void core_printing (std::ofstream& file, std::string& filename ) ;
void print_Matrices( arma::mat & matrice ) ;

#endif