#pragma once
#ifndef NT_FUNCTIONS_H
#define NT_FUNCTIONS_H
#include <string>

double Number_of_targets(double target_mass, double massnumber, double abundance);

double MacroxSect(double density_cm3, double crossection);

int Number_of_rows(const std::string &Filename);

int raw_Number_of_rows(const std::string &Filename);

int Number_of_Columns(const std::string &Filename);

double NT_modulus_2D(double x, double y);

double random_cosinetheta() ;

double random_costheta_y(double costheta, double coin);

double random_costheta_z(double costheta_x, double coin);

double ac_volume(int i, double A, double B, double C);

double E_from_Max_Boltz(double T, double eta);

void fill_matrix(std::string &filename, double **a, int rows, int columns);

void fill_matrix(std::string &filename, double **a, int rows) ;

double fraction(double A);

double ac_Temperature(double mean_neutrons);


#endif