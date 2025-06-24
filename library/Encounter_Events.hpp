#pragma once
#ifndef ENCOUNTER_EVENTS_H
#define ENCOUNTER_EVENTS_H

#include <armadillo>
#include <gsl/gsl_rng.h>

void initial_conditions( std::array<double,3>& position, std::array<double,3>& initial_position, std::array<double, 3>& director_cosines, double &E_residual, double Energy, gsl_rng* rng ) ;

void Packet_init ( double &packet, double N_incidents ) ;


void Encounters_w ( double &N_el, double &N_abs, double &N_fis, double &N_bank, double &packet, double &Exhausted_N, const double N_incidents, double &fraction_of_N_incidents, double &New_N,  double P_fis, double P_abs, double P_el, int N, double &E_residual, double Energy, std::array<double,3> &position, std::array<double,3> &initial_position, std::array<double, 3>& director_cosines, const std::array<int, 6> & massnumbers, const std::array<int, 6>& Neutrons_Number, std::ofstream& file, gsl_rng* rng ) ;

bool Geometry_Checking( double &N_leaked, double &fraction_of_N_incidents, double N_incidents, double &packet, double &E_residual, double Energy, std::array<double, 3> & initial_position, std::array<double, 3>& position, std::array<double, 3> & director_cosines, const std::array<double, 3> &xsi, const std::string &geometrical_shape , gsl_rng* rng) ;

void Encounters_w( double &N_el, double &N_abs, double &N_fis, double &N_bank, double &packet, double* & Exhausted_Nuclei, double* &New_Nuclei_Produced, double& N_incidents, double& fraction_of_N_incidents, const arma::mat &Probability_Matrix, const std::array<int, 6> neutron_number, double &E_residual, double &Energy, std::array<double, 3>  &position, std::array<double, 3 > &initial_position, std::array<double, 3>& director_cosines, const std::array <int, 6> mass_number, std::ofstream &file, double random, std::vector<double> Encounter_Intervals, gsl_rng* rng ) ;

#endif