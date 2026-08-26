//
// Created by Antonio Cicchella on 05/08/24.
//
#ifndef NEUTRON_TRANSPORT_W_H
#define NEUTRON_TRANSPORT_W_H
#include <array>
#include <gsl/gsl_rng.h>

void Neutron_Transport_w(double N_incidents, double Energy, std::array<double, 3> initial_position, int Iteration, double *&Exhausted_Nuclei, double *&New_Nuclei_Produced, int Primary_or_Secondary, gsl_rng* rng, int generation);

/*This version should work with parallelization in a different way*/
void Neutron_Transport_w(double N_incidents, double Energy, std::array<double, 3> initial_position, int Iteration, double *&Exhausted_Nuclei, double *&New_Nuclei_Produced, int Primary_or_Secondary, gsl_rng* rng, int generation, int WORLD_size);

void Secondary_Neutron_Transport_w( double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int& Iteration , int& Primary_or_Secondary, gsl_rng* rng ) ;

void Secondary_Neutron_Transport_w( double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int& Iteration , int& Primary_or_Secondary, gsl_rng* rng, int WORLD_size ) ;


#endif //NEUTRON_TRANSPORT_W_H
