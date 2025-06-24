//
// Created by Antonio Cicchella on 30/09/24.
//

#ifndef BEAM_AND_WAIT_H
#define BEAM_AND_WAIT_H

#include <vector>
#include <array>
#include <gsl/gsl_rng.h>

void Beam_on_Target( double & Number_of_particles, double & time_counter, double time_beam, double Energy, double interval_length, int WORLD_rank, std::array <double, 3> initial_position,  std::vector <double> & decay_const, double* & New_Nuclei_Produced, double* & Exhausted_Nuclei, int& Iteration, int& Primary_or_Secondary, std::vector <double> & Initial_N, gsl_rng* rng ) ;

void Beam_on_Target( double & Number_of_particles, double & time_counter, double initial_time, double time_beam, double Energy, double interval_length, int WORLD_rank, std::array <double, 3> initial_position,  std::vector <double> & decay_const, double* & New_Nuclei_Produced, double* & Exhausted_Nuclei, int& Iteration, int& Primary_or_Secondary, std::vector <double> & Initial_N , gsl_rng* rng) ;

void Wait_T ( double interval_length, double& time_counter, double time_to_wait, double* & Exhausted_Nuclei, double* & New_Nuclei_Produced, std::vector <double> & decay_const, int WORLD_rank ) ;

#endif //BEAM_AND_WAIT_H
