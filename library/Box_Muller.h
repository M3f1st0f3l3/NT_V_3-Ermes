#pragma once
#ifndef BOX_MULLER_H
#define BOX_MULLER_H
#include<gsl/gsl_rng.h>

// Function declaration
double ac_box_muller( double sigma, gsl_rng* rng);

double ac_box_muller(double mean_value, double sigma, gsl_rng* rng ) ;

double ac_n_velocity ( double T, gsl_rng* rng ) ;

double ac_n_Kinetic_Energy( double T, gsl_rng* rng ) ;

#endif // BOX_MULLER_H