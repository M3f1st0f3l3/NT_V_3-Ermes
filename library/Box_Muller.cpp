#include "Box_Muller.h"
#include <cmath>
#include <gsl/gsl_rng.h>
#include "constants.h"

// #define Boltzmann_const 8.6173332621e-5 //in eV/K
// #define m_n 939.565378e6 // in eV/c^2
// #define PI acos(-1) //Just a way to define pi

//This method let us sample a normal distribution very rapidly using random variables within [0;1]
double ac_box_muller( double sigma, gsl_rng* rng ){
	double eta_1 = gsl_rng_uniform(rng) ;
	double eta_2 = gsl_rng_uniform(rng) ;
	double R = sqrt(-2.0*log(eta_1))*sigma*cos(2*PI*eta_2) ;
	return R ;
}

//This is for a normal distribution with std deviation sigma and mean value mu
double ac_box_muller(double mean_value, double sigma, gsl_rng* rng  ) {
	if(sigma < 0.0001) return 0 ;
	double eta_1 = gsl_rng_uniform(rng) ;
	double eta_2 = gsl_rng_uniform(rng) ;
	double R = sqrt(-2.0*log(eta_1))*sigma*cos(2*PI*eta_2) ;
	return (R + mean_value) ;
}

double ac_n_velocity ( double T, gsl_rng* rng ) {
	double sigma = sqrt( Boltzmann_const*T/m_n ) ;
	double V_i[3] ;

	double sum_of_squares = 0 ;

	for(double & i : V_i) {
		i = ac_box_muller( sigma, rng ) ;
		sum_of_squares += pow(i, 2) ;
	}

	double V = sqrt( sum_of_squares ) ;
	return V ;
}

double ac_n_Kinetic_Energy( double T, gsl_rng* rng ) {
	return 0.5*m_n*pow(ac_n_velocity(T, rng), 2) ;
}
