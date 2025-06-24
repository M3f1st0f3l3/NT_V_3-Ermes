#pragma once
#ifndef NT_UTILITY_H
#define NT_UTILITY_H
#include <gsl/gsl_rng.h>

void find_Maximum( const std::string& Filename) ;

void find_Minimum(const std::string& Filename) ;

int ac_approx( double N ) ;

int random_in_range( double  N ) ;

double cross_section_from_file( std::string &filename , double Energy_reference, gsl_rng* rng ) ;

bool even_or_odd( double number ) ;

bool divisibility( double number_to_divide, double divisor ) ;



#endif