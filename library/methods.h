//Created on 23/12/24 by Antonio Cicchella

#pragma once
#ifndef METHODS_H
#define METHODS_H 
#include <functional>
#include <cmath>

double Newton( double & a, double & b, std::function <double (double)> function , std::function <double (double)> derivative ) ;
/*
    a: lower limit of the interval in which you want to evaluate the point where the function = 0
    b: upper limit ...
    function: function to evaluate the zero of
    derivative: derivative of the function 
*/
#endif