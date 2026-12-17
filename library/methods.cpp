#include <iostream>
#include <cmath>
#include <functional>

double Newton( double & a, double & b, std::function<double(double)> function , std::function< double (double)> derivative ) {
    double critic = 0.0 ;
    double minimum_k = a ;
    double precision = 1e-12 ;
    double x_k ; //This will be the point to update each time to find the function zeros
    while( function(minimum_k) > precision ){

        x_k = minimum_k - function(minimum_k)/derivative(minimum_k) ;
        if( x_k > b || x_k < a ){
            critic = minimum_k ;
            break;
        }        
        minimum_k = x_k ;
        critic = minimum_k ;
    }
    
    return critic ;
}