#include <iostream>
#include <string>
#include <fstream>
#include <sstream>
#include <methods.h>
#include <vector>
#include <functional>
#include "criticality.h"

double N_prod( int& Iteration, int& degree ) {
    double N = 0.0 ;
    std::string directory = "results/" ;
    std::string file_prefix = directory + "Positions/Position_of_fissions_" ;
    std::vector <std::string> files ;
    
    for( size_t j = 0; j < degree; j++ ){
        std::string dummy = file_prefix + std::to_string(Iteration) + "_" + std::to_string(j) ;
        files.emplace_back(dummy);
    }

    for( auto i : files ){
        std::ifstream file_to_read( i ) ;
        std::string line ;
        while( std::getline(file_to_read, line) ){
            std::stringstream ss(line) ;
            double dummy[6] ;
            if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4] >> dummy[5] ) {
                N += dummy[3] ;
            }
        }
    }
    return N ;
}

double criticality( int& Iteration, int& degree, double& N_incidtents ) {
    
    double critic = 0.0 ;
    double N_produced = N_prod( Iteration, degree ) ; 

    double production_rate = N_produced/N_incidtents ;
    auto polynomial = [degree, production_rate]( double k ){
        return ( std::pow(k, degree ) - k*(production_rate + 1) + production_rate ) ;
    } ;

    auto derivative = [degree, production_rate]( double k ){
        return ( ( degree )*std::pow(k, degree - 1 ) - production_rate - 1 ) ;
    } ;

    auto minimum =[degree, production_rate]( ) {
        auto fraction = (( production_rate + 1.0 )/( degree*1.0 )) ;
        return std::pow( fraction, 1/(degree*1.0 - 1.0) );
    };

    double lower_limit, upper_limit ;
    lower_limit = 0.0 ;
    if( minimum() > 1 ){
        upper_limit = 1.0 ;
    } else {
        upper_limit = minimum() ;
    }

    if( degree < 1 ){
        critic = 0.0 ;
    } else if( degree == 1 ){
        critic = production_rate ;
    } else if ( degree > 1 ){
        critic = Newton(lower_limit, upper_limit, polynomial, derivative ) ;
    }

    return critic ;
}