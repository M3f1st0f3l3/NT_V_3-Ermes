//
// Created by Antonio Cicchella on 13/08/24.
//

#include "My_Vector_Operations.h"
#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include "constants.h"

// #define PI acos(-1)

void index_from_vectors(const std::vector<double>& mean_neutrons, std::vector<double>& index, const double Neutrons_from_fissions ) {
    int i = 0 ;
    while(i < mean_neutrons.size() ){
        double dummy = mean_neutrons[i] ;
        //std::cout << abs(dummy - Neutrons_from_fissions) << std::endl;
        if( std::abs((dummy - Neutrons_from_fissions)/dummy) < 0.001 ){
            index.emplace_back(i) ;
        }
        i++ ;
    }
}

double vector_mean( const std::vector <double>& vec ) {
    double mean = 0 ;
    if( vec.empty() ) {
        return 0 ;
    } else if ( !vec.empty()) {
        for( double i : vec ) {
            mean += i ;
        }
        mean = mean / vec.size() ;
    }
    return mean ;
}

void unrelate_vector ( std::vector <double>& r, std::vector <double>& theta, const std::vector <double>& y, const std::vector <double>& z ) {
    if( r.empty() && !theta.empty() ) {
        r.clear() ;
        theta.clear() ;
    }
    for( size_t i = 0; i < y.size() ; i++ ) {
        double dummy_1 = sqrt(y[i]*y[i] + z[i]*z[i]) ;
        double dummy_2 =  y[i] / z[i]  ;
        double infty = 1e14 ;
        r.emplace_back( dummy_1 ) ;

        if( abs(dummy_2) < infty ) {
            if( y[i] >= 0 && z[i] >= 0) {
                theta.emplace_back( atan(dummy_2) ) ;
            } else if ( y[i] < 0 && z[i] < 0) {
                theta.emplace_back( atan(dummy_2) + PI ) ;
            } else if ( y[i] >= 0 && z[i] < 0) {
                theta.emplace_back( atan(dummy_2) + PI ) ;
            } else if ( y[i] < 0 && z[i] >= 0) {
                theta.emplace_back( atan(dummy_2)  ) ;
            }

        }
        if( abs(dummy_2) > infty ) {
            if( y[i] >= 0 && z[i] >= 0) {
                theta.emplace_back( PI/2 ) ;
            }
            if( y[i] < 0 && z[i] < 0 ) {
                theta.emplace_back( PI/2 + PI ) ;
            }
        }
    }
}

void print_vector( const std::vector <double>& vector) {
    for(double i : vector) {
        std::cout << i << std::endl ;
    }
}

double Modulus(std::array <double, 3> & vector) {
    double magnitude = 0 ;
    for(size_t i = 0 ; i < vector.size(); i++ ) {
        magnitude += vector[i]*vector[i] ;
    }
    magnitude = sqrt(magnitude) ;
    return magnitude ;
}

void fill_pair_from_file ( std::vector < std::pair <double, double> >& to_fill, const std::string & file ) {
    std::ifstream reader(file) ;
    double first, second ;
    while( reader >> first >> second ) {
        to_fill.emplace_back( first, second ) ;
    }
}
