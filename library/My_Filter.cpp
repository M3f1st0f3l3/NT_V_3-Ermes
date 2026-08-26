//
// Created by Antonio Cicchella on 10/08/24.
//

#include "My_Filter.h"
#include <vector>
#include <array>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
//#include <NT_functions.h>
//#include <NT_utility.h>
#include "constants.h"
#include "range.h"
#include "My_Vector_Operations.h"

// #define PI acos(-1)

void write_file( const std::vector <double>& x, const std::vector <double>& y, const std::vector <double>& z, const std::vector <double>& index, const std::vector <double>& emitted_neutrons, const std::array <double, 5>& Position_Intervals, std::vector <double>& x_new,  double Neutrons_from_fissions, std::string& filename, size_t j ) {


    std::vector <double> y_0_PiHalf ;
    std::vector <double> y_PiHalf_Pi ;
    std::vector <double> y_Pi_ThreeHalfPi ;
    std::vector <double> y_ThreeHalfPi_2Pi ;
    std::vector <double> z_0_PiHalf ;
    std::vector <double> z_PiHalf_Pi ;
    std::vector <double> z_Pi_ThreeHalfPi ;
    std::vector <double> z_ThreeHalfPi_2Pi ;
    std::vector <double> r ;
    std::vector <double> theta ;
    double x_mean = 0 ;
    //double r_mean = 0 ;
    //double theta_mean = 0 ;
    double y_mean = 0 ;
    double z_mean = 0 ;

    std::vector <double> sum (4, 0) ;

    for( size_t i = 0; i < index.size(); i++) {
        if( in_range(x[index[i]], Position_Intervals[j], Position_Intervals[j+1]) ) {
            x_new.emplace_back( x[index[i]] ) ;
            if( y[index[i]] >= 0 && z[index[i]] >= 0 ) {
                y_0_PiHalf.emplace_back(y[index[i]]) ;
                z_0_PiHalf.emplace_back(z[index[i]]) ;
                sum[0] += emitted_neutrons[index[i]] ;
            }

            if( y[index[i]] >= 0 && z[index[i]] < 0 ) {
                y_PiHalf_Pi.emplace_back(y[index[i]]) ;
                z_PiHalf_Pi.emplace_back(z[index[i]]) ;
                sum[1] += emitted_neutrons[index[i]] ;
            }

            if( y[index[i]] < 0 && z[index[i]] < 0 ) {
                y_Pi_ThreeHalfPi.emplace_back(y[index[i]]) ;
                z_Pi_ThreeHalfPi.emplace_back(z[index[i]]) ;
                sum[2] += emitted_neutrons[index[i]] ;
            }

            if( y[index[i]] < 0 && z[index[i]] >= 0 ) {
                y_ThreeHalfPi_2Pi.emplace_back(y[index[i]]) ;
                z_ThreeHalfPi_2Pi.emplace_back(z[index[i]]) ;
                sum[3] += emitted_neutrons[index[i]] ;
            }
        }
    }

    std::ofstream reduced_file(filename, std::ios::app ) ;
    //unrelate_vector( r, theta, y_0_PiHalf, z_0_PiHalf) ;
    x_mean = vector_mean( x_new ) ;
    //r_mean = vector_mean( r ) ;
    //theta_mean = vector_mean( theta ) ;
    y_mean = vector_mean( y_0_PiHalf ) ;
    z_mean = vector_mean( z_0_PiHalf ) ;

    if( sum[0] > 0 ) {

        //reduced_file << x_mean << " " << r_mean*sin( theta_mean ) << " " << r_mean*cos( theta_mean ) << " " << sum[0] << " " << Neutrons_from_fissions  << std::endl ;
        reduced_file << x_mean << " " << y_mean << " " << z_mean << " " << sum[0] << " " << Neutrons_from_fissions  << std::endl ;
    }

    /*y_mean = 0 ;
    z_mean = 0 ;
    unrelate_vector( r, theta, y_PiHalf_Pi, z_PiHalf_Pi ) ;
    r_mean = vector_mean( r ) ;
    theta_mean = vector_mean( theta ) */;
    y_mean = vector_mean( y_PiHalf_Pi ) ;
    z_mean = vector_mean( z_PiHalf_Pi ) ;

    if( sum[1] > 0 ) {
        //reduced_file << x_mean << " " << r_mean*sin( theta_mean ) << " " << r_mean*cos( theta_mean ) << " " << sum[1] << " " << Neutrons_from_fissions << std::endl ;
        reduced_file << x_mean << " " << y_mean << " " << z_mean << " " << sum[1] << " " << Neutrons_from_fissions  << std::endl ;
    }
    y_mean = 0 ;
    z_mean = 0 ;
    /*unrelate_vector( r, theta, y_Pi_ThreeHalfPi, z_Pi_ThreeHalfPi ) ;
    r_mean = vector_mean( r ) ;
    theta_mean = vector_mean( theta ) ;*/
    y_mean = vector_mean( y_Pi_ThreeHalfPi ) ;
    z_mean = vector_mean( z_Pi_ThreeHalfPi ) ;

    if ( sum[2] > 0 ) {
        //reduced_file << x_mean << " " << r_mean*sin( theta_mean ) << " " << r_mean*cos( theta_mean ) << " " << sum[2] << " " << Neutrons_from_fissions << std::endl ;
        reduced_file << x_mean << " " << y_mean << " " << z_mean << " " << sum[2] << " " << Neutrons_from_fissions  << std::endl ;
    }

    y_mean = 0 ;
    z_mean = 0 ;
    /*unrelate_vector( r, theta, y_ThreeHalfPi_2Pi, z_ThreeHalfPi_2Pi ) ;
    r_mean = vector_mean( r ) ;
    theta_mean = vector_mean( theta ) ;*/
    y_mean = vector_mean( y_ThreeHalfPi_2Pi ) ;
    z_mean = vector_mean( z_ThreeHalfPi_2Pi ) ;

    if ( sum[3] > 0 ) {
        //reduced_file << x_mean << " " << r_mean*sin( theta_mean ) << " " << r_mean*cos( theta_mean ) << " " << sum[3] << " " << Neutrons_from_fissions << std::endl ;
        reduced_file << x_mean << " " << y_mean << " " << z_mean << " " << sum[3] << " " << Neutrons_from_fissions  << std::endl ;
    }

    reduced_file.close() ;

}

void angular_and_position_filter( const std::vector <double> &x, const std::vector <double> &y, const std::vector <double> &z, const std::vector<double>& emitted_neutrons, double Neutrons_from_fissions , const std::vector<double> &index, std::string& filename ) {

    std::array<double, 5> Position_Intervals = {
        0,
        5 + 2.5,
        10 + 5,
        15 + 7.5,
        20 + 10
      } ; //in cm
    //The added numbers are written in this manner to remember the fact that my initial configurations starts from 20
    //and I'm tring new geometries

    std::vector <double> x_1 ;
    std::vector <double> x_2 ;
    std::vector <double> x_3 ;
    std::vector <double> x_4 ;

    write_file( x, y, z, index, emitted_neutrons, Position_Intervals, x_1, Neutrons_from_fissions, filename, 0 ) ;

    write_file( x, y, z, index, emitted_neutrons, Position_Intervals,  x_2,  Neutrons_from_fissions,filename, 1 ) ;

    write_file( x, y, z, index, emitted_neutrons, Position_Intervals,  x_3,  Neutrons_from_fissions,filename, 2 ) ;

    write_file( x, y, z, index, emitted_neutrons, Position_Intervals,  x_4,  Neutrons_from_fissions,filename, 3 ) ;


}

void Complete_Filter( double** Neutrons_from_fissions, size_t m, size_t n, std::string& filename, std::string& file_reduced) {

    std::fstream to_read(filename) ;
    std::vector<double> x ;
    std::vector<double> y ;
    std::vector<double> z ;
    std::vector<double> emitted_neutrons ;
    std::vector<double> Energy ;
    std::vector<double> mean_neutrons ;
    std::vector<double> index;
    std::string line ;

    while( std::getline(to_read, line) ) {
        std::stringstream ss(line) ;
        std::array <double, 6> dummies{} ;
        if( ss >> dummies[0] >> dummies[1] >> dummies[2] >> dummies[3] >> dummies[4] >> dummies[5] ){
            x.emplace_back(dummies[0]) ;
            y.emplace_back(dummies[1]) ;
            z.emplace_back(dummies[2]) ;
            emitted_neutrons.emplace_back(dummies[3]) ;
            mean_neutrons.emplace_back(dummies[5]) ;
        }
    }
    //std::cout << x.size() << std::endl ;
    index_from_vectors( mean_neutrons, index, Neutrons_from_fissions[m][n]) ;
    //std::cout << index.size() << std::endl;
    if( !index.empty() ) {
        angular_and_position_filter( x, y, z, emitted_neutrons, Neutrons_from_fissions[m][n], index, file_reduced ) ;
    }

}

void Filtered_DATA( std::string& filename, std::string& file_reduced, double** Neutrons_from_fissions ) {
    for ( size_t i = 0; i < 4; i++) {
        for( size_t j = 0;  j<  2; j++) {
            Complete_Filter( Neutrons_from_fissions, i, j, filename, file_reduced ) ;
            //std::cout << Neutrons_from_fissions[i][j] << " ";
        }

    }
}
