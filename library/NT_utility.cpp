#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include "NT_functions.h"
#include "NT_utility.h"
#include <Box_Muller.h>
#include <cmath>
#include <vector>
#include <tuple>
#include <CrossSectionManager.h>
#include <DATA.h>
#include <path.h>
#include <gsl/gsl_rng.h>
//Here i want to define some functions that do certain operations, like finding the maximum and minimum in a file and so on
void find_Maximum(const std::string &Filename){

  std::ifstream inputFile(Filename);

  //if (!inputFile.is_open()) {
    // std::cout << "Error: Unable to open the file!\n";

     //return 1; // Return error code
  //}

  int rows_number = Number_of_rows(Filename);
  //We define the arrays that will store our data
  auto* X_value = new double [ rows_number ];
  auto* Y_value = new double [ rows_number ];
  auto* Z_value = new double [ rows_number ];

  for(int i=0; i < rows_number; i++){

    inputFile >> X_value[i] >> Y_value[i] >> Z_value[i];

    //if (i % 100 == 0){ std::cout << i << " " << X_value[i] << std::endl; }

  }
  inputFile.close();

  double X_Maximum_Value = X_value[0];
  double Y_Maximum_Value = Y_value[0];
  double Z_Maximum_Value = Z_value[0];
  int k=0;
  while (k < rows_number){

     if(X_value[k] > X_Maximum_Value)
       X_Maximum_Value = X_value[k];
     if(Y_value[k] > Y_Maximum_Value)
       Y_Maximum_Value = Y_value[k];
     if(Z_value[k] > Z_Maximum_Value)
       Z_Maximum_Value = Z_value[k];

     k++;
  }

  // Free dynamically allocated memory
  delete[] X_value;
  delete[] Y_value;
  delete[] Z_value;

  std::cout << X_Maximum_Value << " " << Y_Maximum_Value << " " << Z_Maximum_Value << std::endl;

}

void find_Minimum(const std::string &Filename){

  std::ifstream inputFile(Filename);

  //if (!inputFile.is_open()) {
    // std::cout << "Error: Unable to open the file!\n";

     //return 1; // Return error code
  //}

  int rows_number = Number_of_rows(Filename);
  //We define the arrays that will store our data
  auto* X_value = new double [ rows_number ];
  auto* Y_value = new double [ rows_number ];
  auto* Z_value = new double [ rows_number ];

  for(int i=0; i < rows_number; i++){

    inputFile >> X_value[i] >> Y_value[i] >> Z_value[i];

    //if (i % 100 == 0){ std::cout << i << " " << X_value[i] << std::endl; }

  }
  inputFile.close();

  double X_Minimum_Value = X_value[0];
  double Y_Minimum_Value = Y_value[0];
  double Z_Minimum_Value = Z_value[0];
  int k=0;
  while (k < rows_number){

     if(X_value[k] < X_Minimum_Value)
       X_Minimum_Value = X_value[k];
     if(Y_value[k] < Y_Minimum_Value)
       Y_Minimum_Value = Y_value[k];
     if(Z_value[k] < Z_Minimum_Value)
       Z_Minimum_Value = Z_value[k];

    k++;
  }

  // Free dynamically allocated memory
  delete[] X_value;
  delete[] Y_value;
  delete[] Z_value;

  std::cout << X_Minimum_Value << " " << Y_Minimum_Value << " " << Z_Minimum_Value << std::endl;

}

uint64_t ac_approx( double N ){

  double round_N = round(N);
  double  output_N = 0.0 ;
  double decimals = N - round_N ;
  if ( decimals < 0.5 ) {
     output_N = round_N ; 
     return (uint64_t) output_N;
     } else if ( decimals >= 0.5  ) {
      output_N = round_N + 1 ; 
      return (uint64_t) output_N ;
     }

  return 0; // NOLINT(*-narrowing-conversions)
}

int random_in_range( double  N ) {

    double eta = drand48() ; //uniform number in [0;1]
    double random_in_range = N * eta ;
    double integer_random_in_range = round( random_in_range ) ;
    double decimal_random_in_range = random_in_range - integer_random_in_range ;

    if (decimal_random_in_range < 0.5) { 
      return integer_random_in_range ;
     }
    if (decimal_random_in_range >= 0.5) { 
      return integer_random_in_range + 1 ; 
    }
    
    return 0 ;
    // NOLINT(*-narrowing-conversions)

} 

void fill_vector_from_file (std::vector<std::tuple <double, double, double> >& data , std::string filename){
  std::ifstream FILENAME(filename) ;
  std::string header ;
  std::string line;
  if( !FILENAME.is_open()){
      std::cerr << "\Error: unable to open the file" ;
  }
  getline(FILENAME, header) ; 
  while( getline(FILENAME, line)){
    double energy, cross_sec, errors ;
    std::stringstream ss(line) ;
    if ( ss >> energy >> cross_sec >> errors ){
          data.emplace_back(energy, cross_sec, errors ) ;
    }
  }
}

void fill_cases_file( std::vector<std::string>& files){

  for( size_t j = 0; j < xsections_elements.size(); j++){
      for( size_t i = 0; i < xsections_reactions.size(); i++){
          std::string complete_file = std::string(xsections_directory) + xsections_filename_prefix + xsections_elements[j] + xsections_reactions[i] + xsections_filename_ending ;
          files.emplace_back(complete_file) ;
      }
  }
}

double positive_linear_interpolation(double &y_f, double &y_i, double &x_f, double &x_i, double &x){

  double delta_y = (y_f>y_i)? (y_f-y_i): -(y_f-y_i) ;
  double delta_x = (x_f>x_i)? (x_f-x_i): -(x_f-x_i) ;
  double m = delta_y/delta_x ;
  double q = y_i + m*x_i ;
  return m*x+q ;

}

double cross_section_from_file( std::string &filename , double Energy_reference, int &Index_fast_search, gsl_rng* rng ){

  int map_index = -1 ;
  std::vector <std::string> files ;
  fill_cases_file(files) ;
  for( int i = 0; i < files.size() ; i++ ){
    if( filename == files[i] ){
      map_index = i ;
    }
  }

  if(map_index==-1){
    std::cerr << "Error!, no cross section file found\n" ;
    return 0.0 ;
  }

  const auto &DATA_to_use = X_SEC_DATA.at(map_index) ;
  double X_sect = -0.1 ;

  if(Index_fast_search==0){
    for( size_t i = 0; i < DATA_to_use.size() - 1; i++){
    size_t j = i+1 ;
    // Energy-Cross_section-error
    auto [E_i, sigma_i, delta_i] = DATA_to_use[i] ;
    auto [E_j, sigma_j, delta_j] = DATA_to_use[j] ;
    if( Energy_reference >= E_i && Energy_reference < E_j ){
      //I'm doing a linear interpolation, so sigma(E)=mE+q
      double sigma, delta;
      sigma = positive_linear_interpolation(sigma_j, sigma_i, E_j, E_i, Energy_reference) ;
      delta = (Energy_reference/std::abs(E_j-E_i))*std::sqrt(sigma_j*sigma_j*delta_i*delta_i + sigma_i*sigma_i*delta_j*delta_j) ;
      Index_fast_search = i ;
      while( X_sect < 0.0 ){
        X_sect = ac_box_muller(sigma, delta, rng) ;
      }

      return X_sect ;
    }
   }
  } 
  if (Index_fast_search!=0){
      auto [E_f, sigma_f, delta_f] = DATA_to_use[Index_fast_search] ;
      if( Energy_reference >= E_f ){
        for(size_t i = Index_fast_search; i < DATA_to_use.size()-1; i++ ){
          size_t j = i+1 ; 
          auto [E_i, sigma_i, delta_i] = DATA_to_use[i] ;
          auto [E_j, sigma_j, delta_j] = DATA_to_use[j] ;
          if( Energy_reference >= E_i && Energy_reference < E_j ){
            //I'm doing a linear interpolation, so sigma(E)=mE+q
            double sigma, delta;
            sigma = positive_linear_interpolation(sigma_j, sigma_i, E_j, E_i, Energy_reference) ; 
            delta = (Energy_reference/std::abs(E_j-E_i))*std::sqrt(sigma_j*sigma_j*delta_i*delta_i + sigma_i*sigma_i*delta_j*delta_j) ;
            Index_fast_search = i ;
            while( X_sect < 0.0 ){
              X_sect = ac_box_muller(sigma, delta, rng) ;
            }

            return X_sect ;
          }
      }
    }
    if( Energy_reference < E_f ){
      for( size_t i = Index_fast_search; i > 0 ; i--){
          size_t j = i - 1 ;
          auto [E_i, sigma_i, delta_i] = DATA_to_use[i] ;
          auto [E_j, sigma_j, delta_j] = DATA_to_use[j] ;
          if( Energy_reference > E_j && Energy_reference < E_i ){
            //I'm doing a linear interpolation, so sigma(E)=mE+q
            double sigma, delta;
            sigma = positive_linear_interpolation(sigma_j, sigma_i, E_i, E_j, Energy_reference) ; 
            delta = (Energy_reference/std::abs(E_j-E_i))*std::sqrt(sigma_j*sigma_j*delta_i*delta_i + sigma_i*sigma_i*delta_j*delta_j) ;
            Index_fast_search = i ;
            while( X_sect < 0.0 ){
              X_sect = ac_box_muller(sigma, delta, rng) ;
            }

            return X_sect ;

          }
      }
    }
  }
  //Double check if the cross section is less than 0, but this should not happe
  if( X_sect < 0){
    return 0 ;
  }

  return 0;

}


bool even_or_odd( double number ) {
  //------ Return true if the number is even, false if its odd -----//
  double number_over_two = number / 2 ;
  double decimal_part = number_over_two - round(number_over_two) ;
  if( decimal_part == 0 ) {
    return true ;
  }
  if ( decimal_part != 0 ) {
    return false ;
  }
  return false ;
}

bool divisibility( double number_to_divide, double divisor ) {
  
  double divided_number = number_to_divide / divisor ;
  double decimal_part = divided_number - round(divided_number) ;
  if( decimal_part == 0 ) {
    return true ;
  }
  return false ;
}

