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

int ac_approx( double N ){

  double round_N = round(N);
  double  output_N = 0.0 ;
  double decimals = N - round_N ;
  if ( decimals < 0.5 ) {
     output_N = round_N ; 
     return output_N;
     } else if ( decimals >= 0.5  ) {
      output_N = round_N + 1 ; 
      return output_N ;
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
//Old_version
/* double cross_section_from_file( std::string &filename , double Energy_reference, gsl_rng* rng ) {
  
  std::fstream inputfile(filename) ;
  if (!inputfile.is_open()) {
    std::cerr << "Error: Could not open file " << filename << std::endl;
    return -1;  // Return an error value or handle as needed -> breaks the call
  }
  std:: string header ;
  std::getline(inputfile, header) ;
  double X_section = -0.1 ;

  //int rows = Number_of_rows(filename) ;
  //int i = 0 ;
  std::string line ;
  while( std::getline(inputfile, line) ){
    std::stringstream ss(line) ;
    //Notice: dummy_1 = Energy(eV), dummy_2 = cross section (b) and dummy_3 = error on cross section (b)
    double dummy_1, dummy_2, dummy_3 ;
    if( ss >> dummy_1 >> dummy_2 >> dummy_3 ){
        double to_compare = abs(dummy_1 - Energy_reference)/Energy_reference ;
        //Use different precision because sometimes the values I can extract the values more precisely, some other not
        if( to_compare < 0.1  && dummy_1 >= Energy_reference ) {
          while( X_section < 0.0 ) {
            X_section = ac_box_muller( dummy_2, dummy_3, rng ) ;
          }
          return X_section ;

        }
    }
  }
  if(X_section <= 0.0 ) {
    return 0.0 ;
  }

  return X_section ;
} */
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

  std::string path = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/XSections/" ;
  std::array <std::string, 5> Elements = {
      "Up_232Th_", "Up_233Th_", "Up_233Pa_", "Up_233U_", "Up_16o_"
  } ;
  std::string ending = "_X_sections.txt" ;
  std::array <std::string, 3> cases = {
    "el", "fis", "abs"
  } ;

  for( size_t j = 0; j < Elements.size(); j++){
      for( size_t i = 0; i < cases.size(); i++){
          std::string complete_file = path + Elements[j] + cases[i] + ending ;
          files.emplace_back(complete_file) ;
      }
  }
}

double cross_section_from_file( std::string &filename , double Energy_reference, gsl_rng* rng ){

  int map_index = 0 ;
  std::vector <std::string> files ;
  fill_cases_file(files) ;
  for( int i = 0; i < files.size() ; i++ ){
    if( filename == files[i] ){
      map_index = i ;
    }
  }

  auto DATA_to_use = DATA.at(map_index) ;
  double X_sect = -0.1 ;

  for( size_t i = 0; i < DATA_to_use.size() - 1; i++){
    size_t j = i+1 ;
    // Energy-Cross_section-error
    auto [E_i, sigma_i, delta_i] = DATA_to_use[i] ;
    auto [E_j, sigma_j, delta_j] = DATA_to_use[j] ;
    if( Energy_reference >= E_i && Energy_reference < E_j ){
      //I'm doing a linear interpolation, so sigma(E)=mE+q
      double m, q, sigma, delta;
      m = (sigma_j-sigma_i)/(E_j-E_i) ; // m=dy/dx
      q = sigma_i - m*E_i ; // q = sigma_i - mE_i  = sigma_j - mE_j
      sigma = m*Energy_reference + q ; 
      delta = ((E_j - Energy_reference)/(E_j-E_i))*delta_i + ((Energy_reference-E_i)/(E_j-E_i))*delta_j ;
      while( X_sect < 0.0 ){
        X_sect = ac_box_muller(sigma, delta, rng) ;
      }
      return X_sect ;
    }
  }
  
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

