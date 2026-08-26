//
// Created by Antonio Cicchella on 05/08/24.
//

#include "Neutron_Transport_w.h"
#include <array>
#include <vector>
#include <armadillo>
#include <iostream>
#include <fstream>
#include <NT_utility.h>
#include <sstream>
#include <string>
#include "Material.h"
#include "Encounter_Events.hpp"
#include "NT_functions.h"
#include "FIll_Matrices.h"
#include <Box_Muller.h>
#include <print_in_file.h>
#include <gsl/gsl_rng.h>
#include "constants.h"

//I write everything in terms of a sum to take trace of all the changes I've made for the geometry of the system
// constexpr double little_side = 30.0; // assuming this is the radius in cylindrical coordinates (in cm)
// constexpr double side = 20.0 ;
// constexpr int shape = 1;
// constexpr double Th232_density = 11.724; //g/cm^3
// constexpr double O_2Th232_density = 9.7; //g/cm^3



double mean_free_path( arma::mat& X_sections, arma::mat& Macro_X_sections,const std::array<double, 6>& density, std::array<double, 5> &total_Macro_X_sections ){

    int rows = X_sections.n_rows ;
    int cols = X_sections.n_cols ;
    std::vector <double> density_to_use ;
    for( size_t i = 0; i < density.size(); i++ ){
      if( i != 4 ){
        density_to_use.emplace_back(density[i]) ;
      }
    }
    double total_of_totals = 0.0 ;
    for (int i = 0; i < rows; i++)
    {
      double dummy = 0;
      for (int j = 0; j < cols; j++)
      {
        Macro_X_sections(i, j) = density_to_use[i] * X_sections(i, j);
        dummy += Macro_X_sections(i,j)* pow(10, -24);
      }
      total_Macro_X_sections[i] = dummy;
      // std::cout << total_Macro_X_sections[i] << "\n" ;
      total_of_totals += total_Macro_X_sections[i];
    }
    //The problem here is that the matrices doesn't contains information about 234Pa
    //Because of the lack of the relative cross sections in the various databases
    //So I suppose the 234Pa only contributes, when formed, to the scattering reactions. 
    total_of_totals += density[5]*pow(10, -24) ;

    if( total_of_totals != 0){
      return 1/total_of_totals ;
    }

    return 0 ;

}

/*
 *I want to construct a function which samples from an exponential distribution but
 *which doesn't go outside the range of 4/5 sigma. This means posing an upper limit of
 *5lambda, because exp(-5)\simeq 0.007. So the probability of extracting a random number
 *greater than 5lambda is 0.7%.
 * There eta will be a uniformly distributed random number between 0 and 1 and lambda the 
 * mean value.
 */

double limited_exp(double eta, double lambda){
	double min = 5*lambda;
	double nolim_exp_var = -lambda * log(eta);
	return nolim_exp_var < min ? nolim_exp_var : min ;

}

/* This function generates the directory and the file where fission positions are stored  */
std::string fission_positions(std::string &creation_path, int &Primary_or_Secondary, int &Iteration){
    std::string string_to_create ;
    if( Primary_or_Secondary == 0 ) {
    std::string dummy = "_" + std::to_string( 0 );
    string_to_create = creation_path + "Positions/Position_of_fissions_" + std::to_string(Iteration) + dummy ;
    return string_to_create;
  }
  if( Primary_or_Secondary != 0) {
    std::string dummy = "_" + std::to_string( Primary_or_Secondary ) ;
    string_to_create = creation_path + "Positions/Position_of_fissions_" + std::to_string(Iteration) + dummy ;
    return string_to_create;
  }

  return " ";

}

void Neutron_Transport_w(double N_incidents, double Energy, std::array <double, 3> initial_position, int Iteration, double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int Primary_or_Secondary, gsl_rng* rng, int generation ) {
// I'm defining the outputfile //
//The one signed with s is the one produced by secondary emission of neutrons

  std::string creation_path = "results/" ;
  std::string file_fission_positions = fission_positions(creation_path, Primary_or_Secondary, Iteration) ;
  std::string file_neutron_counter = creation_path + "neutron_counter" ;
  std::string mean_free_path_vs_energy = creation_path + "mean_free_path" ;
  std::string extracted_energies = creation_path + "extracted_energies" ;
  std::string Interval_Variation = creation_path + "Interval_Variation" ; 


  std::ofstream outputFile(file_fission_positions, std::ios::app);
  std::ofstream outputFile_2(file_neutron_counter, std::ios::app) ;
  //std::ofstream outputFile_3(mean_free_path_vs_energy, std::ios::app) ;
  std::ofstream outputFile_4(extracted_energies, std::ios::app) ;
  std::ofstream outputFile_5(Interval_Variation, std::ios::app) ;

  //----- Define the directory where we need to take the cross sections and the file name
  std::string directory = "XSections/";
  std::array<std::string, 4> kind_of_reactions = {"el_", "fis_", "abs_", "n2n_"};
  std::array<std::string, 5> elements = {"16o_", "232Th_", "233Th_", "233Pa_", "233U_" };
  std::string prefix = "Up_";
  std::string ending = "X_sections.txt";

  /* Now I'm working on the packets
   Here the idea is that the neutrons are moving inside the target
   as a packet, which have initially a unitary weight.
   Since now, I imposed packet=N_incident, but this is highly 
   inconvenient memory side, because when N_incident is a big number
   e.g. N_incident > 1e12, you will have two big numbers and will have to work with them.
   So i will try starting from packet = 1.0 and upgrade each time it's value.
   The maining neutrons in the packet will be N_res = packet_el * N_incident
   and so on.
  */ 
  double packet = 1.0;

  //Packet_init( packet, N_incidents ) ; I'm just trying another way

  double E_residual ;
  std::array <double, 3> position{} ;
  std::array <double, 3> director_cosines{} ;

  //Suppose the beam have an Energy which has a gaussian spectrum
  if( Primary_or_Secondary == 0 ) {
    double initial_energy = Energy ;
    Energy = ac_box_muller( initial_energy, nt_beam_energy_error_fraction()*initial_energy, rng ) ;
    //outputFile_5 << Energy << std::endl ;
  }

  //Now we set the initial condition of the problem
  initial_conditions( position, initial_position, director_cosines, E_residual, Energy, rng, generation ) ;

  double target_radius = nt_target_radius_cm();
  double target_length = nt_target_length_cm();
  int target_shape = nt_target_shape();
  double volume = ac_volume(target_shape, target_radius, target_length, 0) ;
  double mass = O_2Th232_density * volume; //in g

  std::array<int, 6> massnumbers = {16, 232, 233, 233, 233, 234 };
  std::array<int, 6> atomic_number = {8, 90, 90, 91, 92, 91 } ;
  std::array<int, 6> neutron_number = {8, 142, 143, 142, 141, 143 };
  std::vector<int> Stechiometric_number = { 2, 1, 0, 0, 0, 0 };

  arma::mat X_sections(elements.size(), kind_of_reactions.size());
  arma::mat Probability_Matrix(elements.size(), kind_of_reactions.size());
  arma::mat Macro_X_sections(elements.size(), kind_of_reactions.size());
  std::array<double, 5> total_X_sections{};
  std::array<double, 5> total_Macro_X_sections{};

  //------- Counters initialization -----------//
  double fraction_of_N_incidents = 0.0;
  double N_leaked = 0.0;
  double N_el = 0.0;
  double N_fis = 0.0;
  double N_abs = 0.0;
  double N_bank = 0.0;

  bool on = true;
  bool off = false;
  bool Switch = on;

  //Defining the nucleus which will compose the system
  std::vector <Nucleus> Nuclei ;
  for( size_t i = 0; i < massnumbers.size(); i++ ) {
    Nuclei.emplace_back( atomic_number[i], massnumbers[i] ) ;
  }

  while(Switch == on )
  {
    Material target(Nuclei, Stechiometric_number, mass, volume) ;

    //Need to update densities in case the number of Nuclei has changed
    for( int i = 0; i < Nuclei.size(); i++) {
      target.getDensity( New_Nuclei_Produced[i], Exhausted_Nuclei[i], i ) ;
    }
    std::array<double, 6> density{};
    for( size_t i = 0; i < density.size(); i++) {
      density[i] = target.density[i] ;
    }

    // ----- Fill The probability Matrix in respect to the energy -------- //

    Fill_Mat( X_sections, elements, kind_of_reactions, directory, prefix, ending, E_residual, rng) ;

    Fill_Array_by_Mat( X_sections, total_X_sections, elements.size(), kind_of_reactions.size()) ;

    FIll_Probability_Mat( Probability_Matrix,  X_sections, total_X_sections, elements.size(),  kind_of_reactions.size() ) ;

    print_Matrices( Probability_Matrix ) ;  //Use this lines only when some results are suspect and you have to print the probability matrices into a file
      //Could I use a single function which does all this call instead?

    //----- Defining the encounter probabilities ----------//
    // 01/08/25 Try to add the cross section to obtain a weighted encounter probability
    double total_density = 0;
    for (int i = 0; i < density.size(); i++)
    { 
      if(i!=5){
        total_density += density[i]*total_X_sections[i];
      } else {
        total_density += density[i];
      }
    }

    // std::cout << total_density << "\n" ;
    
    std::array<double, 6> Encounter_Probability{};
    for (int i = 0; i < Encounter_Probability.size(); i++)
    { 
      if (i!=5){
       double relative_cross_section = 0.0 ;  
       for(size_t j = 0; j < kind_of_reactions.size(); j++)
       {
        relative_cross_section += X_sections(i, j);
       }
        Encounter_Probability[i] = (density[i]*relative_cross_section) / total_density;
       } else {
        Encounter_Probability[i] = density[i]/total_density ; 

      }
    }

    std::vector<double> Encounter_Intervals;
    double initializer = 0;
    Encounter_Intervals.emplace_back(initializer);

    for (int i = 0; i < Encounter_Probability.size(); i++) {
      initializer += Encounter_Probability[i];
      outputFile_5 << initializer << " " ;
      Encounter_Intervals.emplace_back(initializer);
    }
    outputFile_5 << Iteration << std::endl ;

    double meanfreepath = mean_free_path(X_sections, Macro_X_sections, density, total_X_sections ) ;

    if(Primary_or_Secondary > 0) {
      outputFile_4 << Energy << " " << Iteration << " " << Primary_or_Secondary << std::endl ;
    }

    while(fraction_of_N_incidents < N_incidents)
    {
      // For simplicity sake, i will call eta all the random variables

        double eta = gsl_rng_uniform(rng);
        double lambda = -meanfreepath * log(eta);
	      //double lambda = limited_exp(eta, meanfreepath); to use later. Now I need to redo things

        //outputFile_3 << lambda <<  " " << E_residual << std::endl ;

        position[0] = position[0] + lambda*director_cosines[0]; //x
        position[1] = position[1] + lambda*director_cosines[1]; //y
        position[2] = position[2] + lambda*director_cosines[2]; //z

        //Defining the normalized variables which tells if my packet is in or out the target
        std::array <double, 3> xsi{} ;

        xsi[0] = position[0]/target_length ;
        xsi[1] = sqrt( pow(position[1], 2) + pow(position[2], 2) )/target_radius ;
        std::string form = "Cylindrical" ;
	      xsi[2] = 0.0 ; //Is not used in this case, because we are in cylindrical geometry
		    //Only two parameters are needed
	      bool geometric_condition = Geometry_Checking( N_leaked, fraction_of_N_incidents, N_incidents, packet, E_residual, Energy, initial_position, position, director_cosines, xsi, form, rng ) ;

	      if ( geometric_condition == 0 && N_leaked != N_incidents )
        {

          double eta_1 = gsl_rng_uniform(rng) ;
          //Checking which nuclide the neutrons encounters
          double E_reference ;
          if( abs(E_residual - Energy)/Energy <= 0.50 ) {
              E_reference = Energy ;
          }
          else {
              E_reference = E_residual ;
          }

          Encounters_w( N_el, N_abs, N_fis, N_bank, packet, Exhausted_Nuclei, New_Nuclei_Produced, N_incidents,fraction_of_N_incidents, Probability_Matrix, neutron_number, E_residual, Energy, position, initial_position, director_cosines, massnumbers, outputFile, eta_1, Encounter_Intervals, rng ) ;

          if(E_residual != E_reference ) {
            double relative_variation = abs(E_residual - E_reference)/E_reference ;
            //std::cout << relative_variation << std::endl ;
            if( relative_variation >= 0.5 ) {
              Fill_Mat( X_sections, elements, kind_of_reactions, directory, prefix, ending, E_residual, rng) ;
              Fill_Array_by_Mat( X_sections, total_X_sections, elements.size(), kind_of_reactions.size()) ;
              FIll_Probability_Mat( Probability_Matrix,  X_sections, total_X_sections, elements.size(),  kind_of_reactions.size() ) ;
              meanfreepath = mean_free_path(X_sections, Macro_X_sections, density, total_X_sections) ;
            }
          }
        }
        Switch = off ;

    }

  }
  //This is a try to reduce some imperfections in the code, untill I can find where N_leaked goes to 0 ;
  if( N_leaked == 0.0 && abs((N_fis + N_abs) - N_incidents)/N_incidents > 0.1 ){
    N_leaked = N_incidents - ( N_fis + N_abs ) ;
  }
  outputFile_2 << N_fis << " " << N_leaked << " " << N_abs << " " << N_incidents << " " << 190*N_fis << std::endl ;
}


void Secondary_Neutron_Transport_w( double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int& Iteration , int& Primary_or_Secondary, gsl_rng* rng ) {
  std::string directory = "results/" ;

  bool Switch = true ;
  while( Switch ) {

    std::string created_file = directory + "Positions/Position_of_fissions_" + std::to_string(Iteration) + "_" + std::to_string(Primary_or_Secondary) ;
    //std::string  file_reduced = created_file + "_red" ;

    //Filtered_DATA( created_file, file_reduced, Neutrons_from_fission ) ;
    std::ifstream to_read( created_file ) ;
    if (!to_read.is_open()) {
      std::cerr << "Error: Could not open file " << created_file << std::endl;
      break;
    }

    std::vector<double> x_source ;
    std::vector<double> y_source ;
    std::vector<double> z_source ;
    std::vector<double> N_produced ;
    std::vector<double> Mean_Neutrons ;

    std::string line_2 ;
    while( getline( to_read, line_2 ) ) {
      std::stringstream ss( line_2 ) ;
      double dummy[6] ;
      if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4] >> dummy[5] ) {
        x_source.emplace_back( dummy[0] ) ;
        y_source.emplace_back( dummy[1] ) ;
        z_source.emplace_back( dummy[2] ) ;
        N_produced.emplace_back( dummy[3] ) ;
        Mean_Neutrons.emplace_back( dummy[5] ) ;
      }
    }
    //std::cout << x_source.size() ;
    //print_vector( x_source ) ;
    double sum = 0 ;
    for( unsigned int i = 0; i < N_produced.size(); i++ ) {
      sum += N_produced[i] ;
    }
    if ( sum < 1 ) {
      Switch = false ;
    }
    if ( sum > 1) {
      Primary_or_Secondary++ ;
      for( unsigned int i = 0; i < x_source.size(); i++ ) {
        std::array<double, 3> source_position = {
          x_source[i],
          y_source[i],
          z_source[i],
        } ;
        double Temperature = ac_Temperature( Mean_Neutrons[i] ) ;
        double Energy_from_MB = ac_n_Kinetic_Energy( Temperature, rng ) ;
        // std::cout << Energy_from_MB << std::endl;
        double N_produced_approx = ac_approx( N_produced[i] ) ;
        int secondary = 1;
        Neutron_Transport_w( N_produced_approx, Energy_from_MB, source_position, Iteration, Exhausted_Nuclei, New_Nuclei_Produced, Primary_or_Secondary, rng, secondary ) ;

      }
    }
  }
}

void Neutron_Transport_w(double N_incidents, double Energy, std::array <double, 3> initial_position, int Iteration, double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int Primary_or_Secondary, gsl_rng* rng, int generation, int WORLD_size ) {
// I'm defining the outputfile //
//The one signed with s is the one produced by secondary emission of neutrons
  std::string creation_path = "results/" ;
  std::string file_to_create ;
  std::string file_neutron_counter = creation_path + "neutron_counter" ;
  std::string mean_free_path_vs_energy = creation_path + "mean_free_path" ;
  std::string extracted_energies = creation_path + "extracted_energies" ;
  std::string Interval_Variation = creation_path + "Interval_Variation" ; 

  if( Primary_or_Secondary == 0 ) {
    std::string dummy = "_" + std::to_string( 0 );
    file_to_create = creation_path + "Positions/Position_of_fissions_" + std::to_string(Iteration) + dummy ;
  }
  if( Primary_or_Secondary != 0) {
    std::string dummy = "_" + std::to_string( Primary_or_Secondary ) ;
    file_to_create = creation_path + "Positions/Position_of_fissions_" + std::to_string(Iteration) + dummy ;
  }

  std::ofstream outputFile(file_to_create, std::ios::app);
  std::ofstream outputFile_2(file_neutron_counter, std::ios::app) ;
  //std::ofstream outputFile_3(mean_free_path_vs_energy, std::ios::app) ;
  std::ofstream outputFile_4(extracted_energies, std::ios::app) ;
  std::ofstream outputFile_5(Interval_Variation, std::ios::app) ;

  //----- Define the directory where we need to take the cross sections and the file name
  std::string directory = "XSections/";
  std::array<std::string, 4> kind_of_reactions = {"el_", "fis_", "abs_", "n2n_"};
  std::array<std::string, 5> elements = {"16o_", "232Th_", "233Th_", "233Pa_", "233U_" };
  std::string prefix = "Up_";
  std::string ending = "X_sections.txt";

  /* Now I'm working on the packets
   Here the idea is that the neutrons are moving inside the target
   as a packet, which have initially a unitary weight.
   Since now, I imposed packet=N_incident, but this is highly 
   inconvenient memory side, because when N_incident is a big number
   e.g. N_incident > 1e12, you will have two big numbers and will have to work with them.
   So i will try starting from packet = 1.0 and upgrade each time it's value.
   The maining neutrons in the packet will be N_res = packet_el * N_incident
   and so on.
  */ 
  double packet = 1.0/(1.0*WORLD_size);

  //Packet_init( packet, N_incidents ) ; I'm just trying another way

  double E_residual ;
  std::array <double, 3> position{} ;
  std::array <double, 3> director_cosines{} ;

  //Suppose the beam have an Energy which has a gaussian spectrum
  if( Primary_or_Secondary == 0 ) {
    double initial_energy = Energy ;
    Energy = ac_box_muller( initial_energy, nt_beam_energy_error_fraction()*initial_energy, rng ) ;
    //outputFile_5 << Energy << std::endl ;
  }

  //Now we set the initial condition of the problem
  initial_conditions( position, initial_position, director_cosines, E_residual, Energy, rng, generation ) ;

  double target_radius = nt_target_radius_cm();
  double target_length = nt_target_length_cm();
  int target_shape = nt_target_shape();
  double volume = ac_volume(target_shape, target_radius, target_length, 0) ;
  double mass = O_2Th232_density * volume; //in g -> should I have to change this quantity each time, since the densities of the entire target is varying?

  std::array<int, 6> massnumbers = {16, 232, 233, 233, 233, 234 };
  std::array<int, 6> atomic_number = {8, 90, 90, 91, 92, 91 } ;
  std::array<int, 6> neutron_number = {8, 142, 143, 142, 141, 143 };
  std::vector<int> Stechiometric_number = { 2, 1, 0, 0, 0, 0 };

  arma::mat X_sections(elements.size(), kind_of_reactions.size());
  arma::mat Probability_Matrix(elements.size(), kind_of_reactions.size());
  arma::mat Macro_X_sections(elements.size(), kind_of_reactions.size());
  std::array<double, 5> total_X_sections{};
  std::array<double, 5> total_Macro_X_sections{};

  //------- Counters initialization -----------//
  double fraction_of_N_incidents = 0.0;
  double N_leaked = 0.0;
  double N_el = 0.0;
  double N_fis = 0.0;
  double N_abs = 0.0;
  double N_bank = 0.0;

  bool on = true;
  // ReSharper disable once CppTooWideScope
  bool off = false;
  bool Switch = on;

  //Defining the nucleus which will compose the system
  std::vector <Nucleus> Nuclei ;
  for( size_t i = 0; i < massnumbers.size(); i++ ) {
    Nuclei.emplace_back( atomic_number[i], massnumbers[i] ) ;
  }

  while(Switch == on )
  {
    Material target(Nuclei, Stechiometric_number, mass, volume) ;

    //Need to update densities in case the number of Nuclei has changed
    for( int i = 0; i < Nuclei.size(); i++) {
      target.getDensity( New_Nuclei_Produced[i], Exhausted_Nuclei[i], i ) ;
    }
    std::array<double, 6> density{};
    for( size_t i = 0; i < density.size(); i++) {
      density[i] = target.density[i] ;
    }

    // ----- Fill The probability Matrix in respect to the energy -------- //

    Fill_Mat( X_sections, elements, kind_of_reactions, directory, prefix, ending, E_residual, rng) ;

    Fill_Array_by_Mat( X_sections, total_X_sections, elements.size(), kind_of_reactions.size()) ;

    FIll_Probability_Mat( Probability_Matrix,  X_sections, total_X_sections, elements.size(),  kind_of_reactions.size() ) ;

    print_Matrices( Probability_Matrix ) ;  //Use this lines only when some results are suspect and you have to print the probability matrices into a file

    //----- Defining the encounter probabilities ----------//
    // 01/08/25 Try to add the cross section to obtain a weighted encounter probability
    double total_density = 0;
    for (int i = 0; i < density.size(); i++)
    { 
      if(i!=5){
        total_density += density[i]*total_X_sections[i];
      } else {
        total_density += density[i];
      }
    }

    // std::cout << total_density << "\n" ;
    
    std::array<double, 6> Encounter_Probability{};
    for (int i = 0; i < Encounter_Probability.size(); i++)
    { 
      if (i!=5){
       double relative_cross_section = 0.0 ;  
       for(size_t j = 0; j < kind_of_reactions.size(); j++)
       {
        relative_cross_section += X_sections(i, j);
       }
        Encounter_Probability[i] = (density[i]*relative_cross_section) / total_density;
       } else {
        Encounter_Probability[i] = density[i]/total_density ; 

      }
    }

    std::vector<double> Encounter_Intervals;
    double initializer = 0;
    Encounter_Intervals.emplace_back(0);

    for (int i = 0; i < Encounter_Probability.size(); i++) {
      initializer += Encounter_Probability[i];
      outputFile_5 << initializer << " " ;
      Encounter_Intervals.emplace_back(initializer);
    }
    outputFile_5 << Iteration << std::endl ;

    double meanfreepath = mean_free_path(X_sections, Macro_X_sections, density, total_X_sections ) ;

    if(Primary_or_Secondary > 0) {
      outputFile_4 << Energy << " " << Iteration << " " << Primary_or_Secondary << std::endl ;
    }

    while(fraction_of_N_incidents < N_incidents)
    {
      // For simplicity sake, i will call eta all the random variables

        double eta = gsl_rng_uniform(rng);
        double lambda = -meanfreepath * log(eta);
	      //double lambda = limited_exp(eta, meanfreepath); to use later. Now I need to redo things

        //outputFile_3 << lambda <<  " " << E_residual << std::endl ; -> At the moment the extracted values seems legitimate, so I don't need to produce this file. 

        position[0] = position[0] + lambda*director_cosines[0]; //x
        position[1] = position[1] + lambda*director_cosines[1]; //y
        position[2] = position[2] + lambda*director_cosines[2]; //z

        //Defining the normalized variables which tells if my packet is in or out the target
        std::array <double, 3> xsi{} ;

        xsi[0] = position[0]/target_length ;
        xsi[1] = sqrt( pow(position[1], 2) + pow(position[2], 2) )/target_radius ;
        std::string form = "Cylindrical" ;
	      xsi[2] = 0.0 ; //Is not used in this case, because we are in cylindrical geometry
		    //Only two parameters are needed
	      bool geometric_condition = Geometry_Checking( N_leaked, fraction_of_N_incidents, N_incidents, packet, E_residual, Energy, initial_position, position, director_cosines, xsi, form, rng ) ;

	      if ( geometric_condition == 0 && N_leaked != N_incidents )
        {

          double eta_1 = gsl_rng_uniform(rng) ;
          //Checking which nuclide the neutrons encounters
          double E_reference ;
          if( abs(E_residual - Energy)/Energy <= 0.50 ) {
              E_reference = Energy ;
          }
          else {
              E_reference = E_residual ;
          }

          Encounters_w( N_el, N_abs, N_fis, N_bank, packet, Exhausted_Nuclei, New_Nuclei_Produced, N_incidents,fraction_of_N_incidents, Probability_Matrix, neutron_number, E_residual, Energy, position, initial_position, director_cosines, massnumbers, outputFile, eta_1, Encounter_Intervals, rng ) ;

          if(E_residual != E_reference ) {
            double relative_variation = abs(E_residual - E_reference)/E_reference ;
            //std::cout << relative_variation << std::endl ;
            if( relative_variation >= 0.5 ) {
              Fill_Mat( X_sections, elements, kind_of_reactions, directory, prefix, ending, E_residual, rng) ;
              Fill_Array_by_Mat( X_sections, total_X_sections, elements.size(), kind_of_reactions.size()) ;
              FIll_Probability_Mat( Probability_Matrix,  X_sections, total_X_sections, elements.size(),  kind_of_reactions.size() ) ;
              meanfreepath = mean_free_path(X_sections, Macro_X_sections, density, total_X_sections) ;
            }
          }
        }
        Switch = off ;

    }

  }
  //This is a try to reduce some imperfections in the code, untill I can find where N_leaked goes to 0 ;
  if( N_leaked == 0.0 && abs((N_fis + N_abs) - N_incidents)/N_incidents > 0.1 ){
    N_leaked = N_incidents - ( N_fis + N_abs ) ;
  }
  outputFile_2 << N_fis << " " << N_leaked << " " << N_abs << " " << N_incidents << " " << 190*N_fis << std::endl ;
}

void Secondary_Neutron_Transport_w( double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int& Iteration , int& Primary_or_Secondary, gsl_rng* rng, int WORLD_size ) {
  std::string directory = "results/" ;

  bool Switch = true ;
  while( Switch ) {

    std::string created_file = directory + "Positions/Position_of_fissions_" + std::to_string(Iteration) + "_" + std::to_string(Primary_or_Secondary) ;
    //std::string  file_reduced = created_file + "_red" ;

    //Filtered_DATA( created_file, file_reduced, Neutrons_from_fission ) ;
    std::ifstream to_read( created_file ) ;
    if (!to_read.is_open()) {
      std::cerr << "Error: Could not open file " << created_file << std::endl;
      break;
    }

    std::vector<double> x_source ;
    std::vector<double> y_source ;
    std::vector<double> z_source ;
    std::vector<double> N_produced ;
    std::vector<double> Mean_Neutrons ;

    std::string line_2 ;
    while( getline( to_read, line_2 ) ) {
      std::stringstream ss( line_2 ) ;
      double dummy[6] ;
      if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4] >> dummy[5] ) {
        x_source.emplace_back( dummy[0] ) ;
        y_source.emplace_back( dummy[1] ) ;
        z_source.emplace_back( dummy[2] ) ;
        N_produced.emplace_back( dummy[3] ) ;
        Mean_Neutrons.emplace_back( dummy[5] ) ;
      }
    }
    //std::cout << x_source.size() ;
    //print_vector( x_source ) ;
    double sum = 0 ;
    for( unsigned int i = 0; i < N_produced.size(); i++ ) {
      sum += N_produced[i] ;
    }
    if ( sum < 1 ) {
      Switch = false ;
    }
    if ( sum > 1) {
      Primary_or_Secondary++ ;
      for( unsigned int i = 0; i < x_source.size(); i++ ) {
        std::array<double, 3> source_position = {
          x_source[i],
          y_source[i],
          z_source[i],
        } ;
        double Temperature = ac_Temperature( Mean_Neutrons[i] ) ;
        double Energy_from_MB = ac_n_Kinetic_Energy( Temperature, rng ) ;
        // std::cout << Energy_from_MB << std::endl;
        double N_produced_approx = ac_approx( N_produced[i] ) ;
        int secondary = 1;
        Neutron_Transport_w( N_produced_approx, Energy_from_MB, source_position, Iteration, Exhausted_Nuclei, New_Nuclei_Produced, Primary_or_Secondary, rng, secondary, WORLD_size ) ;

      }
    }
  }
}
