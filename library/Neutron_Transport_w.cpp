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
#include <path.h>
#include <Reaction_Counters.h>
#include <particle.h>
#include "constants.h"
#include <cstdio>





double mean_free_path( arma::mat& X_sections, arma::mat& Macro_X_sections,const std::array<double, 6>& density, std::array<double, 5> &total_Macro_X_sections ){

    int rows = X_sections.n_rows ;
    int cols = X_sections.n_cols ;
    std::vector <double> density_to_use ;
    for( size_t i = 0; i < density.size(); i++ ){
      if( i != 5 ){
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
	double max = 5*lambda;
	double nolim_exp_var = -lambda * log(eta);
	return nolim_exp_var < max ? nolim_exp_var : max ;

}

/* This function generates the directory and the file where fission positions are stored  */
std::string fission_positions( const std::string &creation_path, int &Primary_or_Secondary, int &Iteration){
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

std::string n2n_positions(const std::string &creation_path, int &Primary_or_Secondary, int &Iteration){
    std::string string_to_create ;
    if( Primary_or_Secondary == 0 ) {
    std::string dummy = "_" + std::to_string( 0 );
    string_to_create = creation_path + "Positions/Position_of_n2n_" + std::to_string(Iteration) + dummy ;
    return string_to_create;
  }
  if( Primary_or_Secondary != 0) {
    std::string dummy = "_" + std::to_string( Primary_or_Secondary ) ;
    string_to_create = creation_path + "Positions/Position_of_n2n_" + std::to_string(Iteration) + dummy ;
    return string_to_create;
  }

  return " ";

}




void Neutron_Transport_w(double N_incidents, double Energy, std::array <double, 3> initial_position, int Iteration, double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int Primary_or_Secondary, gsl_rng* rng, int generation ) {
// I'm defining the outputfile //
//The one signed with s is the one produced by secondary emission of neutrons

  std::string file_fission_positions = fission_positions( results_directory, Primary_or_Secondary, Iteration) ;
  std::string file_neutron_counter = results_directory + neutron_counter_filename ;
  std::string mean_free_path_vs_energy = results_directory + mean_free_path_filename ;
  std::string extracted_energies = results_directory + extracted_energies_filename ;
  std::string Interval_Variation =results_directory + interval_variation_filename; 
  std::string file_n2n_positions = n2n_positions(results_directory, Primary_or_Secondary, Iteration) ;
   std::string relative_composition = results_directory + "relative_density" ;


  std::ofstream outputFile_2(file_neutron_counter, std::ios::app) ;
  //std::ofstream outputFile_3(mean_free_path_vs_energy, std::ios::app) ;
  std::ofstream outputFile_4(extracted_energies, std::ios::app) ;
  std::ofstream outputFile_5(Interval_Variation, std::ios::app) ;

  std::vector<std::ofstream> reaction_files ;
   reaction_files.reserve(2) ;
   reaction_files.emplace_back(file_fission_positions, std::ios::app) ;
   reaction_files.emplace_back(file_n2n_positions, std::ios::app) ;
   std::ofstream relative_composition_file(relative_composition, std::ios::app) ;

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
  std::array<std::array<int, kind_of_reactions.size()>, elements.size()> X_sections_search_index_matrix{} ;
  arma::mat Probability_Matrix(elements.size(), kind_of_reactions.size());
  arma::mat Macro_X_sections(elements.size(), kind_of_reactions.size());
  std::array<double, 5> total_X_sections{};
  std::array<double, 5> total_Macro_X_sections{};

  //------- Counters initialization -----------//
  double fraction_of_N_incidents = 0.0;
  double N_leaked = 0.0;
  React_counts N ;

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
    particle neutron(neutron_mass, Energy, position, director_cosines) ;

    //Need to update densities in case the number of Nuclei has changed
    for( int i = 0; i < Nuclei.size(); i++) {
      target.getDensity( New_Nuclei_Produced[i], Exhausted_Nuclei[i], i ) ;
    }
    std::array<double, 6> density{};
    for( size_t i = 0; i < density.size(); i++) {
      density[i] = target.density[i] ;
    }

    // ----- Fill The probability Matrix in respect to the energy -------- //

    Fill_Mat( X_sections, elements, kind_of_reactions, directory, prefix, ending, E_residual, X_sections_search_index_matrix, rng) ;

    Fill_Array_by_Mat( X_sections, total_X_sections, elements.size(), kind_of_reactions.size()) ;

    FIll_Probability_Mat( Probability_Matrix,  X_sections, total_X_sections, elements.size(),  kind_of_reactions.size() ) ;

    print_Matrices( Probability_Matrix ) ;  //Use this lines only when some results are suspect and you have to print the probability matrices into a file
      //Could I use a single function which does all this call instead?

     //Printing relative densities
      for(auto i:density) relative_composition_file << i << " " ;
      relative_composition_file << Iteration << "\n" ;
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
	     double lambda = limited_exp(eta, meanfreepath); //to use later. Now I need to redo things

        //outputFile_3 << lambda <<  " " << E_residual << std::endl ;
        neutron.update_Position(lambda) ;

        //Defining the normalized variables which tells if my packet is in or out the target
        std::array <double, 3> xsi{} ;
        std::array<double,3> actual_position = neutron.get_Position() ;
        xsi[0] = actual_position[0]/target_length ;
        xsi[1] = sqrt( pow(actual_position[1], 2) + pow(actual_position[2], 2) )/target_radius ;
        std::string form = "Cylindrical" ;
	      xsi[2] = 0.0 ; //Is not used in this case, because we are in cylindrical geometry
		    //Only two parameters are needed
        
	      bool geometric_condition = Geometry_Checking( 
          N_leaked,
          fraction_of_N_incidents, 
          N_incidents, 
          packet, E_residual, 
          Energy, initial_position, 
          actual_position, 
          director_cosines, 
          xsi, 
          form, 
          rng 
        ) ;
        
        if(geometric_condition==1) neutron.reset_Initial_Conditions() ;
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
          
         size_t selected_index = select_index(eta_1, Encounter_Intervals) ;

         Encounters_w_V3(
          N_incidents, 
          fraction_of_N_incidents, 
          packet, 
          target, 
          Probability_Matrix, 
          Exhausted_Nuclei, 
          New_Nuclei_Produced, 
          selected_index, 
          E_residual, 
          Energy, 
          neutron, 
          reaction_files, 
          N, 
          rng
         ) ;

          if(E_residual != E_reference ) {
            double relative_variation = abs(E_residual - E_reference)/E_reference ;
            //std::cout << relative_variation << std::endl ;
            if( relative_variation >= 0.1 ) {
              Fill_Mat( X_sections, elements, kind_of_reactions, directory, prefix, ending, E_residual, X_sections_search_index_matrix, rng) ;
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
  if( N_leaked == 0.0 && abs((N.N_fis + N.N_abs + N.N_n2n ) - N_incidents)/N_incidents > 0.1 ){
    N_leaked = N_incidents - ( N.N_fis + N.N_abs ) ;
  }
  outputFile_2 << N.N_fis << " " << N_leaked << " " << N.N_abs << " " << N.N_n2n<< " " << N_incidents << " " << 190*N.N_fis << std::endl ;
}


void Secondary_Neutron_Transport_w( double* &Exhausted_Nuclei, double* &New_Nuclei_Produced, int& Iteration , int& Primary_or_Secondary, gsl_rng* rng ) {

  bool Switch = true ;
  while( Switch ) {

    std::string fission_created_file = positions_directory + fission_positions_filename_prefix + std::to_string(Iteration) + "_" + std::to_string(Primary_or_Secondary) ;
    std::string n2n_created_file = positions_directory + n2n_positions_filename_prefix + std::to_string(Iteration) + "_" + std::to_string(Primary_or_Secondary) ;
    //std::string  file_reduced = created_file + "_red" ;

    //Filtered_DATA( created_file, file_reduced, Neutrons_from_fission ) ;
    std::ifstream FISSION_FILE( fission_created_file ) ;
    if (!FISSION_FILE.is_open()) {
      std::cerr << "Error: Could not open file " << fission_created_file << std::endl;
      break;
    }
    std::ifstream  N2N_FILE( n2n_created_file ) ;
    if(!N2N_FILE.is_open()){
      std::cerr << "Error: Could not open file " << n2n_created_file << std::endl;
      break ;
    }
    /* 
    I need to modify the function in order to be capable of handling also the n2n neutrons.
    The interesting part is that the new emitted neutrons could also partecipate to a new fission or n2n chain. 
    */
    std::vector<double> x_source_fission ;
    std::vector<double> y_source_fission ;
    std::vector<double> z_source_fission ;
    std::vector<double> N_produced_fission ;
    std::vector<double> Mean_Neutrons_fission ;

    std::vector<double> x_source_n2n ;
    std::vector<double> y_source_n2n ;
    std::vector<double> z_source_n2n ;
    std::vector<double> N_produced_n2n ;
    std::vector<double> E_1 ;
    std::vector<double> E_2 ;

    std::string line ;
    while( getline( FISSION_FILE, line ) ) {
      std::stringstream ss( line ) ;
      std::vector<double> input_line_values ;
      double value ;
      while( ss >> value ) {
        input_line_values.emplace_back(value) ;
      }
        x_source_fission.emplace_back( input_line_values[0] ) ;
        y_source_fission.emplace_back( input_line_values[1] ) ;
        z_source_fission.emplace_back( input_line_values[2] ) ;
        N_produced_fission.emplace_back( input_line_values[3] ) ;
        Mean_Neutrons_fission.emplace_back( input_line_values[5] ) ;
    }

    FISSION_FILE.close() ;

    while( getline(N2N_FILE, line)){
      std::stringstream ss( line ) ;
      std::vector<double> input_line_values ;
      double value ;
      while( ss >> value ){
        input_line_values.emplace_back(value) ;
      }

        x_source_n2n.emplace_back( input_line_values[0] ) ;
        y_source_n2n.emplace_back( input_line_values[1] ) ;
        z_source_n2n.emplace_back( input_line_values[2] ) ;
        N_produced_n2n.emplace_back( input_line_values[3] ) ;
        E_1.emplace_back( input_line_values[4] ) ;
        E_2.emplace_back( input_line_values[5] ) ;
      
    }
    //std::cout << x_source.size() ;
    //print_vector( x_source ) ;
    double sum = 0 ;
    for( unsigned int i = 0; i < N_produced_fission.size(); i++ ) {
      sum += N_produced_fission[i] ;
    }
    for( unsigned int i = 0; i < N_produced_n2n.size(); i++ ) {
      sum += N_produced_n2n[i] ;
    }
    if ( sum < 1 ) {
      FISSION_FILE.close() ;
      N2N_FILE.close() ;
      std::remove(fission_created_file.c_str()) ;
      std::remove(n2n_created_file.c_str()) ;
      break ;
    }
    if ( sum > 1) {
      Primary_or_Secondary++ ;

      size_t fission_file_size = x_source_fission.size();
      size_t n2n_file_size = x_source_n2n.size();
      /* Here I treat neutrons from fissions */
      for( size_t i = 0; i < fission_file_size ; i++ ) {
        std::array<double, 3> source_position = {
          x_source_fission[i],
          y_source_fission[i],
          z_source_fission[i],
        } ;
        double Temperature = ac_Temperature( Mean_Neutrons_fission[i] ) ;
        double Energy_from_MB = ac_n_Kinetic_Energy( Temperature, rng ) ;
        // std::cout << Energy_from_MB << std::endl;
        double N_produced_approx = ac_approx( N_produced_fission[i] ) ;
        int secondary = 1;
        Neutron_Transport_w( N_produced_approx, Energy_from_MB, source_position, Iteration, Exhausted_Nuclei, New_Nuclei_Produced, Primary_or_Secondary, rng, secondary ) ;

      }

      /* Here I treat neutrons from n2ns */
      for(size_t i = 0; i < n2n_file_size ; i++){
        std::array<double,3> source_position = {
          x_source_n2n[i],
          y_source_n2n[i],
          z_source_n2n[i],
        } ;
        double N_produced_approx = ac_approx( N_produced_n2n[i] ) ;
        Neutron_Transport_w(N_produced_approx, E_1[i], source_position, Iteration, Exhausted_Nuclei, New_Nuclei_Produced, Primary_or_Secondary, rng, secondary) ;

        Neutron_Transport_w(N_produced_approx, E_2[i], source_position, Iteration, Exhausted_Nuclei, New_Nuclei_Produced, Primary_or_Secondary, rng, secondary) ;

      }

    }
  }

  
}


