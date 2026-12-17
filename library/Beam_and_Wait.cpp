//
// Created by Antonio Cicchella on 30/09/24.
//
#include "Beam_and_Wait.h"
#include <iostream>
#include <vector>
#include <array>
#include <fstream>
#include <Neutron_Transport_w.h>
#include <Decay_chain.h>
#include <print_time.h>
#include <cstdlib>
#include <mpi.h>
#include <criticality.h>
#include <gsl/gsl_rng.h>
#include "constants.h"
#include "path.h"

// #define days_in_seconds 86400.0
// #define primary 0
// #define secondary 1

void Beam_on_Target( double & Number_of_particles, double & time_counter, double time_beam, double Energy, int WORLD_rank, std::array <double, 3> initial_position,  std::vector <double> & decay_const, double* & New_Nuclei_Produced, double* & Exhausted_Nuclei, int& Iteration, int& Primary_or_Secondary, std::vector <double> & Initial_N, gsl_rng* rng ) {

  std::string decay_data = decay_data_filename ;
  std::string Iteration_data = iteration_data_filename ;
  std::ofstream decay_file(decay_data, std::ios::app ) ;
  std::ofstream Iteration_file(Iteration_data, std::ios::app) ;
  int initial_iteration = Iteration ;
   double initial_Uranium = New_Nuclei_Produced[U233] ;

  bool token = false ;
  bool Switch = true ;

  //std::cout << time_counter << " Rank: " << WORLD_rank << std::endl;

  while( Switch )
  {

    int size = 6 ;
    double time_steps = days_in_seconds/nt_interval_length() ;
    double N_at_t = Number_of_particles*time_steps ;

    if ( WORLD_rank == 0 ) {
      //Here I initialize the beam

      while( time_counter  < time_beam ) {

        //std::cout << std::boolalpha ;
        //std::cout << "Is Iteration > initial_iteration? " << condition << std::endl ;
        if ( Iteration > initial_iteration ) {

          MPI_Recv(Exhausted_Nuclei, size, MPI_DOUBLE, 3, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
          MPI_Recv(New_Nuclei_Produced, size, MPI_DOUBLE, 3, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
          MPI_Recv(&time_counter,  1, MPI_DOUBLE, 3, 4, MPI_COMM_WORLD, MPI_STATUS_IGNORE );

          std::cout << "Rank: " << WORLD_rank << " time: " << time_counter << "s" << "\n" ;
        }

        Neutron_Transport_w( N_at_t, Energy, initial_position, Iteration, Exhausted_Nuclei, New_Nuclei_Produced, Primary_or_Secondary, rng, primary) ;
        Iteration++ ;
        time_counter = time_counter + time_steps ;
        token = true ;
        for( size_t i = 0; i < size ; i++) {
          std::cout << Exhausted_Nuclei[i] << " ";
        }
        std::cout << std::endl ;

        MPI_Send( &Iteration, 1, MPI_INT, 1, 0, MPI_COMM_WORLD ) ;
        MPI_Send( Exhausted_Nuclei, size, MPI_DOUBLE, 1, 1, MPI_COMM_WORLD ) ;
        MPI_Send( New_Nuclei_Produced, size, MPI_DOUBLE, 1, 2, MPI_COMM_WORLD ) ;
        MPI_Send( &time_counter, 1, MPI_DOUBLE, 1, 4, MPI_COMM_WORLD ) ;
        MPI_Send ( &token, 1, MPI_C_BOOL, 1, 5, MPI_COMM_WORLD ) ;
      }

      if ( time_counter + 1 > time_beam ) {
        Switch = false ;
      }
    } else if( WORLD_rank == 1 ) {
      MPI_Recv(&Iteration, 1, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
      MPI_Recv(Exhausted_Nuclei, size, MPI_DOUBLE, 0, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
      MPI_Recv(New_Nuclei_Produced, size, MPI_DOUBLE, 0, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
      MPI_Recv(&time_counter, 1, MPI_DOUBLE, 0, 4, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
      MPI_Recv(&token,  1, MPI_C_BOOL, 0, 5, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;

      if ( time_counter < time_beam ) {
        if (token == true ) {

          int dummy = Iteration - 1 ;
          Secondary_Neutron_Transport_w( Exhausted_Nuclei, New_Nuclei_Produced, dummy, Primary_or_Secondary, rng ) ;
          Iteration_file << Iteration << " " << Primary_or_Secondary << std::endl ;
          for( size_t i = 0; i < size ; i++) {
            std::cout << Exhausted_Nuclei[i] << " "; //It's an useful step that tells if the information is passed correctly
          }
          std::cout << std::endl ;
          Primary_or_Secondary = 0 ;
          token = false ;

        }
      }
      MPI_Send( Exhausted_Nuclei, size, MPI_DOUBLE, 2, 1, MPI_COMM_WORLD ) ;
      MPI_Send( New_Nuclei_Produced, size, MPI_DOUBLE, 2, 2, MPI_COMM_WORLD ) ;
      MPI_Send( &time_counter, 1, MPI_DOUBLE, 2, 4, MPI_COMM_WORLD ) ;

      if( time_counter + 1 > time_beam ) {
        Switch = false ;
      }

    } else if( WORLD_rank == 2) {

      MPI_Recv(Exhausted_Nuclei, size, MPI_DOUBLE, 1, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
      MPI_Recv(New_Nuclei_Produced, size, MPI_DOUBLE, 1, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
      MPI_Recv(&time_counter, 1, MPI_DOUBLE, 1, 4, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;

      print_time(time_counter) ;
      if( time_counter <= time_beam ) {
        double Delta_T = time_counter - time_steps ;
        double Delta_N_0 = New_Nuclei_Produced[Th233] - Exhausted_Nuclei[Th233] - Initial_N[0] ;
        double Delta_N_1 = New_Nuclei_Produced[Pa233] - Exhausted_Nuclei[Pa233] - Initial_N[1] ;
        std::cout << Delta_N_0 << " " << Delta_N_1 << std::endl ;
        if( Delta_N_0 > 0 ) { Initial_N[0] += Delta_N_0 ; }
        if( Delta_N_1 > 0 ) { Initial_N[1] += Delta_N_1 ; }
        decay_chain( Exhausted_Nuclei, New_Nuclei_Produced, Initial_N, decay_const, Delta_T ) ;
         New_Nuclei_Produced[U233] += initial_Uranium ; 

        for (int i = 0; i < size; i++) {
          decay_file << New_Nuclei_Produced[i] << " ";
        }
        decay_file << Delta_T << std::endl ;
      }

      if ( time_counter + 1 > time_beam ) {
        Switch = false ;
      }

      MPI_Send( Exhausted_Nuclei, size, MPI_DOUBLE, 3, 1, MPI_COMM_WORLD ) ;
      MPI_Send( New_Nuclei_Produced, size, MPI_DOUBLE, 3, 2, MPI_COMM_WORLD ) ;
      MPI_Send( &time_counter, 1, MPI_DOUBLE, 3, 4, MPI_COMM_WORLD ) ;

    } else if( WORLD_rank == 3 ) {
      //This is the ring that links the chain pieces
      MPI_Recv(Exhausted_Nuclei, size, MPI_DOUBLE, 2, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
      MPI_Recv(New_Nuclei_Produced, size, MPI_DOUBLE, 2, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;
      MPI_Recv(&time_counter, 1, MPI_DOUBLE, 2, 4, MPI_COMM_WORLD, MPI_STATUS_IGNORE ) ;

      MPI_Send( Exhausted_Nuclei, size, MPI_DOUBLE, 0, 1, MPI_COMM_WORLD ) ;
      MPI_Send( New_Nuclei_Produced, size, MPI_DOUBLE, 0, 2, MPI_COMM_WORLD ) ;
      MPI_Send( &time_counter, 1, MPI_DOUBLE, 0, 4, MPI_COMM_WORLD ) ;

      if( time_counter + 1 > time_beam ) {
        Switch = false ;
      }
    }

  }
}


void pack(std::array<double, packet_size> &packet, double time, double *&Exhausted_Nuclei, double *&New_Nuclei){
   packet[0] = time ;
   std::copy(Exhausted_Nuclei, Exhausted_Nuclei+Number_of_Isotopes, packet.begin()+1) ;
   std::copy(New_Nuclei, New_Nuclei+Number_of_Isotopes, packet.begin()+Number_of_Isotopes+1) ;
}

void unpack(std::array<double, packet_size> &packet, double &time, double *&Exhausted_Nuclei, double *&New_Nuclei){
   time = packet[0] ;
   std::copy(packet.begin()+1, packet.begin()+(Number_of_Isotopes+1), Exhausted_Nuclei) ;
   std::copy(packet.begin()+(Number_of_Isotopes+1), packet.begin()+packet_size, New_Nuclei) ;
}

void Beam_on_Target( double & Number_of_particles, double & time_counter, double initial_time, double time_beam, double Energy, int WORLD_rank,  std::vector <double> & decay_const, double* & New_Nuclei_Produced, double* & Exhausted_Nuclei, int& Iteration, int& Primary_or_Secondary, std::vector <double> & Initial_N, gsl_rng* rng ) {

  //This only depends on the directory where the running code is at the moment it is running
  std::string path_to_directory = results_directory ;
  std::string decay_data = decay_data_filename ;
  std::string Iteration_data = iteration_data_filename ;
  std::string production_rate_data = path_to_directory + production_rate_data_filename ;

  std::ofstream decay_file(decay_data, std::ios::app ) ;
  std::ofstream Iteration_file(Iteration_data, std::ios::app) ;
  std::ofstream production_rate_file(production_rate_data, std::ios::app);

  int initial_iteration = Iteration ;
  double initial_U = New_Nuclei_Produced[U233] ; //Initial_quantity of Uranium produced

  bool token = false ;
  bool Switch = true ;

  time_counter = 0.0 ;
  std::cout << time_counter << " Rank: " << WORLD_rank << std::endl;

  while( Switch )
  {

    int size = 6 ;
    double time_steps = days_in_seconds/nt_interval_length() ;
    double N_at_t = Number_of_particles*time_steps ;
    double time_steps_with_shift = time_steps + initial_time ;
    std::array<double, packet_size> packet_of_data ;


    if ( WORLD_rank == 0 ) {
      //Here I initialize the beam
      std::cout << time_steps << " " << nt_interval_length() << std::endl ;
      while( time_counter < time_beam ) {

        auto theta = 2*PI*gsl_rng_uniform(rng) ;
        auto extracted_radius = nt_beam_radius_cm()*
            std::sqrt(gsl_rng_uniform(rng)) ;
        std::array<double, 3> initial_position = {
            0,
            extracted_radius*std::cos(theta),
            extracted_radius*std::sin(theta),
        };
         if ( Iteration > initial_iteration ) { 
           MPI_Recv(packet_of_data.data(), 13, MPI_DOUBLE, 3, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
           unpack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;
           std::cout << "Rank: " << WORLD_rank << " time: " << time_counter << "s" << "\n" ;
         }
        Neutron_Transport_w( N_at_t, Energy, initial_position, Iteration, Exhausted_Nuclei, New_Nuclei_Produced, Primary_or_Secondary, rng, primary ) ;

        Iteration++ ;
        if ( (int) time_counter == 0 ) {
          time_counter += time_steps_with_shift ;
        } else {
          time_counter += time_steps ;
        }
        token = true ;
        std::cout << "_______________________________________________  \n" ;
        std::cout << "Ex   16O   232Th   233Th   233Pa   233U   234Pa \n" ; 
        for( size_t i = 0; i < size ; i++) {
          std::cout << Exhausted_Nuclei[i] << " ";
        }
        std::cout << std::endl ;
        std::cout << "______________________________________________  \n" ;

        pack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;    
        MPI_Send(&Iteration, 1, MPI_INT, 1, 0, MPI_COMM_WORLD) ;
        MPI_Send(packet_of_data.data(), 13, MPI_DOUBLE, 1, 1, MPI_COMM_WORLD);
        MPI_Send(&token, 1, MPI_C_BOOL, 1, 2, MPI_COMM_WORLD) ;

      }

        if ( time_counter + 1 > time_beam ) {
           Switch = false ;
           MPI_Recv(packet_of_data.data(), 13, MPI_DOUBLE, 3, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
           unpack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;      

         }
       } else if( WORLD_rank == 1 ) {

         MPI_Recv(&Iteration, 1, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
         MPI_Recv(packet_of_data.data(), 13, MPI_DOUBLE, 0, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
         MPI_Recv(&token, 1, MPI_C_BOOL, 0, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
         unpack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;


      if ( time_counter <= time_beam  ) {
        if (token == true ) {

          int dummy = Iteration - 1 ;
          Secondary_Neutron_Transport_w( Exhausted_Nuclei, New_Nuclei_Produced, dummy, Primary_or_Secondary, rng ) ;
          std::string file_criticality = criticality_filename ;
          std::ofstream CRITICALITY(file_criticality, std::ios::app) ;
          Iteration_file << Iteration << " " << Primary_or_Secondary << std::endl ;
          std::cout << "_______________________________________________  \n" ;
          std::cout << "Ex   16O   232Th   233Th   233Pa   233U   234Pa \n" ; 
          for( size_t i = 0; i < size ; i++) {
            std::cout << Exhausted_Nuclei[i] << " "; //It's an useful step that tells if the information is passed correctly
          }
          std::cout << std::endl ;
          std::cout << "_______________________________________________  \n" ;
          if (dummy == 0){
            CRITICALITY << "Criticality  Iteration \n" ;
          }
          if( Primary_or_Secondary != 0 ){
            CRITICALITY << criticality(dummy, Primary_or_Secondary, N_at_t ) << "  " << dummy  << std::endl ;
          } 
          Primary_or_Secondary = 0 ;
          token = false ;

        }
      }

     pack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;    
     MPI_Send(&Iteration, 1, MPI_INT, 2, 0, MPI_COMM_WORLD) ;
     MPI_Send(packet_of_data.data(), 13, MPI_DOUBLE, 2, 1, MPI_COMM_WORLD);
     MPI_Send(&token, 1, MPI_C_BOOL, 2, 2, MPI_COMM_WORLD) ;

      if( time_counter + 1 > time_beam ) {
        Switch = false ;
      }

    } else if( WORLD_rank == 2) {

      MPI_Recv(&Iteration, 1, MPI_INT, 1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
      MPI_Recv(packet_of_data.data(), 13, MPI_DOUBLE, 1, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
      MPI_Recv(&token, 1, MPI_C_BOOL, 1, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
      unpack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;

      print_time(time_counter) ;
      if( time_counter <= time_beam ) {
        double Delta_T = time_counter;
        double Delta_N_0 = New_Nuclei_Produced[Th233] - Exhausted_Nuclei[Th233] - Initial_N[0] ;
        double Delta_N_1 = New_Nuclei_Produced[Pa233] - Exhausted_Nuclei[Pa233] - Initial_N[1] ;
        if( Delta_N_0 > 0 ) { Initial_N[0] += Delta_N_0 ; }
        if( Delta_N_1 > 0 ) { Initial_N[1] += Delta_N_1 ; }
        std::cout << "DN_0: " << Delta_N_0 << " DN_1: " << Delta_N_1 << std::endl ;

        decay_chain( Exhausted_Nuclei, New_Nuclei_Produced, Initial_N, decay_const, time_steps ) ;
        New_Nuclei_Produced[U233] += initial_U ;
        initial_U = New_Nuclei_Produced[U233] ;
        //Setting up the new initial conditions
        Initial_N[0] = New_Nuclei_Produced[Th233] ;
        Initial_N[1] = New_Nuclei_Produced[Pa233] ;

        for (int i = 0; i < size; i++) {
          decay_file << New_Nuclei_Produced[i] << " ";
        }
        decay_file << Delta_T << std::endl ;
        if ( Exhausted_Nuclei[Th232] != 0 ){
          double production_rate = New_Nuclei_Produced[U233]/Exhausted_Nuclei[Th232] ;
          production_rate_file << std::setprecision(6) << production_rate << " " << Delta_T << std::endl ;
        }

        std::string synchro = synchronization_filename ;
        std::ofstream outputfile(synchro, std::ios::trunc) ;
        for( size_t i = 0; i < Number_of_Isotopes; i++){
           outputfile << Exhausted_Nuclei[i] << " ";
        }
        outputfile << "\n";
        for( size_t i = 0; i < Number_of_Isotopes; i++){
          outputfile << New_Nuclei_Produced[i] << " ";
        }
        outputfile.close() ;

      }

      if ( time_counter + 1.0 > time_beam ) {
        Switch = false ;
      }

     pack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;    
     MPI_Send(&Iteration, 1, MPI_INT, 3, 0, MPI_COMM_WORLD) ;
     MPI_Send(packet_of_data.data(), 13, MPI_DOUBLE, 3, 1, MPI_COMM_WORLD);
     MPI_Send(&token, 1, MPI_C_BOOL, 3, 2, MPI_COMM_WORLD) ;

    } else if( WORLD_rank == 3 ) {
      //This is the ring that links the chain pieces

      MPI_Recv(&Iteration, 1, MPI_INT, 2, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
      MPI_Recv(packet_of_data.data(), 13, MPI_DOUBLE, 2, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
      MPI_Recv(&token, 1, MPI_C_BOOL, 2, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;

      unpack(packet_of_data, time_counter, Exhausted_Nuclei, New_Nuclei_Produced) ;

      MPI_Send(packet_of_data.data(), 13, MPI_DOUBLE, 0, 1, MPI_COMM_WORLD);


      if( time_counter + 1 > time_beam ) {
        Switch = false ;
      }
    }

  }
  
}

void Wait_T ( double& time_counter, double time_to_wait, double* & Exhausted_Nuclei, double* & New_Nuclei_Produced, std::vector <double> & decay_const, int WORLD_rank ) {

  //bool Switch = true ;
  std::string decay_data = decay_data_filename ;
  std::ofstream decay_file(decay_data, std::ios::app ) ;
  double initial_time = time_counter ;
  double initial_Uranium = New_Nuclei_Produced[U233] ;

  std::vector <double> Initial_N(2) ;
  Initial_N[0]= (0 < ( New_Nuclei_Produced[Th233] - Exhausted_Nuclei[Th233] )) ? ( New_Nuclei_Produced[Th233] - Exhausted_Nuclei[Th233] ) : 0  ;
  Initial_N[1]= (0 < ( New_Nuclei_Produced[Pa233] - Exhausted_Nuclei[Pa233] )) ? ( New_Nuclei_Produced[Pa233] - Exhausted_Nuclei[Pa233] ) : 0 ;

   double time_steps = days_in_seconds/nt_interval_length() ;
   double Delta_T = (time_to_wait-initial_time) ;
   unsigned int total_time_steps = (unsigned int) (Delta_T/time_steps);
   unsigned int j = 1 ;

  while(j <= total_time_steps ) {

    if(WORLD_rank==2) {
      time_counter = j*time_steps + initial_time ;
      double delta_t = time_counter - initial_time ;

      decay_chain( Exhausted_Nuclei, New_Nuclei_Produced, Initial_N, decay_const, delta_t ) ;

      New_Nuclei_Produced[U233] += initial_Uranium ;

      for(  size_t i = 0; i < Number_of_Isotopes ; i++) {
        decay_file << New_Nuclei_Produced[i] << " " ;
      }

      decay_file << time_counter << "\n" ;

      std::string line_to_print = "Time after the shutdown" ;
      print_time(time_counter, line_to_print) ;
 

      /*if( time_counter + 1 > time_to_wait ) {
        Switch = false ;
      }*/
      MPI_Bcast(&time_counter, 1, MPI_DOUBLE, 2, MPI_COMM_WORLD) ;
      MPI_Bcast(New_Nuclei_Produced, Number_of_Isotopes, MPI_DOUBLE, 2, MPI_COMM_WORLD) ;
      MPI_Bcast(Exhausted_Nuclei, Number_of_Isotopes, MPI_DOUBLE, 2, MPI_COMM_WORLD) ;
      //MPI_Bcast(&Switch, 1, MPI_C_BOOL, 2, MPI_COMM_WORLD);

    } else {
      MPI_Bcast(&time_counter, 1, MPI_DOUBLE, 2, MPI_COMM_WORLD) ;
      MPI_Bcast(New_Nuclei_Produced, Number_of_Isotopes, MPI_DOUBLE, 2, MPI_COMM_WORLD) ;
      MPI_Bcast(Exhausted_Nuclei, Number_of_Isotopes, MPI_DOUBLE, 2, MPI_COMM_WORLD) ;
      //MPI_Bcast(&Switch, 1, MPI_C_BOOL, 2, MPI_COMM_WORLD);
    }
      j++;
  }
  decay_file.close() ;
}
