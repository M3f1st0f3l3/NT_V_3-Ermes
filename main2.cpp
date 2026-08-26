     #include <iostream>
     #include <mpi.h>
     #include <Decay_chain.h>
     #include <Beam_and_Wait.h>
     #include <NT_functions.h>
     #include <constants.h>
     #include <chrono>
     #include <string>
     #include <fstream>

     // #define day_in_seconds 86400.0

int main( int argc, char** argv ) {

     //--- MPI initialization ---//
     MPI_Init(&argc, &argv) ;

     int WORLD_size ;
     MPI_Comm_size( MPI_COMM_WORLD, &WORLD_size ) ;

     int WORLD_rank ;
     MPI_Comm_rank( MPI_COMM_WORLD, &WORLD_rank ) ;

     //--- Initialization end ---//

     auto *New_Nuclei_Produced = new double[6]() ;
     auto *Exhausted_Nuclei = new double[6]() ;
     auto **data_to_read = new double*[2] ;
     for( size_t i = 0; i < 2 ; i++) {
          data_to_read[i] = new double[8] ;
     }

     std::string input = "input.txt" ;
     fill_matrix( input, data_to_read, 2) ;
     for( size_t i = 0; i < 6; i++) {
          Exhausted_Nuclei[i] = data_to_read[0][i] ;
     }
     for( size_t i = 0; i < 6; i++) {
          New_Nuclei_Produced[i] = data_to_read[1][i] ;
     }
     int Iteration = static_cast<int> ( data_to_read[1][6] ) ;
     double initial_time_days = data_to_read[0][6] ;
     double final_time_days = data_to_read[0][7] ;
     //--- Convert the time in seconds --- //
     double initial_time_sec = initial_time_days*day_in_seconds - day_in_seconds/nt_interval_length() ;
     double final_time_sec = final_time_days*day_in_seconds ;

     //---- Initialize condition for radioactive decay ----//

     std::vector <double> half_lifes(2) ;
     half_lifes[0] = 21.83*60 ;
     half_lifes[1] = 26.975*day_in_seconds ;
     std::vector <double> decay_constants(2) ;
     decay_const_array( half_lifes, decay_constants ) ;


     std::chrono::time_point<std::chrono::steady_clock> start = std::chrono::steady_clock::now() ;

     Wait_T(initial_time_sec, final_time_sec, Exhausted_Nuclei, New_Nuclei_Produced, decay_constants, WORLD_rank ) ;

     if( WORLD_rank == 2 ) {
          
          std::string output = "output.txt" ;
          std::ofstream output_File( output, std::ios::trunc ) ;
          double new_initial_time = final_time_days ;
          double new_final_time ;
          // double five_yrs_in_days = 5*365 ;
          if( final_time_days <= five_yrs_in_days ){
               new_final_time = new_initial_time + 10 ;
          } else if( final_time_days > five_yrs_in_days ){
               new_final_time = new_initial_time + 20 ;
          }
          for(size_t i = 0 ; i < 6 ; i++) {
               output_File << Exhausted_Nuclei[i] << " " ;
          }
          output_File << new_initial_time << " " << new_final_time << std::endl ;

          for(size_t i = 0 ; i < 6 ; i++) {
               output_File << New_Nuclei_Produced[i] << " " ;
          }
          output_File << Iteration << " " << 0 ;

          output_File.close() ;

          std::system("cp output.txt input.txt") ;
     }

     std::chrono::time_point<std::chrono::steady_clock> end = std::chrono::steady_clock::now() ;
     std::cout << end - start << std::endl ;




     delete[] New_Nuclei_Produced ;
     delete[] Exhausted_Nuclei ;
     for( size_t i = 0; i < 2; i++ ) {
          delete[] data_to_read[i] ;
     }
     delete[] data_to_read ;
     MPI_Finalize() ;
     return 0 ;
}
