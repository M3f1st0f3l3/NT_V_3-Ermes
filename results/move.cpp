#include <iostream>
#include <cstdlib>
#include <string>
#include <fstream>
#include <sstream>
#include <vector>

int main( int argi, char* argc[] ){

  std::string command = "mkdir " ;
  std::string directory_name = argc[1] ;
  /*std::cout << "Directory name :";
  std::cin >> directory_name ; */
  std::string command_to_execute_1 = command + directory_name ;
  std::system( command_to_execute_1.c_str() ) ;

  std::vector <std::string> file_to_move ;
  /*
  std::string prefix = "Position_of_fissions_" ;
  //std::string ending = "_red" ;
  size_t size = Iteration.size() ;

  std::cout << Iteration[size-1] << " " << size << std::endl ;
  
  for( int i = 0; i <= Max_iteration; i++ ){
    for( int j = 0; j <= 10; j++){
      std::string dummy_1 = prefix + std::to_string(i) + "_" + std::to_string(j) ;
      //std::string dummy_2 = prefix + std::to_string(i) + "_" + std::to_string(j) + ending ;
      file_to_move.emplace_back( dummy_1 ) ;
      //file_to_move.emplace_back( dummy_2 ) ;
    }
  }*/
  file_to_move.emplace_back("Positions") ;
  file_to_move.emplace_back("Interval_Variation") ;
  file_to_move.emplace_back("neutron_counter") ;
  file_to_move.emplace_back("decay_data") ;
  file_to_move.emplace_back("Iteration_data") ;
  file_to_move.emplace_back("mean_free_path") ;
  file_to_move.emplace_back("extracted_energies") ;
  file_to_move.emplace_back("inforun") ;
  //file_to_move.emplace_back("printed_matrix") ;
  file_to_move.emplace_back("log") ;
  file_to_move.emplace_back("output.txt") ;
  file_to_move.emplace_back("production_rate_data") ;
  file_to_move.emplace_back("criticality_of_process") ;

  auto command_2 = "mv -i " ;

  for(size_t i = 0; i < file_to_move.size(); i++){
    auto dummy_1 = command_2 + file_to_move[i] + " " + directory_name ;
    std::system( dummy_1.c_str() ) ;
  }

  return 0;
}
