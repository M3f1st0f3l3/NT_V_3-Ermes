#include <iostream>
#include <string>
#include <fstream>
#include <cstdio>
#include <sstream>
#include <vector>

int main(){
 
	std::string name_file_to_read = "Iteration_data" ;
	std::fstream file_to_read(name_file_to_read) ;
	std::string line ;
	size_t max_iteration ;
	while( std::getline(file_to_read, line) ){
           
	    std::stringstream ss(line) ;
	    size_t dummy_1, dummy_2 ;
	    if(ss >> dummy_1 >> dummy_2){
	      
			max_iteration = dummy_1 - 1 ;
		         
	    }
	}

  std::string file_to_delete = "Positions/Position_of_fissions_" ;
  size_t time_steps_length = 10 ;
  size_t length = max_iteration * time_steps_length ;
  std::cout << "Length: " << length << std::endl ;

	for(size_t i = 0 ; i < length ; i++){
               for(size_t j = 0 ; j <= 10; j++ ){
		               std::string to_delete = file_to_delete + std::to_string(i) + "_" + std::to_string(j);
	            // Attempt to delete the file
                  if (std::remove(to_delete.c_str()) == 0) {

                       std::cout << "File deleted successfully.\n";

                   } else {

                       std::perror("Error deleting file");
                     }

	       }
	}


	/*for(size_t i = 0 ; i < 500; i++){
		
               for(size_t j = 0 ; j <= 10  ; j++ ){
		               std::string to_delete = file_to_delete + std::to_string(i) + "_" + std::to_string(j) + "_red" ;
	
	            // Attempt to delete the file
                  if (std::remove(to_delete.c_str()) == 0) {

                       std::cout << "File deleted successfully.\n";

                   } else {

                       std::perror("Error deleting file");
                     }

	       }
	}*/

	std::string to_remove_2 = "Iteration_data";
	remove(to_remove_2.c_str()) ;
	std::string to_remove_3 = "decay_data" ;
	remove(to_remove_3.c_str()) ;
	std::string to_remove_4 = "neutron_counter" ;
	remove(to_remove_4.c_str()) ;
	remove("Interval_Variation") ;
	remove("mean_free_path") ;
	remove("extracted_energies") ;
	remove("Positions") ;
	remove("production_rate_data") ;
	remove("criticality_of_process") ;

	return 0;
}
