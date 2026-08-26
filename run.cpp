#include <iostream>
#include <cstdlib>
#include <chrono>


int main(){

	auto start = std::chrono::high_resolution_clock::now() ;
	for( size_t i = 0; i < 1 ; i++ ){
	  std::system("mpirun -n 4 ./build/MyProject") ;
      std::system("mpirun -n 4 ./build/MyProject2") ;
	  std::system("rm To_delete_later") ;
	}
	auto end = std::chrono::high_resolution_clock::now() ;
	std::chrono::duration<double>  duration = end - start ;
	std::cout << "The process duration is " << duration.count() << "s" << std::endl ;

	if( std::system("cp original_input.txt input.txt")==true ){
	   std::cout << "Initial condition re-established" << "\n" ;
	}else {
		std::cerr << "Error: unable to initialize the system" << "\n" ;
	}

	return 0 ;
}
