#include <iostream>
#include <string>
#include <fstream>
#include <vector>
#include <sstream>
#include <chrono>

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

double cross_section_from_file( std::string &filename , double Energy_reference) {
  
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
            X_section = dummy_2 ;
          }
          return X_section ;

        }
    }
  }
  if(X_section <= 0.0 ) {
    return 0.0 ;
  }

  return X_section ;
}

double find_in_tuple( double energy_to_compare, std::vector<std::tuple <double, double, double> >& data){
    for( size_t i = 0; i < data.size()-1; i++){
        auto [E_i, s_i, d_i] = data[i]; 
        size_t j = i+1 ;
        auto [E_j, s_j, d_j] = data[j]; 
        if(  energy_to_compare >= E_i && energy_to_compare < E_j){
                double m = (s_i-s_j)/(E_i - E_j) ;
                double q =(s_j*E_i-s_i*E_j)/(E_i - E_j) ;
                return energy_to_compare*m+q ;
        }
    }
    return 0.0;
}

int main(){
    std::string path = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/XSections/";
    std::array<std::string, 3> files = {path + "Up_232Th_abs_X_sections.txt",
        path + "Up_232Th_fis_X_sections.txt",
        path + "Up_232Th_el_X_sections.txt"
    } ;
    for( auto i:files){
        std::vector<std::tuple <double, double, double> > data ;
        auto start = std::chrono::high_resolution_clock::now() ;
        fill_vector_from_file(data, i) ;
        auto end = std::chrono::high_resolution_clock::now() ;
        std::chrono::duration<double>  duration = end - start ;
        std::cout << duration.count() << std::endl ;
        start = std::chrono::high_resolution_clock::now() ;
        double sigma_ex = find_in_tuple(12e6, data) ;
        end = std::chrono::high_resolution_clock::now() ;
        std::cout << sigma_ex << " " << data.size() << " \n" ; 
        duration = end - start ;
	      std::cout << "The process duration w method 1 is" << duration.count() << "s" << std::endl ;

        start = std::chrono::high_resolution_clock::now() ;
        std::cout << cross_section_from_file(i, 12e6) << "\n" ;
        end = std::chrono::high_resolution_clock::now() ;
        duration = end - start ;
	    std::cout << "The process duration w method 2 is " << duration.count() << "s" << std::endl ;        
    }


    return 0;

}