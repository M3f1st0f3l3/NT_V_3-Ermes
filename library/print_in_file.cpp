#include <iostream>
#include <armadillo>
#include <fstream>
#include <string>
#include <iomanip>
#include "path.h"

void core_printing (std::ofstream& file, std::string& filename ){
    std::string directory_of_printing = results_directory ;
    std::string FILE = directory_of_printing + filename ;
    file.open( FILE, std::ios::app ) ;
    if( !file ){
        std::cerr << "Error: unable to open the file: " << FILE << std::endl ;
    }

}
void write_in_file(std::ofstream& file, size_t &index, std::array<double, 3> &position, double &Neutrons_produced, double &E_residual, double &mean_neutrons ){

    file << std::setprecision(4) << position[0] << " " << position[1] << " " << position[2] << " " << Neutrons_produced << " " << E_residual << " " << mean_neutrons << " " << index << std::endl;

}


void write_in_file(std::ofstream& file, size_t &index, std::array<double, 3> &position, double &Neutrons_produced, double &E_residual, double &mean_neutrons, const unsigned int reaction_channel_index ){

   file << std::setprecision(5) << position[0] << " " << position[1] << " " << position[2] << " " << Neutrons_produced << " " << E_residual << " " << mean_neutrons << " " << index << " " << reaction_channel_index << std::endl;
    
}

void write_in_file(std::ofstream&file, size_t &index, std::array<double, 3> &position, double &Neutrons_produced, std::pair<double,double> &coupled_energies, const unsigned int reaction_channel_index){

  double E_1 = coupled_energies.first ;
  double E_2 = coupled_energies.second ;
   file << std::setprecision(5) << position[0] << " " << position[1] << " " << position[2] << " " << Neutrons_produced << " " << E_1 << " " << E_2 << " " << reaction_channel_index << std::endl ;

}

void print_Matrices( arma::mat & matrice ){
    size_t rows = matrice.n_rows ;
    size_t cols = matrice.n_cols ;

    std::string file_name = "printed_matrix" ;
    std::ofstream FILE ;
    core_printing( FILE, file_name ) ;

    for( size_t i = 0; i < rows; i ++ ){
        for( size_t j = 0; j < cols; j++ ){
            FILE << std::setprecision(6) << matrice(i, j) << "  " ;
        }
        FILE << std::endl ;
    }
    FILE << std::endl << std::endl ;
    FILE.close() ;
}
