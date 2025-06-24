#include <iostream>
#include <armadillo>
#include <fstream>
#include <string>
#include <iomanip>

void core_printing (std::ofstream& file, std::string& filename ){
    std::string directory_of_printing = "results/" ;
    std::string FILE = directory_of_printing + filename ;
    file.open( FILE, std::ios::app ) ;
    if( !file ){
        std::cerr << "Error: unable to open the file: " << FILE << std::endl ;
    }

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