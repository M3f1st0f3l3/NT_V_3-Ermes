#include <iostream>
#include <sstream>
#include <fstream>
#include <string>
#include <vector>
#include <array>
#include <iomanip>


int main(){
    std::array <std::string, 5> files_path = {"/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_150225_tesi_DiffR/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_160225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_2_160225_tesi_DiffAlpha/","/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_170225_tesi_DiffAlpha/", "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_180225_tesi_DiffAlpha/"} ;
    std::string filename = "output.txt" ;

    std::array <std::vector <double>, 5> input ;
    //std::array <double, 10> lenght = {10, 20, 30, 40, 50, 60, 70, 80, 90, 100};
    //std::array <double, 5> radii = {20, 25, 30, 35, 40} ;
    std::array <double, 5> parameter ={0.05, 0.35, 0.65, 0.95, 1.25} ;
    size_t index = 0;
    for( auto i:files_path){
        std::string line ;
        std::string file = i + filename;
        std::ifstream FILE(file) ;
        std::string skipping_line ;
        std::getline(FILE, skipping_line) ;
        while(std::getline(FILE, line)){
            std::stringstream ss(line) ;
            double dummy[8] ;
            if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4] >>  dummy[5] >> dummy[6] >> dummy[7]){
                input[index].emplace_back(dummy[3]);
                input[index].emplace_back(dummy[4]);
            }
        } 
        index++ ;
    }

    for( size_t i = 0; i < input.size(); i++ ){
        std::cout << std::setprecision(3) << input[i][1]/input[i][0] << "  " << parameter[i] << " " << input[i][1] << " "<< input[i][0] << std::endl;
    }

    return 0;
}
