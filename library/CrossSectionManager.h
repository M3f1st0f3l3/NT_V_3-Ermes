//Created by Antonio Cicchella in 08/02/25

#ifndef CROSS_SECTION_MANAGER_H
#define CROSS_SECTION_MANAGER_H

#include <map>
#include <vector>
#include <tuple>
#include <iostream>
#include <string>
#include <fstream>
#include <sstream>

class X_Sec_manager {
    public: 
        static X_Sec_manager& getInstance() {
            static X_Sec_manager istance;
            return istance ;
        }
        const std::map<int, std::vector< std::tuple <double, double, double>>>& getXsec() const {
            return  data ;
        } ;
    
    private:
        std::map<int, std::vector< std::tuple <double, double, double>>> data ;
        X_Sec_manager() {
            load_Data() ;
        }
        void load_Data(){
            std::string path = "XSections/" ;
            std::array <std::string, 5> Elements = {
                "Up_16o_", "Up_232Th_", "Up_233Th_", "Up_233Pa_", "Up_233U_"
            } ;
            std::string ending = "_X_sections.txt" ;
            std::array <std::string, 4> cases = {
                "el", "fis", "abs", "n2n"
            } ;
            std::vector <std::string> files ;

            for( size_t j = 0; j < Elements.size(); j++){
                for( size_t i = 0; i < cases.size(); i++){
                    std::string complete_file = path + Elements[j] + cases[i] + ending ;
                    files.emplace_back(complete_file) ;
                }
            }

            int map_index = 0 ; //key to the map elements

            for( auto filename: files){

                std::ifstream FILENAME(filename) ;
                std::string header ;
                std::string line;

                if( !FILENAME.is_open()){
                    std::cerr << "\Error: unable to open the file" ;
                    continue ;
                }

                getline(FILENAME, header) ; 
                while( getline(FILENAME, line)){
                  double energy, cross_sec, errors ;
                  std::stringstream ss(line) ;
                  if ( ss >> energy >> cross_sec >> errors ){
                        data[map_index].emplace_back(energy, cross_sec, errors ) ;
                  }
                }
                map_index++ ;
            }
        }

        X_Sec_manager( const X_Sec_manager& ) = delete ;
        X_Sec_manager& operator=(const X_Sec_manager&) = delete ;
} ;


#endif