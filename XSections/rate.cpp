#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <array>

void fill_matrices(std::string files, std::vector<double> &cross_section, std::vector<double> &energy, std::vector<double> &error)
{
    std::ifstream file_to_read(files);
    std::string header, line;
    std::getline(file_to_read, header);
    // std::cout << header << std::endl ;
    while (std::getline(file_to_read, line))
    {
        std::stringstream ss(line);
        double dummy[3];
        if (ss >> dummy[0] >> dummy[1] >> dummy[2])
        {
            // std::cout << dummy[0] << dummy[1] << dummy[2] << std::endl;
            energy.emplace_back(dummy[0]);
            cross_section.emplace_back(dummy[1]);
            error.emplace_back(dummy[2]);
        }
    }
}

void means( std::vector<double> &cross_section, std::vector<double> &energy, std::vector<double>& mean_cross_sections ){
    double mean[5] = {0.0, 0.0, 0.0, 0.0, 0.0} ;
    int counter[5] = {0, 0, 0, 0, 0} ;
    // The intervals are [0, 0.025], [0.025, 100], [100, 1e6], [1e6, 20e6], [20e6, 60e6]
    std::array<double, 6> energy_references = {
        0.0,
        0.0253,
        100,
        1e6,
        20e6,
        60e6,
    };

    for( size_t j = 0; j < cross_section.size() ; j++ ){
        for( size_t i = 0; i < energy_references.size() - 1  ; i++ ){
            if( energy_references[i] < energy[j] && energy[j] <= energy_references[i+1] ){
                /*if( counter[i]==0 ){ 
                    std::cout << " [ " << energy_references[i] << ", " << energy_references[i+1] << " ]eV \n" ;
                } 
                if( energy_references[i]==60e6 | energy_references[i+1]==60e6){
                    std::cout << counter[i] << " " ;
                    std::cout << i << " " ;
                }*/
                counter[i] += 1 ;
                mean[i] += cross_section[j] ;
            }
        }
    }

    /*std::cout << mean[0] << " " << mean[1] << " " << mean[2] << " " << mean[3] << std::endl ;
    std::cout << counter[0] << " " << counter[1] << " " << counter[2] << " " << counter[3] << std::endl ;*/

    for( size_t i = 0; i < 5; i++ ){
        if( counter[i] != 0 ){
            mean[i] = mean[i]/(counter[i]*1.0) ;
        }
        mean_cross_sections.emplace_back( mean[i] ) ;
    } 

}

int main()
{
    std::array<std::string, 3> files = {
        "Up_233U_abs_X_sections.txt",
        "Up_233U_fis_X_sections.txt",
        "Up_232Th_abs_X_sections.txt"
    };
    std::array<std::vector<double>, 3> cross_section, energy, error, mean_cross_section;
    double rate[5], second_rate[5] ;
    std::array<double, 6> energy_references = {
        0.0,
        0.025,
        100,
        1e6,
        20e6,
        60e6
    };

    for (size_t i = 0; i < 3; i++)
    {
        fill_matrices( files[i], cross_section[i], energy[i], error[i] ) ;
    }

    // std::cout << energy[0].size() << " " << energy[1].size() << " " << energy[2].size() << " " << energy_references.size() << std::endl;

    for (int i = 0; i < 3; i++)
    {
       means( cross_section[i], energy[i], mean_cross_section[i] );
    }

    //std::cout << mean_cross_section[0].size() << std::endl;

    /*for (size_t i = 0; i < 3; i++)
    {
        for (size_t j = 0; j < mean_cross_section.size()+1; j++)
        {
            std::cout << mean_cross_section[i][j] << " ";
        }
        std::cout << std::endl;
    }*/

    for( size_t j = 0; j < mean_cross_section[0].size() ; j++ ){
            rate[j] = mean_cross_section[2][j]/( mean_cross_section[1][j]+mean_cross_section[0][j]) ; 
            if(mean_cross_section[1][j] != 0 ){
                second_rate[j] = mean_cross_section[0][j]/mean_cross_section[1][j] ;
            } else{
                second_rate[j] = 0 ;
            }
            std::cout << rate[j] << "  " << second_rate[j] << " " << j << std::endl;
    }



    return 0;
}