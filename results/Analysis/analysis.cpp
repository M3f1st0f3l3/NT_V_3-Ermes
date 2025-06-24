#include<iostream>
#include <cmath>
#include <string>
#include <iostream>
#include <vector>
#include <sstream>
#include <fstream>

void vector_from_a_file(std::ifstream& File_to_read, std::vector<std::vector<double>>& data ){
    std::string line ;
    while( std::getline(File_to_read, line)){
        std::stringstream ss(line) ;
        double first, second, third, fourth ;
        while( ss >> first >> second >> third >> fourth ){
            data[0].emplace_back(first) ;
            data[1].emplace_back(second) ;
            data[2].emplace_back(third) ;
            data[3].emplace_back(fourth) ;
        }
    }
}

double mean(const std::vector<double>& vec){
    double n = vec.size()*1.0 ;
    double Mean = 0.0 ;
    for( auto i:vec){
        Mean +=i ;
    }

    if (n == 0){
        std::cerr << "Invalid vector \n";
        return 0 ;
    }

    return Mean/n ;
}

double variance (const std::vector<double>& vec){
    double n = vec.size()*1.0 ;
    double Mean = mean(vec) ;
    double Var = 0.0 ;
    for( auto i:vec){
        Var+=(i-Mean)*(i-Mean);
    }

    if (n == 0){
        std::cerr << "Invalid vector \n";
        return 0 ;
    }

    return Var/n ;

}

double std_deviation(const std::vector<double>& vec){
    return std::sqrt(variance(vec)) ;
}

void single_probabilities( std::vector<double> & to_fill, std::vector<double>& number_of_events, std::vector<double>&  total_trials ){
    if( number_of_events.size() != total_trials.size()){
        std::cerr << "Prohibited operation, control the data \n";
        exit(1) ;
    }
    
    for( size_t i = 0; i < number_of_events.size(); i++){
        to_fill.emplace_back(number_of_events[i]/total_trials[i]) ;
    }
}

double sigma_binomial(double p, double lenght){
    return sqrt(p*(1-p)/lenght) ;
}

int main(){
    std::string path =  "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/" ;
    std::string file = path + "neutron_counter" ;
    std::ifstream FILE_TO_READ(file) ;
    if (FILE_TO_READ.is_open() == false){
        std::cerr << "File not found \n" ;
        return -1 ;
    }
    std::vector<std::vector<double>> N (4) ;
    vector_from_a_file(FILE_TO_READ, N ) ;
    double mean_N_fis = mean(N[0]) ;
    double mean_N_leak = mean(N[1]) ;
    double mean_N_abs = mean(N[2]) ;
    double mean_N_tot = mean(N[3])*N[3].size() ;
    double P_fis = mean_N_fis/mean_N_tot; 
    double P_abs = mean_N_abs/mean_N_tot; 
    double P_leak = mean_N_leak/mean_N_tot ;
    double sigma_fis = 0.6745*std_deviation(N[0])/mean_N_tot ;
    double sigma_abs = 0.6745*std_deviation(N[1])/mean_N_tot ;
    double sigma_leak = 0.6745*std_deviation(N[2])/mean_N_tot;
    double sigma_tot = 0.6745*std_deviation(N[3])/mean_N_tot ;

    std::cout << "Total probability considering first the mean of all the number of processes \n" ;
    std::cout << "Prob.     sigma \n" ;
    std::cout << P_fis << "  " << sigma_fis  <<  "  \n" << P_abs << "  " << sigma_abs<<  "  \n" << P_leak << "  " << sigma_leak << "\n" ;
    std::cout << sigma_tot << std::endl;

    std::vector<double> P_fis_single ;
    std::vector<double> P_abs_single ;
    std::vector<double> P_leak_single ;
    single_probabilities(P_fis_single, N[0], N[3]) ;
    single_probabilities(P_leak_single, N[1], N[3]) ;
    single_probabilities(P_abs_single, N[2], N[3]) ;

    double mean_P_fis, mean_P_abs, mean_P_leak ;
    mean_P_fis = mean(P_fis_single) ;
    mean_P_abs = mean(P_abs_single) ;
    mean_P_leak = mean(P_leak_single) ;
    sigma_abs = 0.6745*std_deviation(P_abs_single) ;
    sigma_fis = 0.6745*std_deviation(P_fis_single) ;
    sigma_leak = 0.6745*std_deviation(P_leak_single) ;

    std::cout << "Total probability considering the mean of all the probabilities \n" ;
    std::cout << "Prob.     sigma \n" ;
    std::cout << mean_P_fis << "  " << sigma_fis  <<  "  \n" << mean_P_abs << "  " << sigma_abs<<  "  \n" << mean_P_leak << "  " << sigma_leak << "\n" ;

    size_t n, m, l ;
    n = P_abs_single.size() ;
    m = (n+1)/2 ;
    l = n - m ;

    std::vector<double> p_interval_1(m) ;
    std::vector<double> p_interval_2(l) ;

    for( size_t i = 0; i < n; i++){
        if( i < m ){
            p_interval_1.emplace_back(P_fis_single[i]) ;
        } else if (i >= m) {
            p_interval_2.emplace_back(P_fis_single[i]) ;
        }
    }

    /*for( size_t i = 0; i < N[0].size(); i++){
        std::cout << sigma_binomial(P_fis_single[i], N[3][3]) << "  " << sigma_binomial(P_abs_single[i], N[3][3]) << "  " << sigma_binomial(P_leak_single[i], N[3][3]) << std::endl ;
    } */
   std::cout << sigma_binomial(mean_P_abs, mean_N_tot) << " " << sigma_binomial(mean_P_fis, mean_N_tot) << " " << sigma_binomial(mean_P_leak, mean_N_tot) << "\n";


    return 0 ;

}