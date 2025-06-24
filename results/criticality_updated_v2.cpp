#include <iostream>
#include <string>
#include <fstream>
#include <sstream>
#include <vector>
#include <functional>

double Newton( double & a, double & b, std::function<double (double&)> function , std::function< double (double&)> derivative ) {
    double critic = 0.0 ;
    double minimum_k = a ;
    double precision = 1e-12 ;
    double x_k ; //This will be the point to update each time to find the function zeros
    std::cout << function(minimum_k) << " "<< derivative(minimum_k) << "\n" ;
    while( function(minimum_k) > precision ){
        if( x_k > b & x_k < a ){
            break;
        }
        x_k = minimum_k - function(minimum_k)/derivative(minimum_k) ;
        //std::cout << x_k << "\n" ;
        minimum_k = x_k ;
        critic = minimum_k ;
        //std::cout << minimum_k << "\n" ;
    }
    /*if( minimum_k <= b ){
        critic = minimum_k ;
    } else {
        std::cerr << "Error: unable to find the root of the function, please control the input or the function chosen" << "\n" ;
        return -1 ;
    } */
    
    return critic ;
}

double N_prod( int& Iteration, int& degree ) {
    double N = 0.0 ;
    std::string directory = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/" ;
    std::string file_prefix = directory + "Position_of_fissions_" ;
    std::vector <std::string> files ;
    
    for( size_t j = 0; j < degree; j++ ){
        std::string dummy = file_prefix + std::to_string(Iteration) + "_" + std::to_string(j) ;
        std::cout << dummy << "\n" ;
        files.emplace_back(dummy);
    }

    for( auto i : files ){
        std::ifstream file_to_read( i ) ;
        std::string line ;
        //std::cout << "In loop \n" ;
        while( std::getline(file_to_read, line) ){
            std::stringstream ss(line) ;
            double dummy[6] ;
            if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4] >> dummy[5] ) {
                //std::cout << dummy[3] << "\n";
                N += dummy[3] ;
            }
        }
    }
    //std::cout << N << "\n" ;
    return N ;
}

double criticality( int& Iteration, int& degree, double& N_incidtents ) {
    
    double critic = 0.0 ;
    double N_produced = N_prod( Iteration, degree ) ; 
    std::cout << N_produced << "\n" ;

    double production_rate = N_produced/N_incidtents ;
    auto polynomial = [degree, production_rate]( double k ){
        return ( std::pow(k, degree + 1 ) - k*(production_rate + 1) + production_rate ) ;
    } ;

    auto derivative = [degree, production_rate]( double k ){
        return ( ( degree + 1 )*std::pow(k, degree ) - production_rate - 1 ) ;
    } ;

    auto minimum =[degree, production_rate]( ) {
        auto fraction = (( production_rate + 1.0 )/( degree + 1.0 )) ;
        return std::pow( fraction, 1/(degree*1.0) );
    };
    std::cout << minimum() << "\n" ;
    double lower_limit, upper_limit ;
    lower_limit = 0.0 ;
    if( minimum() > 1 ){
        upper_limit = 1.0 ;
    } else {
        upper_limit = minimum() ;
    }

    critic = Newton(lower_limit, upper_limit, polynomial, derivative ) ;

    return critic ;
}

int main(){
  int degree = 7 ;
  int Iteration = 18 ;
  double N_incidents = 5*864e18 ;
  double critic = criticality(Iteration, degree, N_incidents) ;
  std::cout << critic << "\n" ;
  return 0 ;

}