#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <vector>
#include <chrono>
#include <iomanip>


// Forward declaration of criticality
double criticality(int degree, double production_rate );
double criticality_with_bisection( int degree, double production_rate );
double criticality_Newton( int degree, double production_rate ) ;

int main(){
  int degree = 7 ;
  int Iteration = 18 ;
  double N_incidents = 5*864e18 ;
  double N_produced = 0.0 ;
  std::string file = "Position_of_fissions_" ;
  std::vector<std::string> files ;
  for( size_t i = 0; i < degree; i++ ){
    std::string dummy = file + std::to_string(Iteration) + "_" + std::to_string(i) ;
    files.emplace_back(dummy) ;
  }
  for ( auto i:files ){
    std::ifstream file_to_read( i ) ;
    std::string line ;
    while( std::getline(file_to_read, line) ){
      std::stringstream ss(line) ;
      double dummy[6] ;
      if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4] >> dummy[5] ){
          N_produced += dummy[3] ;
      }
    }
    file_to_read.close() ;
  }

  double production_rate = N_produced/N_incidents ;
  auto start = std::chrono::high_resolution_clock::now();  
  double critic = criticality( degree, production_rate ) ;
  auto end = std::chrono::high_resolution_clock::now();

  std::chrono::duration<double> duration = end - start;
  std::cout << "The criticality is " << critic << std::endl ; 
  std::cout << "For rate: " << production_rate << " and degree: " << degree << std::endl;
  std::cout << "In " << duration.count() << "s" << std::endl ;

  /*auto start_1 = std::chrono::high_resolution_clock::now(); 
  critic = criticality_with_bisection( degree, production_rate ) ;
  auto end_1 = std::chrono::high_resolution_clock::now(); 
  std::chrono::duration<double> duration_1 = end_1 - start_1 ;
  std::cout << "The criticality is " << critic << std::endl ; 
  std::cout << "For rate: " << production_rate << " and degree: " << degree << std::endl;
  std::cout << "In " << duration_1.count() << "s" << std::endl ;
  */

  auto start_2 = std::chrono::high_resolution_clock::now(); 
  critic = criticality_Newton( degree, production_rate ) ;
  auto end_2 = std::chrono::high_resolution_clock::now(); 
  std::chrono::duration<double> duration_2 = end_2 - start_2 ;
  std::cout << std::setprecision(10) << "The criticality is " << critic << std::endl ; 
  std::cout << "For rate: " << production_rate << " and degree: " << degree << std::endl;
  std::cout << "In " << duration_2.count() << "s" << std::endl ;
  return 0 ;
}

double criticality( int degree, double production_rate ){
  double critic = 0 ;

  if (degree < 0) {
    std::cerr << "Error: unable to solve the equation for a negative index" << "\n";
  }


  /* We want to solve the equation k^{degree+1}-k*(production_rate+1) + production_rate = 0 */
  double precision = 1e-6 ;
  bool on_off = true ;
  size_t trial = 100000000 ;
  auto polynomial = [ degree, production_rate ]( double k ){
      return (std::pow( k, degree + 1 ) - k*(production_rate + 1) + production_rate ) ;
  } ;
  auto minimum = [ degree, production_rate ](){
      auto fraction = (( production_rate + 1.0 )/( degree + 1.0 )) ;
      return std::pow( fraction, 1/(degree*1.0) )  ;
  } ; 
  srand(55) ;
  size_t i = 0 ;
  double maximum_k = minimum() ;
  double minimum_k = 0.0 ;

  while( on_off ){
    double r = drand48()*(maximum_k - minimum_k) ;
    double confront ;
    confront = polynomial(r) ;
    if (std::abs(confront) <= precision ){
      critic = r ;
      on_off = false ;
    } else{
      if( confront < 0.0 ){
        maximum_k = r ;
      } else if ( confront > 0.0 ){
        minimum_k = r ;
      }
    }
    i++ ;
    if( i > trial ){
      on_off = false ;
      std::cerr << "Error: unable to find the root" << "\n" ;
    }
  }

  return critic ;

}

double criticality_with_bisection( int degree, double production_rate ){
  double critic = 0 ;

  if (degree < 0) {
    std::cerr << "Error: unable to solve the equation for a negative index" << "\n";
  }

  /* We want to solve the equation k^{degree+1}-k*(production_rate+1) + production_rate = 0 */
  double precision = 1e-3 ;
  //size_t trials = 100000000 ;
  bool on_off = true ;

  auto polynomial = [ degree, production_rate ]( double k ){
      return (std::pow( k, degree + 1 ) - k*(production_rate + 1) + production_rate ) ;
  } ;
  auto minimum = [ degree, production_rate ](){
      auto fraction = (( production_rate + 1.0 )/( degree + 1.0 )) ;
      return std::pow( fraction, 1/(degree*1.0) )  ;
  } ; 

  double maximum_k = minimum() ;
  double minimum_k = 0.0 ;
  size_t i = 0 ;

  if( polynomial( minimum_k )*polynomial( maximum_k ) <= 0 && degree < 10 ){
    while( (maximum_k - minimum_k) > precision ){
       critic = (maximum_k - minimum_k)/2 ;
      
       if( std::abs(polynomial(critic)) <= precision ){
        break ;
      }

       if( polynomial(critic) > 0 ){
        minimum_k = critic ;
       } else {
        maximum_k = critic ;
      }

      i++ ;
      /*if( i > trials ){
        break ;
      }*/
    }
  } else if( degree >= 10 ){
      critic = 1/( production_rate + 1 ) ;
  }

  std::cout << "Trials: " << i << "\n" ;

  return critic ;
}


double criticality_Newton( int degree, double production_rate ){

  double precision = 1e-10 ;
  double critic = 0 ;

  auto polynomial = [ degree, production_rate ]( double k ){
      return double (std::pow( k, degree + 1 ) - k*(production_rate + 1) + production_rate ) ;
  } ;
  auto derivative = [ degree, production_rate ]( double k ){
      return double ((degree + 1)*std::pow(k, degree) - production_rate - 1 ) ;
  };
  auto minimum = [ degree, production_rate ](){
      auto fraction = (( production_rate + 1.0 )/( degree + 1.0 )) ;
      return std::pow( fraction, 1/(degree*1.0) )  ;
  } ; 

  double minimum_k = 0.0 ;
  double maximum_k = minimum() ;

  while( std::abs(polynomial(minimum_k)) > precision ){
      double x_k = minimum_k - polynomial(minimum_k)/derivative(minimum_k) ;
      minimum_k = x_k ;
      critic = minimum_k ;
  }

  return critic ;
}