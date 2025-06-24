#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>

int main(){
    std::vector <double> N_fis  ;
    std::vector <double> N_leak  ;
    std::vector <double> N_abs  ; 
    std::vector <double> N_tot  ;

    std::string file = "neutron_counter" ;
    std::ifstream FILE(file) ;
    std::string line ;

    while ( getline(FILE, line) )
    {
        std::stringstream ss(line) ;
        double dummy[5] ;
        if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4] ){
            /*for( size_t i = 0; i < 5 ; i++ ){
                std::cout << dummy[i] << " " ;
            }
            std::cout << std::endl;*/
            N_fis.emplace_back(dummy[0]) ;
            N_leak.emplace_back(dummy[1]) ;
            N_abs.emplace_back(dummy[2]) ;
            N_tot.emplace_back(dummy[3]) ;
        }
    }
    std::cout << "Step 1 done correctly" << "\n" ;
    FILE.close() ;
    int counter = 0 ;
    //size_t size = N_fis.size() ;
    //std::cout << N_fis[0] << " " << N_abs[0] << " " << N_leak[0] << " " << std::endl ;
    for( size_t i = 0; i < N_fis.size(); i++ ) {
        //std::cout << "Step " << i << " of " << N_fis.size() << std::endl ;
        if( (N_fis[i] - N_tot[i]) >= 1 ){
            std::cerr << "Error: the number of fissions is higher thant the number of neutrons. Problem at line " << i + 1 << std::endl ;
            counter++ ;
        } else if( (N_abs[i] - N_tot[i]) >= 1 ){
            std::cerr << "Error: the number of absorptions is higher thant the number of neutrons. Problem at line " << i + 1 << std::endl ;
            counter++ ;
        } else if( (N_leak[i] - N_tot[i]) >= 1 ){
            std::cerr << "Error: the number of leakages is higher thant the number of neutrons. Problem at line " << i + 1 << " The subtraction result is " << (N_leak[i] - N_tot[i]) << std::endl ;
            counter++ ;
        }
    }
    std::cout << "Problems with " << counter << " lines out of " << N_fis.size() + 1 << "(" << counter*100.0/N_fis.size() << "%) \n" ;

    bool condition = (counter*1.0/N_fis.size())==0.0 ;
    if( condition ){
        std::cout << "step 2 done correctly without incongruences \n" ; 
    }

    const size_t size = N_abs.size() ;
    counter = 0 ;
    double epsilon = 0.05 ;
    for( size_t i = 0; i < size ; i++ ){
        double sum = N_abs[i] + N_fis[i] + N_leak[i] ;
        double abs_difference = std::abs(sum - N_tot[i])/N_tot[i] ;
        if( abs_difference > epsilon ){
            std::cout << "The sum is over the limit of " << epsilon << " in the line " << i+1 << ". Indeed the difference is " << abs_difference << "\n" ;
            counter++ ;
        }

    }
    double percent = counter*100.0/size ;
    std::cout << percent << "% \n" ;

    return 0 ;
    
}