#include <iostream>
#include <string>
#include <fstream>
#include <sstream>
#include <vector>
#include <array>
#include <stdexcept>

template <size_t n>  
class histogram {
    public:
        histogram() = default ;
        void getHistogram( const std::vector <double>& INPUT, const std::array <double, 2>& range ){
            if(n == 0){ 
                throw std::invalid_argument("Number of bins must be greater than zero.");
            }
            double Limit_per_interval = (range[1]-range[0])/(1.0*n) ;
            std::array <double, n+1> intervals{} ;
            for( size_t i = 0; i <= n; i++){
                counts.emplace_back(0) ;
                values.emplace_back(0.0) ;
                intervals[i] += i*Limit_per_interval ;
                
            }
            for( size_t j = 0; j < n; j++){
                // m = minimum ; M = maximum
                double m = intervals[j] ;
                double M = intervals[j+1] ;
                values[j] += (m + M)/2 ;
                for( size_t i = 0; i < INPUT.size() ; i++ ){
                    if( INPUT[i] >= m && INPUT[i] < M ){
                        counts[j]++;
                    }
                }
            }
            /*for( size_t i = 0; i <= n ; i++){
                std::cout << intervals[i] << std::endl;
            }*/
        }

        void printHist() const{
            std::ofstream FILE("centers_histogram", std::ios::app) ;
            for( size_t i = 0; i < n; i++){
                FILE << values[i] << " " << counts[i] << std::endl ;
            }
        }

    private:
        std::vector<double> values ;
        std::vector<int> counts ;

};


int main(){
    std::string file = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_1_100225_tesi_DiffL/criticality_of_process";
    std::ifstream FILE(file) ;
    std::string line ;
    std::string header ;
    std::getline(FILE, header) ;
    std::vector <double> INPUT ;
    std::array <double, 2> range = {0.0, 1.0} ;
    while(std::getline(FILE, line)){
        std::stringstream ss(line) ;
        double dummy[2] ;
        if( ss >> dummy[0] >> dummy[1]){
            INPUT.emplace_back(dummy[0]) ;
        }
    }

    //std::cout << INPUT.size() << std::endl ;
    histogram<20> hist ;
    hist.getHistogram( INPUT, range ) ;
    hist.printHist() ;
    
}