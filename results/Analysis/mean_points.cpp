#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <string>

class data{
    public:
        void loaddata(const std::string& FILENAME) ;
        double DAT(int i, int j) ;
        double size(int i) ;
        std::vector <double> cols ;
        void getCols( size_t i) ;
        ~data() = default ;
    private:
        std::vector<std::vector<double>> DATA{} ;
};

void unique_indexes(std::vector<double>& index, std::vector<double>& index_reference){
    int reference = 0 ;
    for( auto i:index_reference ){
        if( i == reference ){
            index.emplace_back(i) ;
            reference++;
        } 
        
    }
}

void mean_points_array( std::vector<double>& means, std::vector<double>& index_red, std::vector<double> values, std::vector<double> indexes ){
    auto mean = [](std::vector<double> v){
        double sum = 0.0 ;
        for( auto i:v){ sum+=i ;}
        if (v.size()!=0){
            return sum/v.size();
        }
        return 0.0;
    } ;
    size_t index = 0 ;
    for( size_t i = 0; i < index_red.size(); i++){
        std::vector<double> temporary_array ;
        size_t last_index_memo = 0 ;
        for( size_t j = index; j < indexes.size(); j++){
            if( index_red[i] == indexes[j] ){
                temporary_array.emplace_back(values[j]) ;
                last_index_memo = j ;
            }
        }
        index = last_index_memo ;
        means.emplace_back(mean(temporary_array)) ;
    }

}

int main(){
    
    std::string filename = "/Users/antoniocicchella/Programs/Codes/C++/NT_V_2_2/results/run_10years/Interval_Variation" ;
    data DATASET ;
    DATASET.loaddata(filename) ;
    DATASET.getCols(0) ;
    std::vector<double> th232_conc = DATASET.cols ; 
    DATASET.getCols(1) ;
    std::vector<double> th233_conc = DATASET.cols ;
    DATASET.getCols(2) ;
    std::vector<double> Pa233_conc = DATASET.cols ;
    DATASET.getCols(3) ;
    std::vector<double> U233_conc = DATASET.cols ;
    DATASET.getCols(6) ;
    std::vector<double> T = DATASET.cols ;
    std::vector<double> index ; 
    unique_indexes(index, T) ;
    std::vector<double> D ;
    for( size_t i = 0; i < th232_conc.size(); i++ ){
        double diff = U233_conc[i] - Pa233_conc[i] ;
        D.emplace_back(diff) ;
    }
    //std::cout << index.size() << "\n";
    std::vector<double> mean_values ;
    mean_points_array( mean_values, index, D, T) ;
    for( size_t i = 0; i < index.size(); i++){
        std::cout << mean_values[i] << " " << index[i] << " \n";
    }


    return 0;
    //std::cout << DATASET.DAT(0,0) << " "<< DATASET.size(0) << " " << DATASET.size(1) << "\n";


    /*std::vector<std::vector<double>> dat(5) ;
    std::string line ;
    std::ifstream FILENAME(filename) ;
    while(std::getline(FILENAME, line)){
        std::stringstream ss(line) ;
        double dummy[5] ;
        if( ss >> dummy[0] >> dummy[1] >> dummy[2] >> dummy[3] >> dummy[4]){
            std::cout << dummy[0] << " ";
            dat[0].emplace_back(dummy[0]);
            dat[1].emplace_back(dummy[1]);
            dat[2].emplace_back(dummy[2]);
            dat[3].emplace_back(dummy[3]);
            dat[4].emplace_back(dummy[4]);
        }
    }
    std::cout << "\n" ;
    std::cout << dat[0][0] << "\n";*/
    
}

size_t columns(const std::string& FILENAME, char delimeter){
    std::fstream To_Read(FILENAME) ;
    std::string line ;
    std::getline(To_Read, line) ;
    int counter = 0 ;
    for( size_t i = 0; i < line.size(); i++){
        if(line.at(i) == delimeter){
            counter++ ;
        }
    }
    To_Read.close() ;
    return counter+1 ;
}

void data::loaddata(const std::string& FILENAME){

    char delimeter = ' ' ;
    size_t counter = columns(FILENAME, delimeter) ;
    DATA.resize(counter) ;
    std::ifstream To_Read(FILENAME) ; 
    std::string lineprime ;
    while(std::getline(To_Read, lineprime)){
        std::stringstream ss(lineprime) ;
        
        double value = 0;
        size_t sec_counter = 0 ;
        while( ss >> value ){
            DATA[sec_counter].emplace_back(value) ;
            sec_counter++ ;
        }
        sec_counter = 0;

    }

}

double data::DAT(int i, int j){
    return DATA[i][j] ;
}

double data::size(int i){
    return DATA[i].size() ;
}

void data::getCols(size_t i){
    if (cols.size()!=0){
        cols.clear() ;
    }
    if (cols.size()==0){
        cols = DATA[i] ;
    }
}