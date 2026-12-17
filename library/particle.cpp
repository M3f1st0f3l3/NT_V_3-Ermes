#include <particle.h>
#include <NT_functions.h>

double particle::get_Energy() { return this->Energy ;} ;
double particle::get_Velocity(){ return this->Velocity; } ;
double particle::get_Mass() { return this->Mass; };

double particle::Energy_after_collision(int Target_Atomic_Mass){
    double Energy = this->Energy * (1-fraction(Target_Atomic_Mass)) ;
    this->update_Energy(Energy) ;
    return Energy ;

};

double particle::get_length(){
    double lenght = 0.0 ;
    for(size_t i = 0 ; i < this->dimension_of_motion; ++i) lenght += (this->Position[i])*(this->Position[i]) ;
    return std::sqrt(lenght) ;

}

std::array <double, 3> particle::get_Vec_Velocity() { return this->Vec_Velocity; };
std::array <double, 3> particle::get_Position() {return this->Position ; } ;
std::array<double, 3> particle::get_Initial_Position(){return this->Initial_Position ; };
std::array<double, 3> particle::get_Director_Cosines(){ return this->Director_Cosines; } ;
std::array<double, 3> particle::get_Initial_Director_Cosinses() {return this->Initial_Director_Cosines ; };


void particle::update_Energy(double &new_Energy) { 
    this->Energy=new_Energy;
    double Velocity = std::sqrt(2*this->Energy/this->Mass); 
    this->update_Velocity(Velocity);

};

void particle::reset_Energy(){ 
    this->Energy = this->Initial_energy ;
    this->Velocity = std::sqrt(2*this->Energy/this->Mass); 
    for (size_t i = 0; i < this->Director_Cosines.size() ; i++){ 
      this->Vec_Velocity[i]=(this->Velocity)*(this->Director_Cosines[i]);
    }
} ;

void particle::update_Position(std::array <double,3> &new_Position){ this->Position=new_Position ;};

void particle::update_Position(std::array<double, 3> &new_Director_Cosines, double length){
    for (size_t i = 0; i < new_Director_Cosines.size(); i++) {
      this->Position[i] +=  length * new_Director_Cosines[i] ;
   }
} ;

void particle::update_Position(double &length){
    for (size_t i = 0; i < this->Director_Cosines.size(); i++) this->Position[i] +=  length * this->Director_Cosines[i] ; 
} ;

void particle::reset_Position() {this->Position=this->Initial_Position; } ;

void particle::update_Velocity(double &new_Velocity) {

    this -> Velocity = new_Velocity ;
    double velocity = this->Velocity ; 
    this-> Energy = 0.5*(this->Mass)*velocity*Velocity ;
        for (size_t i = 0; i < this->Director_Cosines.size() ; i++){ 
            this->Vec_Velocity[i] = velocity*(this->Director_Cosines[i]);
   }
};

void particle::update_Director_Cosines(const std::array<double,3> &new_director_cosines){

    this->Director_Cosines = new_director_cosines ;
    double velocity = this->Velocity ;
    for(size_t i = 0; i < 3; i++) {
      this->Vec_Velocity[i] = velocity*Director_Cosines[i];
   }

}

void particle::reset_Director_Cosines(){ 
    (this->Director_Cosines)=(this->Initial_Director_Cosines);
    for(size_t i = 0; i < (this->Director_Cosines).size(); i++){
        this->Vec_Velocity[i] = (this->Velocity)*(this->Director_Cosines[i]); 
    }
 }

 void particle::get_random_direction(gsl_rng *rng){
    found_director_cosines(this->Director_Cosines, rng) ;
    double modulus_position = this->get_length() ;
    for(size_t i = 0; i < this->Director_Cosines.size(); ++i){   
         
         this->Vec_Velocity[i] = (this->Velocity)*(this->Director_Cosines[i]) ;
    }
 }

 void particle::reset_Initial_Conditions(){
    this->reset_Director_Cosines() ;
    this->reset_Energy() ;
    this->reset_Position() ;

 }
