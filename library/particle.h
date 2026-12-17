#pragma once 

#ifndef PARTICLE_H
#define PARTICLE_H

#include <array>
#include <cmath>
#include <Director_Cosines.h>

class particle {
private:
    size_t dimension_of_motion = 3 ;
    double Mass;
    /* here we refer to the kinetic energy of the particle */
    double Initial_energy;
    double Energy;
    double Velocity;
    double charge = 0.0 ; //Electric charge of the particle
    std::array<double, 3> Initial_Position{};
    std::array <double, 3> Position{} ;
    std::array<double, 3> Initial_Director_Cosines{} ;
    std::array <double, 3> Director_Cosines{} ;
    std::array <double, 3> Vec_Velocity{} ;




public:
    particle(double mass, double initial_energy, std::array <double, 3> position, std::array <double, 3> director_cosines) : Mass(mass), Initial_energy(initial_energy), Initial_Position(position), Initial_Director_Cosines(director_cosines) 
    {
        Energy = initial_energy ;
        if (Energy < 0) throw("Error, not physycal energy") ;
        if (Energy >= 0) Velocity = std::sqrt(2*Energy/mass) ;
        for (size_t i = 0; i < Director_Cosines.size(); i++) Vec_Velocity[i] = Velocity*Director_Cosines[i];
        Position = Initial_Position ;
        Director_Cosines = Initial_Director_Cosines ;
    } ;
     particle(double mass, double initial_energy, std::array <double, 3> position, std::array <double, 3> director_cosines, double e_charge) : Mass(mass), Initial_energy(initial_energy), Initial_Position(position), Initial_Director_Cosines(director_cosines), charge(e_charge) 
    {
        Energy = initial_energy ;
        if (Energy < 0) throw("Error, not physycal energy") ;
        if (Energy >= 0) Velocity = std::sqrt(2*Energy/mass) ;
        for (size_t i = 0; i < Director_Cosines.size(); i++) Vec_Velocity[i] = Velocity*Director_Cosines[i];
        Position = Initial_Position ;
        Director_Cosines = Initial_Director_Cosines ;

    } ;


    /*This section of the class contains functions which are capable of retrieving private member variables*/
    double get_Energy() ;
    double get_Velocity() ;
    double get_Mass() ;
    double Energy_after_collision(int Target_Atomic_Mass) ;
    double get_length() ;
    std::array <double, 3> get_Vec_Velocity();
    std::array<double,3> get_Position();
    std::array<double, 3> get_Initial_Position();
    std::array<double, 3> get_Director_Cosines();
    std::array<double, 3> get_Initial_Director_Cosinses();


    /* In this section of the class we define functions that enables the update of the private quantityh of the class and the reset of the to their initial values
    - The functions which have the prefix update, will change the internal values to the current ones, given by argument or by a manipulation of the arguments
    - The function which have the prefix reset will have the internal values restored to the initial values
    Note: Initial values, once setted, should never be modified untill the end of the run.
    */


    void update_Energy(double &new_Energy) ;
    void reset_Energy() ;
    void update_Position(std::array <double,3> &new_Position);
    void update_Position(std::array<double, 3> &new_Director_Cosines, double length) ;
    void update_Position(double &length) ;
    void reset_Position();
    void update_Velocity(double &new_Velocity);
    void update_Director_Cosines( const std::array<double, 3> &new_director_cosinse) ;
    void reset_Director_Cosines() ;
    void get_random_direction(gsl_rng *rng) ;

    void reset_Initial_Conditions() ;
    
    

};


#endif