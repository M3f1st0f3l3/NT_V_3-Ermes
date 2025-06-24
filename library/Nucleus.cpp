//
// Created by Antonio Cicchella on 18/11/24.
//

#include "Nucleus.h"

#define neutron_mass 1.0086649158
#define proton_mass 1.00782503224 // In atomic mass unit
#define uma_to_mev_converter 931.5 //1uma=931.5MeV/c^2

Nucleus::Nucleus( int initial_Atomic_number, int initial_Mass_number ){
    this -> mass_number = initial_Mass_number ;
    this -> atomic_number = initial_Atomic_number ;
    this -> neutron_number = mass_number - atomic_number ;
}

double Nucleus::exp_binding_energy( double table_mass ) const {
    return ((atomic_number*proton_mass + neutron_number*neutron_mass) - mass_number)*uma_to_mev_converter/mass_number;
}

double Nucleus::mass_excess( double table_mass ) const {
    return ( table_mass - mass_number )*uma_to_mev_converter ;
}
