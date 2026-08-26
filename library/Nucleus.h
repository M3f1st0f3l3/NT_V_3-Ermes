//
// Created by Antonio Cicchella on 18/11/24.
//
#pragma once
#ifndef NUCLEUS_H
#define NUCLEUS_H

#include <particle.h>

class Nucleus {
    private:
        int atomic_number ;
        int neutron_number ;
        int mass_number ;
        double energy_density_parameter ;

    public:

        Nucleus( int &initial_Atomic_number, int &initial_Mass_number );
        int get_MassNumber() const {return mass_number ; };
        int get_AtomicNumber() const {return atomic_number ; };
        int get_NeutronNumber() const {return neutron_number ;} ;
        double get_EnergyDensityParameter() ;
        double exp_binding_energy(double table_mass) const;
        double mass_excess(double table_mass) const;
        double weizsacker_binding_energy() ;
        double excitation_energy(double incident_particle_energy) ;
};



#endif //NUCLEUS_H
