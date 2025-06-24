//
// Created by Antonio Cicchella on 18/11/24.
//
#pragma once
#ifndef NUCLEUS_H
#define NUCLEUS_H


class Nucleus {
    private:
        int atomic_number ;
        int neutron_number ;

    public:
        int mass_number ;
        Nucleus( int initial_Atomic_number, int initial_Mass_number ) ;
        double exp_binding_energy(double table_mass) const;
        double mass_excess(double table_mass) const;
};



#endif //NUCLEUS_H
