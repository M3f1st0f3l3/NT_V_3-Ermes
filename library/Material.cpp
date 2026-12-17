//#include "NT_functions.h"
#include <iostream>
#include "Material.h"
#include <vector>
#include "constants.h"
// This class will evaluate the density of the material in terms of particle per cm3
// #define Avogadro_Number 6.02214076e23
Material::Material( std::vector <Nucleus>& Nuclei , std::vector <int> &Stechiometric_coefficients, double mass, double volume ) {
    this -> Nuclei = Nuclei ;
    this -> Stechiometric_coefficients = Stechiometric_coefficients ;
    this -> mass = mass ;
    this -> volume = volume ;
    evaluate_density() ;
}

void Material::evaluate_density() {

    double total_mass = 0.0 ; //in g/mol
    for( size_t i = 0;  i < Nuclei.size(); i++ ) {
        total_mass += Stechiometric_coefficients[i]*Nuclei[i].get_MassNumber() ;
    }
    for( size_t i = 0; i < Nuclei.size(); i++ ) {
        double dummy_density = Stechiometric_coefficients[i]*Avogadro_Number*mass/(total_mass*volume) ;
        density.emplace_back( dummy_density ) ;
    }

}

void Material::getDensity( double New_Nuclei_produced, double Exhausted_Nuclei, int index )
{

    // I'm looking for a function that modifies the density for each reaction that occurs

    if (New_Nuclei_produced > 0 || Exhausted_Nuclei > 0)
    {

        density[index] += (New_Nuclei_produced - Exhausted_Nuclei) / volume;

        if (density[index] == 0)
        {
            std::cerr << "Exhausted material" << std::endl;
            exit(1);
        }
    }

}

Nucleus Material::get_ithNuclei(int i) const {return Nuclei[i]; }

int Material::get_ithNeutronNumber (int i) const {return this->get_ithNuclei(i).get_NeutronNumber(); }
int Material::get_ithAtomicNumber  (int i) const {return this->get_ithNuclei(i).get_AtomicNumber();}
int Material::get_ithMassNumber  (int i) const {return this->get_ithNuclei(i).get_MassNumber();}
size_t Material::get_Size() const {return this->Nuclei.size();}

