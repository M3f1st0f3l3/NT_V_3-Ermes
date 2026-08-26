//
// Created by Antonio Cicchella on 18/11/24.
//

#include "Nucleus.h"
#include "constants.h"


Nucleus::Nucleus( int &initial_Atomic_number, int &initial_Mass_number ){
    this -> mass_number = initial_Mass_number ; //this references the member of the class itself
    this -> atomic_number = initial_Atomic_number ;
    this -> neutron_number = mass_number - atomic_number ;
    this -> energy_density_parameter = (double) (this -> mass_number) / 8.0 ;
}

double Nucleus::exp_binding_energy( double table_mass ) const {
    return ((atomic_number*proton_mass + neutron_number*neutron_mass) - mass_number)*uma_to_mev_converter/mass_number;
}

double Nucleus::mass_excess( double table_mass ) const {
    return ( table_mass - mass_number )*uma_to_mev_converter ;
}

double Nucleus::get_EnergyDensityParameter(){ return this -> energy_density_parameter;
}

double Z_0 ( double A ){
  double R ;
  if (A <= 0){
    R = 0 ;
  }
  if (A > 0){
    R = A/(1.98 + 0.015*pow(A, 2.0/3.0)) ;
  }
  return R;
}

double symmetry_term ( int A, int Z){
  double a_p = 11.46 ;
  double pairing = 0 ;
  int N = A-Z ;

  if ( Z % 2 == 0 && N % 2==0){
    pairing = a_p/std::sqrt((double)A) ;
    return pairing ;
  }
  if ( Z % 2 != 0 && N % 2 != 0 ){
    pairing = -a_p/std::sqrt((double)A) ; 
  }
  return pairing ;
}

double asymmetry_term( double A, double Z ){
  double a_A = 92.86 ;
  return (a_A*(A - 2*Z)*( A-2*Z )/(4*A)) ;
}

double coulomb_term( double A, double Z ){
  double a_C = 0.71 ;
  return  a_C*Z*Z/pow(A,(1.0/3.0));
}

double surface_term (double A ){
  double a_S = 18.34 ;
  return a_S*pow(A,(2.0/3.0)) ;
}

double volume_term( double A ){
  double a_V = 15.85 ;
  return a_V*A ;
}

/*Returns the semiempirical binding energy in MeV*/
double Nucleus::weizsacker_binding_energy(){
   int A = this->mass_number ;
   int Z = this->atomic_number ;
  double B =volume_term((double) A) - surface_term((double) A) - coulomb_term((double) A,(double) Z) - asymmetry_term((double) A, (double) Z) + symmetry_term(A, Z)  ;
  return B ;
}


double Nucleus::excitation_energy(double incident_particle_energy) {

   double uma_mass = (this->neutron_number)*neutron_mass + (this->atomic_number)*proton_mass ;
   double Energy_At_Rest = uma_to_mev_converter*uma_mass + (this->weizsacker_binding_energy())*std::pow(10, 6) ; //All the energy in this section needs to be in eV 
   return Energy_At_Rest + incident_particle_energy ;
   
}
