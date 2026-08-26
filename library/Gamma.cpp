#include <Gamma.h>
#include <cmath>
#include <constants.h>

double rnd_exp(double &lambda, gsl_rng *rng) { 
    if(lambda >= 0) return (-1.0/lambda)*std::log(gsl_rng_uniform(rng)) ;

    return 0;
}

/*This function adoperates the fundamental relation for which the sum of two exponential random variable returns a variable distributed as a gamma function */
double rnd_gamma(double &lambda, gsl_rng *rng){

    return rnd_exp(lambda, rng) + rnd_exp(lambda, rng) ;
}

/*
 Even if it is not a purely mathematical related relation, I will insert here the function which returns paired energies for the two neutron emission in the n2n reaction
- We need to impose a lower limit on the energy, because we need to not surpass the exitation energy of the newly formed nuclei
 */

double inverse_nuclear_temperature(double excitation_energy, double energy_density_parameter) {
   return std::sqrt(energy_density_parameter/excitation_energy) ;
}

std::pair<double, double> pair_n2n_energy(particle &incident_neutron, Nucleus &target_nucleus, gsl_rng *rng){
   
   //Initialize the energy pair in eV. In our simulation we don't go below the thermal neutrons, so this is the lower limit of our neutron energies. 
   std::pair<double, double> energies = {0.0253, 0.0253} ;
   double incident_energy = incident_neutron.get_Energy() ;
   double excitation_energy = target_nucleus.excitation_energy(incident_energy) ;
   double energy_density_parameter = target_nucleus.get_EnergyDensityParameter() ; 
   double lambda = inverse_nuclear_temperature(excitation_energy, energy_density_parameter) ;
   
   size_t iteration_limit = 99 ;
   size_t counter = 0 ; 
   while(1){
      double E_1 = rnd_gamma(lambda, rng) ;
      if(E_1 < excitation_energy) {
         energies.first = E_1 ;
         break ;
      }
      ++counter ;
     if(counter == iteration_limit ) break ;  //This is an emergency escape made
                                              //to make the code escape the loop 
                                              //If the condition is never met
   }
   counter = 0;
   excitation_energy -= energies.first ; 
   lambda = inverse_nuclear_temperature(excitation_energy, energy_density_parameter) ;
   while(1){
      double E_2 = rnd_gamma(lambda, rng) ;
      if(E_2 < excitation_energy) {
         energies.second = E_2 ;
         break ;
      }
      ++counter ;
     if(counter == iteration_limit ) break ;  //This is an emergency escape made
                                              //to make the code escape the loop 
                                              //If the condition is never met
   }


   return energies;
} ;
