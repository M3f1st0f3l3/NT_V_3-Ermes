#pragma once 
#ifndef MATERIAL_H
#define MATERIAL_H

#include <Nucleus.h>
#include <vector>

class Material 
{
   private:
    std::vector<Nucleus> Nuclei ;
    std::vector<int> Stechiometric_coefficients ;

    double mass ;
    double volume ;

   public:
     std::vector<double> density ;
     Material( std::vector <Nucleus>& Nuclei , std::vector <int> &Stechiometric_coefficients, double mass, double volume ) ;

     void evaluate_density() ;
     void getDensity( double New_Nuclei_produced, double Exhausted_Nuclei, int index ) ;


} ;


#endif
