//
// Created by Antonio Cicchella on 31/10/24.
//

#include "Neutron_Yield.h"
#include <string>
#include <vector>
#include <array>
#include <iostream>
#include <My_Vector_Operations.h>

#define directory "Neutron-Yield/"

double interpolation ( const double& Energy, const std::vector < std::pair < double, double > >& data ) {
   for( size_t i = 1 ; i < data.size() ; i++)
   {
      if( Energy < data[i].first )
      {
         double Energy_1 = data[i-1].first ;
         double Energy_2 = data[i].first ;
         double y_1 = data[i-1].second ;
         double y_2 = data[i].second ;

         double angular_coefficient = (y_2 - y_1)/(Energy_2 - Energy_1) ;

         return y_1 + angular_coefficient*(Energy - Energy_1) ;

      }
   }
   
   if (Energy > data[data.size()-1].first )
   {
      return data[data.size()-1].second ;
   }

   return 0.0 ;
}

double Neutron_Yield( const double& Energy, size_t Target_Number )
{
   std::array <std::string, 4> yields = {
      "neutron_yield_232Th_formatted",
      "neutron_yield_233Th_formatted",
      "neutron_yield_233Pa_formatted",
      "neutron_yield_233U_formatted"
   };

   if ( Target_Number > yields.size() ) {
      std::cerr << "Error, exceded the number of nuclei in the target. Please retry or add more Yields."  << "\n" ;
   }

   std::string selected_file = directory + yields[ Target_Number ] ;

   std::vector <std::pair <double, double> > energy_neutrons ;
   fill_pair_from_file( energy_neutrons, selected_file ) ;
   double yield = interpolation( Energy, energy_neutrons ) ;

   return yield ;

}