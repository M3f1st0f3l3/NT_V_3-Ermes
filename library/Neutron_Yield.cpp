//
// Created by Antonio Cicchella on 31/10/24.
//

#include "Neutron_Yield.h"
#include <DATA.h>

#include <algorithm>
#include <iostream>
#include <vector>

double interpolation ( const double& Energy, const std::vector < std::pair < double, double > >& data ) {
   if (data.empty()) {
      return 0.0;
   }

   if (data.size() == 1 || Energy >= data.back().first) {
      return data.back().second;
   }

   const auto upper = std::upper_bound(
      data.begin(), data.end(), Energy,
      [](double energy, const std::pair<double, double>& point) {
         return energy < point.first;
      });

   const auto lower = upper == data.begin() ? data.begin() : upper - 1;
   const auto next = upper == data.begin() ? upper + 1 : upper;

   const double energy_1 = lower->first;
   const double energy_2 = next->first;
   const double yield_1 = lower->second;
   const double yield_2 = next->second;
   const double angular_coefficient =
      (yield_2 - yield_1) / (energy_2 - energy_1);

   return yield_1 + angular_coefficient * (Energy - energy_1);
}

double Neutron_Yield( const double& Energy, size_t Target_Number )
{
   if (Target_Number >= NEUTRON_YIELD_DATA.size()) {
      std::cerr << "Error: neutron-yield target index " << Target_Number
                << " is out of range.\n";
      return 0.0;
   }

   return interpolation(Energy, NEUTRON_YIELD_DATA[Target_Number]);
}
