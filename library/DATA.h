#ifndef DATA_H
#define DATA_H

#include <array>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

using NeutronYieldTable = std::vector<std::pair<double, double>>;
using NeutronYieldDatabase = std::array<NeutronYieldTable, 5>;

extern std::map<int, std::vector<std::tuple<double, double, double>>> X_SEC_DATA ;
extern NeutronYieldDatabase NEUTRON_YIELD_DATA;

#endif
