#pragma once
#ifndef NEUTRON_YIELD_MANAGER_H
#define NEUTRON_YIELD_MANAGER_H

#include <DATA.h>
#include <constants.h>

#include <array>
#include <fstream>
#include <iostream>
#include <string>

class NeutronYieldManager {
public:
    static NeutronYieldManager &getInstance() {
        static NeutronYieldManager instance;
        return instance;
    }

    [[nodiscard]] const NeutronYieldDatabase &getYieldData() const noexcept {
        return data;
    }

private:
    NeutronYieldDatabase data;

    NeutronYieldManager() {
        loadData();
    }

    void loadData() {
        constexpr std::array<const char *, 5> files = {
            "neutron_yield_16o_formatted",
            "neutron_yield_232Th_formatted",
            "neutron_yield_233Th_formatted",
            "neutron_yield_233Pa_formatted",
            "neutron_yield_233U_formatted"
        };

        for (std::size_t index = 0; index < files.size(); ++index) {
            const std::string filename = std::string(directory) + files[index];
            std::ifstream input(filename);
            if (!input.is_open()) {
                std::cerr << "Error: unable to open neutron-yield file "
                          << filename << '\n';
                continue;
            }

            double energy = 0.0;
            double neutron_yield = 0.0;
            while (input >> energy >> neutron_yield) {
                data[index].emplace_back(energy, neutron_yield);
            }
        }
    }

    NeutronYieldManager(const NeutronYieldManager &) = delete;
    NeutronYieldManager &operator=(const NeutronYieldManager &) = delete;
};

#endif
