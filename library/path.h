//
// Created by Antonio Cicchella on 27/08/26.
//
#ifndef PATH_H
#define PATH_H

#include <array>
#include <string>

/* Directories used by the simulation. Every path is intended relative to
 * the directory where the executable is launched. */

constexpr std::string results_directory = "results/";
constexpr std::string positions_directory_suffix = "Positions/";
constexpr std::string positions_directory = "results/Positions/";
constexpr std::string xsections_directory = "XSections/";
constexpr std::string neutron_yield_directory = "Neutron-Yield/";

/* Output files produced by the transport, stored inside results_directory */

constexpr std::string neutron_counter_filename = "neutron_counter";
constexpr std::string mean_free_path_filename = "mean_free_path";
constexpr std::string extracted_energies_filename = "extracted_energies";
constexpr std::string interval_variation_filename = "Interval_Variation";
constexpr std::string printed_matrix_filename = "printed_matrix";

/* Secondary neutron source files, stored inside positions_directory.
 * Each file is named <prefix><Iteration>_<Primary_or_Secondary> */

constexpr std::string fission_positions_filename_prefix = "Position_of_fissions_";
constexpr std::string n2n_positions_filename_prefix = "Position_of_n2n_";

/* Run bookkeeping and synchronization files */

constexpr std::string criticality_filename = "criticality_of_process";
constexpr std::string decay_data_filename = "decay_data";
constexpr std::string iteration_data_filename = "Iteration_data";
constexpr std::string production_rate_data_filename = "production_rate_data";
constexpr std::string synchronization_filename = "To_delete_later";
constexpr std::string run_input_filename = "input.txt";
constexpr std::string run_output_filename = "output.txt";

/* Cross section data files, stored inside xsections_directory.
 * A complete file is built as:
 * xsections_directory + xsections_filename_prefix + element + reaction + xsections_filename_ending
 * e.g. "XSections/Up_232Th_fis_X_sections.txt" */

constexpr std::string xsections_filename_prefix = "Up_";
constexpr std::string xsections_filename_ending = "X_sections.txt";

inline const std::array<std::string, 5> xsections_elements = {
    "16o_", "232Th_", "233Th_", "233Pa_", "233U_"
};

inline const std::array<std::string, 4> xsections_reactions = {
    "el_", "fis_", "abs_", "n2n_"
};

/* Neutron yield data files, stored inside neutron_yield_directory.
 * A complete file is built as:
 * neutron_yield_directory + neutron_yield_filename_prefix + element + neutron_yield_filename_ending
 * e.g. "Neutron-Yield/neutron_yield_232Th_formatted" */

constexpr std::string neutron_yield_filename_prefix = "neutron_yield_";
constexpr std::string neutron_yield_filename_ending = "_formatted";

inline const std::array<std::string, 5> neutron_yield_elements = {
    "16o", "232Th", "233Th", "233Pa", "233U"
};

#endif //PATH_H
