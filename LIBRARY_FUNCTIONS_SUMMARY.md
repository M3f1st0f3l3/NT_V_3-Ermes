# Library Functions Summary

This file summarizes the public functions and classes exposed by the `library/` folder.

## General Notes

- The project is organized by modules, each with a dedicated header/source pair.
- Many functions are numeric or simulation utilities used by the neutron transport workflow.
- `library/constants.h` contains shared constants, but it does not expose functions.

## `Beam_On_Target_and_wait.h`

This header contains the functions which simulates a beam impinging on a target.

### `void Beam()`
Declared entry point for a beam phase. The corresponding `.cpp` file is currently empty, so this function appears to be a placeholder.

### `void Wait()`
Declared entry point for a waiting phase. The corresponding `.cpp` file is currently empty, so this function also appears to be a placeholder.

## `Beam_and_Wait.h`

### `void Beam_on_Target(...)`
Runs the beam-on-target phase of the simulation. It advances the irradiation process, coordinates MPI ranks, updates isotope inventories, and triggers neutron transport and decay handling.

### `void Beam_on_Target(..., double initial_time, ...)`
Variant of `Beam_on_Target` that starts from a non-zero initial time. It is used for resumed or continued runs where the beam phase must include a time offset.

### `void Wait_T(...)`
Runs the post-irradiation waiting phase. It evolves the decay chain over time, synchronizes MPI ranks, and updates nuclide populations while the beam is off.

## `Box_Muller.h`

### `double ac_box_muller(double sigma, gsl_rng* rng)`
Generates a Gaussian random value with mean `0` and standard deviation `sigma` using the Box-Muller transform.

### `double ac_box_muller(double mean_value, double sigma, gsl_rng* rng)`
Generates a Gaussian random value with custom mean and standard deviation.

### `double ac_n_velocity(double T, gsl_rng* rng)`
Samples a neutron velocity magnitude from a thermal distribution derived from temperature `T`.

### `double ac_n_Kinetic_Energy(double T, gsl_rng* rng)`
Computes a sampled neutron kinetic energy starting from a temperature `T`.

## `CrossSectionManager.h`

### `static X_Sec_manager& getInstance()`
Returns the singleton instance of the cross section manager. The data are loaded once and then reused.

### `const std::map<int, std::vector<std::tuple<double, double, double>>>& getXsec() const`
Returns the in-memory database of cross section tables. Each entry stores energy, cross section value, and uncertainty.

## `Decay_chain.h`

This function takes into account the numerical solution for a non branching decay chain.

### `double Delta_lambda_productory(...)`
Computes the product of decay-constant differences used inside the analytical decay-chain formulas.

### `double First_internal_Sum(...)`
Computes the first internal summation term appearing in the Bateman-style solution of the decay chain.

### `double Lambda_productory(...)`
Computes the product of decay constants over a selected range.

### `double External_Sum(...)`
Computes the outer summation term for the analytical population evolution.

### `double N_at_T(...)`
Returns the number of nuclei of species `i` at time `t`.

### `double decay_const_lambda(double mean_life)`
Converts mean life into decay constant.

### `double mean_life(double half_life)`
Converts half-life into mean life.

### `void decay_const_array(...)`
Builds an array of decay constants starting from a vector of half-lives.

### `void decay_chain(...)`
Applies the decay-chain evolution to the tracked nuclei and updates produced/exhausted populations.

## `Director_Cosines.h`

### `void found_director_cosines(std::array<double, 3>& director_cosines, gsl_rng* rng)`
Samples an isotropic direction in 3D and stores its director cosines.

## `FIll_Matrices.h`

### `void Fill_Mat(...)`
Fills a matrix of microscopic cross sections by reading the proper reaction files at the requested residual energy.

### `void Fill_Array_by_Mat(...)`
Reduces a matrix row by row into an array, typically by summing each row.

### `void FIll_Probability_Mat(...)`
Builds a probability matrix by normalizing each cross section by the corresponding row total.

## `Material.h`

This header contains the classes that simulates having a material with a certain chemical composition, mass and volume. 

- In future could be good to add density as a gradient and see how the simulation changes.

### `Material(...)`
Constructs a material starting from nuclei, stoichiometric coefficients, total mass, and volume.

### `void evaluate_density()`
Computes the number density of each nuclide in the material.

### `void getDensity(double New_Nuclei_produced, double Exhausted_Nuclei, int index)`
Updates the density of one component after production or exhaustion events.

## `My_Filter.h`

### `void write_file(...)`
Writes filtered position and neutron-production data for one spatial interval to an output file.

### `void angular_and_position_filter(...)`
Splits the position data by angular quadrant and by x-interval, then forwards the reduced data to `write_file`.

### `void Complete_Filter(...)`
Loads a raw data file, identifies events associated with a selected neutron-production value, and applies the spatial/angular filter.

### `void Filtered_DATA(...)`
Runs `Complete_Filter` over a grid of neutron-production categories to generate reduced datasets.

## `My_Vector_Operations.h`

### `void index_from_vectors(...)`
Collects indices of entries whose neutron value matches a reference within a tolerance.

### `double vector_mean(const std::vector<double>& vec)`
Computes the arithmetic mean of a vector.

### `void unrelate_vector(...)`
Transforms Cartesian `y/z` coordinates into radial distance and angle in the transverse plane.

### `void print_vector(const std::vector<double>& vector)`
Prints all entries of a vector to standard output.

### `double Modulus(std::array<double, 3>& vector)`
Computes the Euclidean norm of a 3D vector.

### `void fill_pair_from_file(...)`
Reads pairs of doubles from a file and appends them to a vector.

## `NT_functions.h`

A bunch of useful functions

### `double Number_of_targets(double target_mass, double massnumber, double abundance)`
Estimates the number of target nuclei from mass, mass number, and isotopic abundance.

### `double MacroxSect(double density_cm3, double crossection)`
Computes the macroscopic cross section from density and microscopic cross section.

### `int Number_of_rows(const std::string& Filename)`
Counts rows in a text file while skipping the header line.

### `int raw_Number_of_rows(const std::string& Filename)`
Counts rows in a text file without assuming a header.

### `int Number_of_Columns(const std::string& Filename)`
Counts the number of columns in the first data row of a file.

### `double NT_modulus_2D(double x, double y)`
Computes the 2D Euclidean norm.

### `double random_cosinetheta()`
Samples a random cosine uniformly in `[-1, 1]`.

### `double random_costheta_y(double costheta, double coin)`
Builds one transverse directional cosine from a given cosine and a random number.

### `double random_costheta_z(double costheta_x, double coin)`
Builds the remaining directional cosine consistently with the chosen geometry.

### `double ac_volume(int i, double A, double B, double C)`
Computes the volume of a geometry selected by `i` such as sphere, cylinder, hollow cylinder, or box.

### `double E_from_Max_Boltz(double T, double eta)`
Samples an energy-related quantity from a Maxwell-Boltzmann based formula.

### `void fill_matrix(std::string& filename, double** a, int rows, int columns)`
Loads a matrix of doubles from file using explicit row and column sizes.

### `void fill_matrix(std::string& filename, double** a, int rows)`
Loads a matrix of doubles from file when only the number of rows is provided.

### `double fraction(double A)`
Returns the fractional energy-loss factor used in collision calculations.

### `double ac_Temperature(double mean_neutrons)`
Computes a temperature-like quantity from the mean number of neutrons.

## `NT_utility.h`

Another bunch of useful functions

### `void find_Maximum(const std::string& Filename)`
Reads a 3-column file and prints the maximum value found in each column.

### `void find_Minimum(const std::string& Filename)`
Reads a 3-column file and prints the minimum value found in each column.

### `int ac_approx(double N)`
Applies a custom rounding rule to a real number.

### `int random_in_range(double N)`
Returns a random integer-like value in the interval from `0` to about `N`.

### `double cross_section_from_file(std::string& filename, double Energy_reference, gsl_rng* rng)`
Interpolates a cross section at a given energy and samples it with uncertainty using a Gaussian extraction.

### `bool even_or_odd(double number)`
Returns `true` for even numbers and `false` for odd numbers.

### `bool divisibility(double number_to_divide, double divisor)`
Checks whether one number is divisible by another.

## `Neutron_Transport_w.h`

This library contains all the functions relative to the neutron transport trough matter. 

### `void Neutron_Transport_w(...)`
Runs the main neutron transport step. It handles geometry, materials, reaction probabilities, file outputs, and inventory updates for primary neutrons.

### `void Neutron_Transport_w(..., int WORLD_size)`
Alternative parallel-aware transport variant that also receives the MPI world size.

### `void Secondary_Neutron_Transport_w(...)`
Runs the transport for secondary neutrons generated by fission events.

### `void Secondary_Neutron_Transport_w(..., int WORLD_size)`
Parallel-aware variant of the secondary neutron transport routine.

## `Neutron_Yield.h`

### `double Neutron_Yield(const double& Energy, size_t Target_Number)`
Interpolates the average neutron yield for a selected target nucleus at the specified energy.

## `Nucleus.h`

### `Nucleus(int initial_Atomic_number, int initial_Mass_number)`
Constructs a nucleus object and derives its neutron number from atomic and mass numbers.

### `double exp_binding_energy(double table_mass) const`
Estimates the binding energy per nucleon from a tabulated mass.

### `double mass_excess(double table_mass) const`
Computes the mass excess relative to the mass number.

## `criticality.h`

### `double N_prod(int& Iteration, int& degree)`
Sums the number of neutrons produced across the files associated with a given iteration and generation depth.

### `double criticality(int& Iteration, int& degree, double& N_incidents)`
Estimates a criticality factor by combining the produced-neutron count with a root-finding step.

## `methods.h`

### `double Newton(double& a, double& b, std::function<double(double)> function, std::function<double(double)> derivative)`
Applies the Newton method to find a zero of a function inside a chosen interval.

## `print_in_file.h`

### `void core_printing(std::ofstream& file, std::string& filename)`
Opens an output file inside the `results/` directory.

### `void write_in_file(...)`
Writes one formatted simulation record containing position, neutron production, residual energy, and mean neutrons.

### `void print_Matrices(arma::mat& matrice)`
Prints an Armadillo matrix to a text file for debugging or analysis.

## `print_time.h`

### `void print_time(double& time_to_print)`
Prints a time value using a human-readable unit such as seconds, hours, days, or years.

### `void print_time(double& time_to_print, const std::string& phrase_to_print)`
Same as above, but prefixes the output with a custom label.

## `range.h`

### `bool in_range(double x, double lower_limit, double upper_limit)`
Returns `true` when `x` belongs to the half-open interval `[lower_limit, upper_limit)`.

### `bool strict_in_range(double x, double lower_limit, double upper_limit)`
Returns `true` when `x` belongs to the open interval `(lower_limit, upper_limit)`.

## `Encounter_Events.hpp`

### `void initial_conditions(...)`
Initializes particle position, direction, and residual energy for either primary or secondary neutrons.

### `void Packet_init(double& packet, double N_incidents)`
Initializes or resets the packet weight used in transport calculations.

### `void Encounters_w(..., double& Exhausted_N, ..., double& New_N, ..., int N, ...)`
Handles reaction events for a single target species, updating absorbed, fissioned, leaked, and newly produced nuclei together with packet evolution.

### `bool Geometry_Checking(...)`
Checks whether the neutron is still inside the selected geometry and updates leakage-related quantities if it exits.

### `void Encounters_w(..., double*& Exhausted_Nuclei, double*& New_Nuclei_Produced, ..., const arma::mat& Probability_Matrix, ...)`
Handles reaction events using a probability matrix and updates the arrays of produced and exhausted nuclei for the full system.

