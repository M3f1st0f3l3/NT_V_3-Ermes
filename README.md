# Neutron Transport Library for $\text{ThO}_2$ Targets (`NT_V_3_0`)

A C++23 / MPI Monte Carlo packet-weighted neutron transport, isotopic transmutation, and radioactive decay-chain library developed as the culmination of an MSc degree project and iteratively refined through subsequent revisions.

> [!IMPORTANT]
> **Target & Data Scope**
> - This simulation library is built specifically for a **thorium dioxide ($\text{ThO}_2$) target** ($\rho = 9.7\ \text{g/cm}^3$, stoichiometric ratio $\text{O}:\text{Th} = 2:1$) and tracks the $^{232}\text{Th} \rightarrow {}^{233}\text{Th} \xrightarrow{\beta^-} {}^{233}\text{Pa} \xrightarrow{\beta^-} {}^{233}\text{U}$ breeding chain alongside $^{16}\text{O}$ and $^{234}\text{Pa}$.
> - All empirical nuclear cross-section tables (`XSections/`) and fission neutron-yield tables (`Neutron-Yield/`) included in this repository are **derived from the [ENDF](https://www.nndc.bnl.gov/endf/) (Evaluated Nuclear Data File) database** and must remain in the directory layout and column format shown below.

---

## Table of Contents

1. [Overview & Physics Model](#overview--physics-model)
2. [Repository Layout & Empirical ENDF Data](#repository-layout--empirical-endf-data)
3. [Library Modules Summary](#library-modules-summary)
4. [Prerequisites](#prerequisites)
5. [Writing the Required `main` Files](#writing-the-required-main-files)
6. [Preparing `CMakeLists.txt` and Building](#preparing-cmakeliststxt-and-building)
7. [Runtime Configuration via Environment Variables](#runtime-configuration-via-environment-variables)
8. [Running Single and Multi-Sample Simulations (`.sh` Automation)](#running-single-and-multi-sample-simulations-sh-automation)
9. [Output Files Reference](#output-files-reference)
10. [License](#license)

---

## Overview & Physics Model

The library simulates alternating **irradiation (beam-on-target)** and **cooling (beam-off waiting)** phases on a cylindrical $\text{ThO}_2$ target using a **4-rank MPI pipeline**:

| MPI Rank | Role during `Beam_on_Target` | Role during `Wait_T` |
| :---: | :--- | :--- |
| **Rank 0** | Samples incident neutron beam positions (uniform disk of radius `NT_BEAM_RADIUS_CM`) and Gaussian beam energy, then executes primary neutron transport (`Neutron_Transport_w`). | Receives broadcast state updates from Rank 2. |
| **Rank 1** | Tracks multi-generation secondary neutrons from fission and $(n, 2n)$ reactions (`Secondary_Neutron_Transport_w`) and evaluates effective criticality (`criticality`). | Receives broadcast state updates from Rank 2. |
| **Rank 2** | Evolves the $^{233}\text{Th} \rightarrow {}^{233}\text{Pa} \rightarrow {}^{233}\text{U}$ $\beta^-$-decay chain via analytical Bateman equations (`decay_chain`), logs inventories and production rates, and writes the synchronization file. | Evolves the decay chain over the cooling interval, logs `decay_data`, broadcasts updated inventories to all ranks, and writes the next run state. |
| **Rank 3** | Closes the MPI ring by forwarding the packed state vector (`time`, `Exhausted_Nuclei[6]`, `New_Nuclei_Produced[6]`) back to Rank 0. | Receives broadcast state updates from Rank 2. |

### Tracked Isotopes & Reactions

Six nuclide slots are tracked throughout the simulation (indexed by `enum Isotopes_indexes` in `library/constants.h`):

| Index | Enum Key | Nuclide | Role |
| :---: | :---: | :---: | :--- |
| `0` | `O16` | $^{16}\text{O}$ | Initial $\text{ThO}_2$ matrix (stoichiometry `2`) |
| `1` | `Th232` | $^{232}\text{Th}$ | Initial fertile thorium (stoichiometry `1`) |
| `2` | `Th233` | $^{233}\text{Th}$ | Produced by $^{232}\text{Th}(n,\gamma)$; $\beta^-$ decays ($t_{1/2} = 21.83\ \text{min}$) |
| `3` | `Pa233` | $^{233}\text{Pa}$ | Daughter of $^{233}\text{Th}$; $\beta^-$ decays ($t_{1/2} = 26.975\ \text{d}$) |
| `4` | `U233` | $^{233}\text{U}$ | Fissile bred uranium; daughter of $^{233}\text{Pa}$ |
| `5` | `Pa234` | $^{234}\text{Pa}$ | Produced by $^{233}\text{Pa}(n,\gamma)$; treated as elastic-scattering-only due to lack of empirical cross sections |

For each of the five nuclides with ENDF data ($^{16}\text{O}$, $^{232}\text{Th}$, $^{233}\text{Th}$, $^{233}\text{Pa}$, $^{233}\text{U}$), four interaction channels are modeled:
- **Elastic scattering** (`el`) with isotropic directional cosine resampling and kinematic energy loss down to thermal energy ($0.025\ \text{eV}$);
- **Fission** (`fis`) with energy-dependent average neutron multiplicity $\bar{\nu}(E)$ and Maxwell-Boltzmann secondary energy sampling;
- **Radiative capture / absorption** (`abs`) causing target transmutation $(Z, A) \rightarrow (Z, A+1)$;
- **$(n, 2n)$ multiplication** (`n2n`) with paired evaporation neutron energies sampled via gamma distributions (`Gamma.h`).

---

## Repository Layout & Empirical ENDF Data

This repository intentionally contains only the C++ library, the empirical ENDF nuclear data tables required at runtime, and this documentation:

```text
.
├── README.md
├── LICENSE
├── .gitignore
├── library/              # Core C++23 simulation library (.h, .hpp, .cpp)
├── XSections/            # 20 ENDF-derived microscopic cross-section tables
└── Neutron-Yield/        # 5 ENDF-derived fission neutron-yield tables
```

All relative file and directory paths are defined centrally in [`library/path.h`](library/path.h) and are resolved relative to the **working directory** from which the executables are launched.

### Cross-Section Tables (`XSections/`)

Expected filename convention:
```text
XSections/Up_<isotope>_<reaction>_X_sections.txt
```
- `<isotope>` $\in$ `{16o, 232Th, 233Th, 233Pa, 233U}`
- `<reaction>` $\in$ `{el, fis, abs, n2n}`

Each file starts with **one header line** followed by three whitespace-separated columns (energy in $\text{eV}$, microscopic cross section in barns, and uncertainty in barns):
```text
Energy (eV)  Cross-Section (b)  Uncertainty (dSig)
4000  0  0
4000  0.00000379906  9.76561e-8
4500  0.00000359674  1.04012e-7
```
At startup, `X_Sec_manager::getInstance().getXsec()` loads all 20 tables once into `X_SEC_DATA`. During transport, `cross_section_from_file(...)` performs linear interpolation between adjacent energy grid points and samples within the propagated uncertainty using a Box-Muller Gaussian draw.

### Fission Neutron-Yield Tables (`Neutron-Yield/`)

Expected filename convention:
```text
Neutron-Yield/neutron_yield_<isotope>_formatted
```
- `<isotope>` $\in$ `{16o, 232Th, 233Th, 233Pa, 233U}`

Each file is **headerless** with two whitespace-separated columns: incident neutron energy in $\text{eV}$ and average neutron yield $\bar{\nu}(E)$:
```text
1.000000e-5 2.104700e+0
1.000000e+6 2.181700e+0
3.000000e+6 2.317700e+0
```
At startup, `NeutronYieldManager::getInstance().getYieldData()` loads all 5 tables once into `NEUTRON_YIELD_DATA`.

---

## Library Modules Summary

### Configuration, Paths & Global Data

| Module | Key Symbols / Purpose |
| :--- | :--- |
| `constants.h` | Physical constants (`PI`, `Avogadro_Number`, `Boltzmann_const`, `neutron_mass`, `proton_mass`, `day_in_seconds`, `five_yrs_in_days`), $\text{ThO}_2$ density (`O_2Th232_density = 9.7`), `Isotopes_indexes`, half-lives (`Th233_half_life_seconds`, `Pa233_half_life_seconds`), and `nt_*()` runtime environment variable getters. |
| `path.h` | Centralizes all relative directory paths (`results/`, `results/Positions/`, `XSections/`, `Neutron-Yield/`), output filenames, synchronization filenames, and ENDF table naming arrays. |
| `DATA.h` / `DATA.cpp` | Global in-memory containers `X_SEC_DATA` and `NEUTRON_YIELD_DATA` populated by the singleton managers before transport begins. |
| `CrossSectionManager.h` | Singleton `X_Sec_manager` (`getInstance()`, `getXsec()`) that reads all 20 ENDF files from `XSections/`. |
| `NeutronYieldManager.h` | Singleton `NeutronYieldManager` (`getInstance()`, `getYieldData()`) that reads all 5 ENDF files from `Neutron-Yield/`. |
| `Reaction_Counters.h` | `struct Reaction_Counters` (`React_counts`): per-step tallies `N_el`, `N_abs`, `N_fis`, `N_n2n`, `N_bank`. |

### Core Workflow & Transport

| Module | Key Symbols / Purpose |
| :--- | :--- |
| `Beam_and_Wait.h` / `.cpp` | Top-level MPI simulation phases: `Beam_on_Target(...)` (both zero-start and resumed `initial_time` overloads using packed 13-double MPI messages across ranks `0 -> 1 -> 2 -> 3 -> 0`) and `Wait_T(...)` (post-irradiation decay broadcast from rank 2). |
| `Neutron_Transport_w.h` / `.cpp` | `Neutron_Transport_w(...)` for weighted-packet primary/secondary neutron tracking in cylindrical $\text{ThO}_2$ geometry (dynamic mean free path, adaptive cross-section refresh on $\ge 10\%$ energy loss), and `Secondary_Neutron_Transport_w(...)` for cascading fission and $(n, 2n)$ neutron generations. |
| `Encounter_Events.hpp` / `.cpp` | `initial_conditions(...)`, `Geometry_Checking(...)`, `select_index(...)`, and `Encounters_w_V3(...)` (handles reaction channel splitting, target transmutation, fission & $(n, 2n)$ source bank recording, packet attenuation, and elastic slowing-down). Also retains earlier `Encounters_w` overloads and `Packet_init`. |
| `Decay_chain.h` / `.cpp` | Analytical Bateman-equation solver for linear non-branching decay chains: `decay_const_lambda`, `mean_life`, `decay_const_array`, `N_at_T`, and `decay_chain(...)`. |
| `criticality.h` / `.cpp` | `N_prod(Iteration, degree)` sums fission and $(n, 2n)$ secondary neutron production files; `criticality(Iteration, degree, N_incidents)` solves the multi-generation multiplication polynomial using Newton's method. |
| `Beam_On_Target_and_wait.h` / `.cpp` | Placeholder declarations (`Beam()`, `Wait()`); superseded by `Beam_and_Wait.h`. |

### Physics, Geometry & Material Models

| Module | Key Symbols / Purpose |
| :--- | :--- |
| `Nucleus.h` / `.cpp` | `Nucleus(Z, A)` class storing `Z`, `N`, `A`, level-density parameter $a = A/8$, experimental binding energy / mass excess, Bethe-Weizsäcker semi-empirical binding energy (`weizsacker_binding_energy()`), and compound-nucleus `excitation_energy(...)`. |
| `Material.h` / `.cpp` | `Material(Nuclei, Stechiometric_coefficients, mass, volume)` computes initial atomic number densities ($\text{cm}^{-3}$) via `evaluate_density()` and dynamically updates isotope densities via `getDensity(New_Nuclei_produced, Exhausted_Nuclei, index)`. |
| `particle.h` / `.cpp` | `particle` class encapsulating mass, kinetic energy, speed, 3D position, and direction cosines, with `update_*`, `reset_*`, `get_random_direction(rng)`, and `Energy_after_collision(A)`. |
| `Neutron_Yield.h` / `.cpp` | `Neutron_Yield(Energy, Target_Number)` linearly interpolates $\bar{\nu}(E)$ from `NEUTRON_YIELD_DATA`. |
| `Gamma.h` / `.cpp` | `rnd_exp`, `rnd_gamma`, and `pair_n2n_energy(incident_neutron, target_nucleus, rng)` for sampling paired evaporation neutron energies in $(n, 2n)$ reactions. |

### Numerical, Sampling & I/O Utilities

| Module | Key Symbols / Purpose |
| :--- | :--- |
| `Box_Muller.h` / `.cpp` | Gaussian sampling (`ac_box_muller`) and thermal/fission Maxwell-Boltzmann neutron velocity & kinetic energy sampling (`ac_n_velocity`, `ac_n_Kinetic_Energy`) using GSL RNG. |
| `Director_Cosines.h` / `.cpp` | `found_director_cosines(director_cosines, rng)` samples an isotropic unit direction vector in 3D. |
| `FIll_Matrices.h` / `.cpp` | `Fill_Mat(...)` fills the $5 \times 4$ microscopic cross-section matrix with fast-search index caching; `Fill_Array_by_Mat(...)` computes row totals; `FIll_Probability_Mat(...)` builds normalized channel probabilities. |
| `NT_functions.h` / `.cpp` | Geometry volumes (`ac_volume`: `0` sphere, `1` cylinder, `2` hollow cylinder, `3` box), macroscopic cross section, file row/column counters, `fill_matrix(...)` for loading `input.txt`, collision energy-loss `fraction(A)`, and fission spectrum temperature `ac_Temperature(mean_neutrons)`. |
| `NT_utility.h` / `.cpp` | `cross_section_from_file(...)` (interpolated ENDF lookup with uncertainty sampling and index caching), `ac_approx`, `find_Maximum`, `find_Minimum`, `random_in_range`, `even_or_odd`, `divisibility`. |
| `methods.h` / `.cpp` | `Newton(a, b, function, derivative)` root finder used by `criticality`. |
| `range.h` / `.cpp` | Interval membership helpers `in_range` ($[a, b)$) and `strict_in_range` ($(a, b)$). |
| `print_in_file.h` / `.cpp` | `core_printing`, `write_in_file` overloads (for fission and $(n, 2n)$ position records), and `print_Matrices`. |
| `print_time.h` / `.cpp` | Human-readable elapsed-time formatting (`print_time`). |
| `My_Vector_Operations.h` / `.cpp` | 3D Euclidean norm (`Modulus`), mean, coordinate conversion, and vector file I/O helpers. |
| `My_Filter.h` / `.cpp` | Spatial and angular post-processing filters (`write_file`, `angular_and_position_filter`, `Complete_Filter`, `Filtered_DATA`). |

---

## Prerequisites

- **C++23 compiler** (GCC $\ge 13$ or Clang $\ge 16$; required for `constexpr std::string` in `library/path.h`)
- **CMake $\ge 3.28$**
- **MPI** implementation (e.g., OpenMPI or MPICH) — **4 MPI processes are required** (`mpirun -n 4`)
- **GNU Scientific Library (GSL)** (`gsl`, `gslcblas`)
- **Armadillo** C++ linear algebra library (`<armadillo>`)

Example installation commands:
```bash
# macOS (Homebrew)
brew install cmake open-mpi gsl armadillo

# Ubuntu / Debian
sudo apt update && sudo apt install -y cmake g++ libopenmpi-dev openmpi-bin libgsl-dev libarmadillo-dev
```

---

## Writing the Required `main` Files

The library separates a full irradiation/cooling cycle into **two executables** that communicate through a persistent state file (`input.txt` / `output.txt`):
1. **`main.cpp` $\rightarrow$ `MyProject`**: executes a `Beam_on_Target` irradiation window.
2. **`main2.cpp` $\rightarrow$ `MyProject2`**: executes a `Wait_T` post-irradiation decay window.

### State File Format (`input.txt` and `original_input.txt`)

Both executables read a **2-row $\times$ 8-column** whitespace-separated state matrix from `input.txt` (defined as `run_input_filename` in `library/path.h`):

```text
<Ex_O16>  <Ex_Th232>  <Ex_Th233>  <Ex_Pa233>  <Ex_U233>  <Ex_Pa234>  <t_start_days>  <t_end_days>
<New_O16> <New_Th232> <New_Th233> <New_Pa233> <New_U233> <New_Pa234> <Iteration>     0
```

For a fresh run starting at $t = 0\ \text{days}$ with a 30-day first irradiation window, create `original_input.txt` (and copy it to `input.txt`):
```text
0 0 0 0 0 0 0 30
0 0 0 0 0 0 0 0
```

### 1. Beam-on-Target Driver (`main.cpp`)

Key responsibilities:
1. Initialize MPI (`MPI_Init`, rank/size) and allocate a GSL Mersenne Twister RNG (`gsl_rng_mt19937`) seeded distinctly by `WORLD_rank` and `nt_run_index()`.
2. Populate the global ENDF tables once before entering transport loops:
   - `X_SEC_DATA = X_Sec_manager::getInstance().getXsec();`
   - `NEUTRON_YIELD_DATA = NeutronYieldManager::getInstance().getYieldData();`
3. Read the $2 \times 8$ matrix from `run_input_filename` (`input.txt`) into `Exhausted_Nuclei[6]`, `New_Nuclei_Produced[6]`, `initial_time`, `first_beam_time`, and `Iteration`.
4. Ensure `results/Positions/` exists (on rank 0) and invoke `Beam_on_Target(...)` followed by `MPI_Barrier(MPI_COMM_WORLD)`.
5. On rank 0, read the synchronized inventories written by rank 2 into `To_delete_later` (`synchronization_filename`), remove `To_delete_later`, advance the time window (e.g., `+20` days for the subsequent cooling phase), write `output.txt`, and copy it over `input.txt`.

```cpp
#include <Beam_and_Wait.h>
#include <CrossSectionManager.h>
#include <DATA.h>
#include <Decay_chain.h>
#include <NT_functions.h>
#include <NeutronYieldManager.h>
#include <constants.h>
#include <path.h>

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <gsl/gsl_rng.h>
#include <iostream>
#include <mpi.h>
#include <sstream>
#include <string>
#include <vector>

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);

  int WORLD_size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &WORLD_size);

  int WORLD_rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &WORLD_rank);

  // Reproducible, distinct RNG stream per MPI rank and cycle index
  gsl_rng *rng = gsl_rng_alloc(gsl_rng_mt19937);
  gsl_rng_set(rng, WORLD_rank + 33 + nt_run_index() * 100);

  // Load ENDF cross-section and fission neutron-yield databases once
  X_SEC_DATA = X_Sec_manager::getInstance().getXsec();
  NEUTRON_YIELD_DATA = NeutronYieldManager::getInstance().getYieldData();

  auto *New_Nuclei_Produced = new double[Number_of_Isotopes]();
  auto *Exhausted_Nuclei = new double[Number_of_Isotopes]();
  auto **data_to_read = new double *[2];
  for (size_t i = 0; i < 2; ++i) {
    data_to_read[i] = new double[8]();
  }

  std::string input_file = run_input_filename;
  fill_matrix(input_file, data_to_read, 2);

  for (size_t i = 0; i < Number_of_Isotopes; ++i) {
    Exhausted_Nuclei[i] = data_to_read[0][i];
    New_Nuclei_Produced[i] = data_to_read[1][i];
  }

  int Iteration = static_cast<int>(data_to_read[1][6]);
  double initial_time = data_to_read[0][6] * day_in_seconds;
  double first_beam_time = data_to_read[0][7] * day_in_seconds;
  double time_counter = 0.0;
  int Primary_or_Secondary = 0;

  // Decay chain: 233Th -> 233Pa -> 233U
  std::vector<double> Half_Lifes = {Th233_half_life_seconds,
                                    Pa233_half_life_seconds};
  std::vector<double> Decay_Constants(2);
  decay_const_array(Half_Lifes, Decay_Constants);

  std::vector<double> N_0 = {New_Nuclei_Produced[Th233],
                             New_Nuclei_Produced[Pa233]};

  // Beam parameters (configurable via NT_* environment variables)
  double radius = nt_beam_radius_cm();
  double Area = PI * radius * radius;
  double Energy = nt_beam_energy_ev();
  double N = nt_particles_per_second(Area);

  if (WORLD_rank == 0) {
    std::filesystem::create_directories(positions_directory);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  auto start = std::chrono::steady_clock::now();

  Beam_on_Target(N, time_counter, initial_time, first_beam_time, Energy,
                 WORLD_rank, Decay_Constants, New_Nuclei_Produced,
                 Exhausted_Nuclei, Iteration, Primary_or_Secondary, N_0, rng);
  MPI_Barrier(MPI_COMM_WORLD);

  // Synchronize final inventories from rank 2 and prepare input.txt for Wait_T
  if (WORLD_rank == 0) {
    std::ifstream sync_in(synchronization_filename);
    int row = 0;
    double vals[Number_of_Isotopes];
    std::string line;
    while (std::getline(sync_in, line)) {
      std::stringstream ss(line);
      if (ss >> vals[0] >> vals[1] >> vals[2] >> vals[3] >> vals[4] >> vals[5]) {
        for (size_t i = 0; i < Number_of_Isotopes; ++i) {
          if (row == 0) Exhausted_Nuclei[i] = vals[i];
          else if (row == 1) New_Nuclei_Produced[i] = vals[i];
        }
        ++row;
      }
    }
    sync_in.close();
    std::filesystem::remove(synchronization_filename);

    double beam_end_days = first_beam_time / day_in_seconds;
    double next_wait_end_days = beam_end_days + 20.0; // Cooling window length (days)

    std::ofstream out(run_output_filename, std::ios::trunc);
    for (size_t i = 0; i < Number_of_Isotopes; ++i) out << Exhausted_Nuclei[i] << " ";
    out << beam_end_days << " " << next_wait_end_days << "\n";
    for (size_t i = 0; i < Number_of_Isotopes; ++i) out << New_Nuclei_Produced[i] << " ";
    out << Iteration << " 0";
    out.close();

    std::filesystem::copy_file(run_output_filename, run_input_filename,
                               std::filesystem::copy_options::overwrite_existing);
  }

  auto end = std::chrono::steady_clock::now();
  std::cout << "Rank " << WORLD_rank << " duration: "
            << std::chrono::duration<double>(end - start).count() << " s\n";

  delete[] New_Nuclei_Produced;
  delete[] Exhausted_Nuclei;
  for (size_t i = 0; i < 2; ++i) delete[] data_to_read[i];
  delete[] data_to_read;

  X_SEC_DATA.clear();
  NEUTRON_YIELD_DATA = {};
  gsl_rng_free(rng);
  MPI_Finalize();
  return 0;
}
```

### 2. Cooling / Waiting Phase Driver (`main2.cpp`)

Key responsibilities:
1. Initialize MPI and read the updated $2 \times 8$ state matrix from `input.txt`.
2. Build the $^{233}\text{Th}$ and $^{233}\text{Pa}$ decay constants and call `Wait_T(...)`.
3. On **rank 2** (which owns the decay computation and broadcasts it to the other ranks), write the updated inventories and next beam-on time window (e.g., `+15` days up to 5 years, `+20` days thereafter) into `output.txt` and copy it to `input.txt`.

```cpp
#include <Beam_and_Wait.h>
#include <Decay_chain.h>
#include <NT_functions.h>
#include <constants.h>
#include <path.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <mpi.h>
#include <string>
#include <vector>

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);

  int WORLD_size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &WORLD_size);

  int WORLD_rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &WORLD_rank);

  auto *New_Nuclei_Produced = new double[Number_of_Isotopes]();
  auto *Exhausted_Nuclei = new double[Number_of_Isotopes]();
  auto **data_to_read = new double *[2];
  for (size_t i = 0; i < 2; ++i) {
    data_to_read[i] = new double[8]();
  }

  std::string input_file = run_input_filename;
  fill_matrix(input_file, data_to_read, 2);

  for (size_t i = 0; i < Number_of_Isotopes; ++i) {
    Exhausted_Nuclei[i] = data_to_read[0][i];
    New_Nuclei_Produced[i] = data_to_read[1][i];
  }

  int Iteration = static_cast<int>(data_to_read[1][6]);
  double initial_time_days = data_to_read[0][6];
  double final_time_days = data_to_read[0][7];
  double initial_time_sec = initial_time_days * day_in_seconds;
  double final_time_sec = final_time_days * day_in_seconds;

  std::vector<double> half_lifes = {Th233_half_life_seconds,
                                    Pa233_half_life_seconds};
  std::vector<double> decay_constants(2);
  decay_const_array(half_lifes, decay_constants);

  auto start = std::chrono::steady_clock::now();

  Wait_T(initial_time_sec, final_time_sec, Exhausted_Nuclei,
         New_Nuclei_Produced, decay_constants, WORLD_rank);

  if (WORLD_rank == 2) {
    double new_initial_time = final_time_days;
    double new_final_time = (final_time_days <= five_yrs_in_days)
                                ? (new_initial_time + 15.0)
                                : (new_initial_time + 20.0);

    std::ofstream out(run_output_filename, std::ios::trunc);
    for (size_t i = 0; i < Number_of_Isotopes; ++i) out << Exhausted_Nuclei[i] << " ";
    out << new_initial_time << " " << new_final_time << "\n";
    for (size_t i = 0; i < Number_of_Isotopes; ++i) out << New_Nuclei_Produced[i] << " ";
    out << Iteration << " 0";
    out.close();

    std::filesystem::copy_file(run_output_filename, run_input_filename,
                               std::filesystem::copy_options::overwrite_existing);
  }

  auto end = std::chrono::steady_clock::now();
  std::cout << "Rank " << WORLD_rank << " wait duration: "
            << std::chrono::duration<double>(end - start).count() << " s\n";

  delete[] New_Nuclei_Produced;
  delete[] Exhausted_Nuclei;
  for (size_t i = 0; i < 2; ++i) delete[] data_to_read[i];
  delete[] data_to_read;

  MPI_Finalize();
  return 0;
}
```

---

## Preparing `CMakeLists.txt` and Building

Create a `CMakeLists.txt` at the root of the repository alongside `main.cpp`, `main2.cpp`, `library/`, `XSections/`, and `Neutron-Yield/`:

```cmake
cmake_minimum_required(VERSION 3.28)
project(NT_V_3_0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(MPI REQUIRED)
find_package(GSL REQUIRED)
find_package(Armadillo REQUIRED)

file(GLOB LIBRARY_SOURCES CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/library/*.cpp")

add_executable(MyProject main.cpp ${LIBRARY_SOURCES})
add_executable(MyProject2 main2.cpp ${LIBRARY_SOURCES})

foreach(target IN ITEMS MyProject MyProject2)
  target_include_directories(${target} PRIVATE
    "${CMAKE_SOURCE_DIR}/library"
    ${ARMADILLO_INCLUDE_DIRS}
  )
  target_link_libraries(${target} PRIVATE
    MPI::MPI_CXX
    GSL::gsl
    GSL::gslcblas
    ${ARMADILLO_LIBRARIES}
  )
endforeach()
```

### Terminal Commands to Configure, Build, and Test a Single Cycle

Run these commands from the **repository root directory** (so `XSections/`, `Neutron-Yield/`, and `results/` resolve properly):

```bash
# 1. Configure and compile both executables
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# 2. Prepare the results directory and initial state file
mkdir -p results/Positions
printf '0 0 0 0 0 0 0 30\n0 0 0 0 0 0 0 0\n' > original_input.txt
cp original_input.txt input.txt

# 3. Run one irradiation + cooling cycle (4 MPI processes required)
mpirun -n 4 ./build/MyProject
mpirun -n 4 ./build/MyProject2
```

> [!TIP]
> On macOS with Homebrew, if CMake does not automatically locate GSL or Armadillo, pass `-DCMAKE_PREFIX_PATH=$(brew --prefix)` during the configure step:
> ```bash
> cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$(brew --prefix)"
> ```

---

## Runtime Configuration via Environment Variables

`library/constants.h` reads simulation parameters from environment variables at runtime so you can sweep energies, target geometries, and fluxes **without recompiling**:

| Environment Variable | Default | Units / Description |
| :--- | :---: | :--- |
| `NT_BEAM_ENERGY_EV` | `1.0e7` | Mean incident neutron beam energy ($\text{eV}$) |
| `NT_BEAM_ENERGY_ERROR_FRACTION` | `0.01` | Relative Gaussian energy spread $\sigma_E / E$ |
| `NT_BEAM_RADIUS_CM` | `10.0` | Circular beam radius ($\text{cm}$) |
| `NT_TARGET_RADIUS_CM` | `30.0` | Cylindrical $\text{ThO}_2$ target radius ($\text{cm}$) |
| `NT_TARGET_LENGTH_CM` | `20.0` | Cylindrical $\text{ThO}_2$ target length ($\text{cm}$) |
| `NT_TARGET_SHAPE` | `1` | Volume geometry selector (`0` sphere, `1` cylinder, `2` hollow cylinder, `3` box; boundary check uses cylindrical geometry) |
| `NT_INTERVAL_LENGTH` | `10.0` | Number of time sub-intervals per day ($\Delta t = 86400 / \text{NT\_INTERVAL\_LENGTH}\ \text{s}$) |
| `NT_PARTICLE_FLUX_PER_CM2_S` | `1.0e6` | Incident neutron flux ($\text{n}\cdot\text{cm}^{-2}\cdot\text{s}^{-1}$), used if `NT_PARTICLES_PER_SECOND` is unset |
| `NT_PARTICLES_PER_SECOND` | $\Phi \cdot \pi r_{\text{beam}}^2$ | Total incident neutrons per second ($\text{n/s}$); overrides flux when set |
| `NT_EXECUTION_INDEX` | `0` | Cycle/execution offset added to the GSL RNG seed (`WORLD_rank + 33 + index * 100`) |

---

## Running Single and Multi-Sample Simulations (`.sh` Automation)

Because each beam/wait cycle appends to files in both the project root (`decay_data`, `Iteration_data`, `criticality_of_process`) and `results/`, running a **multi-sample parameter sweep** should be driven by a shell script that:
1. Compiles the latest binaries (`cmake --build build`).
2. Iterates over a list of parameter definitions (`RUNS`).
3. Allocates a unique, non-overwriting output folder `results/run_<N>_<DDMMYY>/` for each sample.
4. Resets `input.txt` from `original_input.txt` and cleans leftover output files from previous runs.
5. Exports all `NT_*` environment variables and executes $K$ alternating `MyProject` + `MyProject2` cycles with incrementing `NT_EXECUTION_INDEX`.
6. Collects all generated output files and `results/Positions/` into the run folder, captures `stdout.log`/`stderr.log`, and writes a per-run summary `README.md`.

### Example Parameter Sweep Script (`run_parameter_sweep.sh`)

```bash
#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT_ROOT"

# Define the runs to execute (space-separated key=value pairs per run)
RUNS=()
for target_r in $(seq 20 5 40); do
  RUNS+=("beam_energy=1.2e7 beam_energy_error=0.01 beam_radius=10 target_radius=${target_r} target_length=90 interval_length=5 particles_per_second=1.0e12 cycles=10 mpi=4")
done

RUN_START="${RUN_START:-1}"
DATE_TAG="$(date +%d%m%y)"
RESULTS_DIR="${RESULTS_DIR:-$PROJECT_ROOT/results}"
mkdir -p "$RESULTS_DIR"

next_run_dir() {
  local run_number="$1"
  local candidate
  while true; do
    candidate="$RESULTS_DIR/run_${run_number}_${DATE_TAG}"
    if [[ ! -e "$candidate" ]]; then
      printf '%s\n' "$candidate"
      return
    fi
    run_number=$((run_number + 1))
  done
}

value_for() {
  local key="$1"
  local default_value="$2"
  local token
  for token in "${PARAMS[@]}"; do
    if [[ "$token" == "$key="* ]]; then
      printf '%s\n' "${token#*=}"
      return
    fi
  done
  printf '%s\n' "$default_value"
}

clean_previous_outputs() {
  rm -f To_delete_later criticality_of_process decay_data Iteration_data log output.txt
  rm -f "$RESULTS_DIR"/{neutron_counter,mean_free_path,extracted_energies,Interval_Variation,production_rate_data,output.txt,log,relative_density,printed_matrix}
  rm -rf "$RESULTS_DIR/Positions"
}

collect_if_exists() {
  local destination="$1"
  shift
  local p
  for p in "$@"; do
    [[ -e "$p" ]] && mv "$p" "$destination/"
  done
}

write_run_readme() {
  local run_dir="$1" run_number="$2" status="$3" started_at="$4" finished_at="$5"
  {
    printf '# Run %s - %s\n\n' "$run_number" "$DATE_TAG"
    printf 'Status: %s\nStarted at: %s\nFinished at: %s\n\n' "$status" "$started_at" "$finished_at"
    printf '## Parameters\n\n'
    printf -- '- Beam energy (eV): %s\n' "$BEAM_ENERGY"
    printf -- '- Beam energy relative error: %s\n' "$BEAM_ENERGY_ERROR"
    printf -- '- Beam radius (cm): %s\n' "$BEAM_RADIUS"
    printf -- '- Target radius (cm): %s\n' "$TARGET_RADIUS"
    printf -- '- Target length (cm): %s\n' "$TARGET_LENGTH"
    printf -- '- Target shape: %s\n' "$TARGET_SHAPE"
    printf -- '- Interval length (steps/day): %s\n' "$INTERVAL_LENGTH"
    printf -- '- Particles per second: %s\n' "${PARTICLES_PER_SECOND:-auto (from flux)}"
    printf -- '- Cycles (Beam+Wait pairs): %s\n' "$CYCLES"
    printf -- '- MPI processes: %s\n\n' "$MPI_PROCESSES"
    printf '## Input state before run\n\n'
    sed 's/^/    /' "$run_dir/input_initial.txt"
    printf '\n## Input state after run\n\n'
    if [[ -f "$run_dir/input_final.txt" ]]; then
      sed 's/^/    /' "$run_dir/input_final.txt"
    else
      printf '    input.txt was not produced.\n'
    fi
    printf '\n## Collected files\n\n'
    find "$run_dir" -mindepth 1 -maxdepth 2 -type f \
      | sed "s#^$run_dir/##" | sort | sed 's/^/- /'
  } > "$run_dir/README.md"
}

echo "Building simulation executables..."
cmake --build build --target all -j "${BUILD_JOBS:-4}"

run_number="$RUN_START"
for run_definition in "${RUNS[@]}"; do
  read -r -a PARAMS <<< "$run_definition"

  BEAM_ENERGY="$(value_for beam_energy 1.0e7)"
  BEAM_ENERGY_ERROR="$(value_for beam_energy_error 0.01)"
  BEAM_RADIUS="$(value_for beam_radius 10)"
  TARGET_RADIUS="$(value_for target_radius 30)"
  TARGET_LENGTH="$(value_for target_length 20)"
  TARGET_SHAPE="$(value_for target_shape 1)"
  INTERVAL_LENGTH="$(value_for interval_length 10)"
  PARTICLES_PER_SECOND="$(value_for particles_per_second "")"
  PARTICLE_FLUX="$(value_for particle_flux 1.0e6)"
  CYCLES="$(value_for cycles 10)"
  MPI_PROCESSES="$(value_for mpi 4)"

  run_dir="$(next_run_dir "$run_number")"
  current_id="$(basename "$run_dir" | cut -d'_' -f2)"
  run_number=$((current_id + 1))
  mkdir -p "$run_dir"

  cp original_input.txt input.txt
  cp input.txt "$run_dir/input_initial.txt"

  clean_previous_outputs

  export NT_BEAM_ENERGY_EV="$BEAM_ENERGY"
  export NT_BEAM_ENERGY_ERROR_FRACTION="$BEAM_ENERGY_ERROR"
  export NT_BEAM_RADIUS_CM="$BEAM_RADIUS"
  export NT_TARGET_RADIUS_CM="$TARGET_RADIUS"
  export NT_TARGET_LENGTH_CM="$TARGET_LENGTH"
  export NT_TARGET_SHAPE="$TARGET_SHAPE"
  export NT_INTERVAL_LENGTH="$INTERVAL_LENGTH"
  export NT_PARTICLE_FLUX_PER_CM2_S="$PARTICLE_FLUX"
  if [[ -n "$PARTICLES_PER_SECOND" ]]; then
    export NT_PARTICLES_PER_SECOND="$PARTICLES_PER_SECOND"
  else
    unset NT_PARTICLES_PER_SECOND
  fi

  started_at="$(date '+%Y-%m-%d %H:%M:%S %Z')"
  status="completed"
  {
    echo "Run directory: $run_dir"
    for i in $(seq 1 "$CYCLES"); do
      export NT_EXECUTION_INDEX="$i"
      echo "Cycle $i/$CYCLES — Beam phase (MyProject)..."
      mpirun -n "$MPI_PROCESSES" ./build/MyProject
      echo "Cycle $i/$CYCLES — Wait phase (MyProject2)..."
      mpirun -n "$MPI_PROCESSES" ./build/MyProject2
    done
  } > "$run_dir/stdout.log" 2> "$run_dir/stderr.log" || status="failed"
  finished_at="$(date '+%Y-%m-%d %H:%M:%S %Z')"

  cp input.txt "$run_dir/input_final.txt"
  collect_if_exists "$run_dir" \
    To_delete_later criticality_of_process decay_data Iteration_data log output.txt \
    "$RESULTS_DIR"/Positions \
    "$RESULTS_DIR"/neutron_counter \
    "$RESULTS_DIR"/mean_free_path \
    "$RESULTS_DIR"/extracted_energies \
    "$RESULTS_DIR"/Interval_Variation \
    "$RESULTS_DIR"/production_rate_data \
    "$RESULTS_DIR"/relative_density \
    "$RESULTS_DIR"/printed_matrix

  write_run_readme "$run_dir" "$current_id" "$status" "$started_at" "$finished_at"
  echo "Saved run $current_id in $run_dir ($status)"

  if [[ "$status" != "completed" ]]; then
    echo "Run $current_id failed. Check $run_dir/stderr.log" >&2
    exit 1
  fi
done

cp original_input.txt input.txt
```

### Terminal Commands to Run the Sweep

```bash
# Make the script executable
chmod +x run_parameter_sweep.sh

# Launch the parameter sweep with default settings
./run_parameter_sweep.sh

# Optional: override starting run index or build parallelism
RUN_START=10 BUILD_JOBS=8 ./run_parameter_sweep.sh
```

---

## Output Files Reference

| File (before archiving into `results/run_<N>_<DDMMYY>/`) | Description |
| :--- | :--- |
| `decay_data` | Time series of `New_Nuclei_Produced[0..5]` followed by simulation time ($\text{s}$). |
| `Iteration_data` | Two columns per step: `Iteration` and maximum secondary neutron generation depth. |
| `criticality_of_process` | Estimated effective multiplication factor $k$ and `Iteration` index. |
| `results/production_rate_data` | Ratio $N({}^{233}\text{U}) / N_{\text{exhausted}}({}^{232}\text{Th})$ versus time ($\text{s}$). |
| `results/neutron_counter` | Per-transport tallies: `N_fis`, `N_leaked`, `N_abs`, `N_n2n`, `N_incidents`, and fission energy release proxy (`190 * N_fis` in $\text{MeV}$). |
| `results/relative_density` | Atomic number densities ($\text{cm}^{-3}$) of all 6 tracked isotopes per transport call and `Iteration`. |
| `results/Interval_Variation` | Cumulative nuclide encounter probability boundaries (`[0, 1]`) and `Iteration`. |
| `results/extracted_energies` | Secondary neutron energies ($\text{eV}$), `Iteration`, and generation depth. |
| `results/Positions/Position_of_fissions_<iter>_<gen>` | Fission coordinates $(x, y, z)$, emitted neutrons, residual energy, $\bar{\nu}$, nuclide index, and channel (`1`). |
| `results/Positions/Position_of_n2n_<iter>_<gen>` | $(n, 2n)$ coordinates $(x, y, z)$, emitted neutrons, paired energies $(E_1, E_2)$, and channel (`2`). |
| `results/printed_matrix` | Diagnostic dump of normalized $5 \times 4$ reaction probability matrices. |

---

## Acknowledgments


This code was originally developed as part of the author's Master's thesis. The author acknowledges Prof. Vardaci and Barbarino for the academic supervision during the thesis work and for the discussions and validation of the physical results.

## License

This library is released under the [MIT License](LICENSE).  
Empirical nuclear cross-section and fission neutron-yield tables in `XSections/` and `Neutron-Yield/` are formatted from evaluated data provided by the [ENDF](https://www.nndc.bnl.gov/endf/) database.
