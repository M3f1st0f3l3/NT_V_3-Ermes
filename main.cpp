#include <Beam_and_Wait.h>
#include <CrossSectionManager.h>
#include <DATA.h>
#include <Decay_chain.h>
#include <NT_functions.h>
#include <NeutronYieldManager.h>
#include <constants.h>
#include <array>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <gsl/gsl_rng.h>
#include <iostream>
#include <mpi.h>
#include <string>

// #define day_in_seconds 86400.0

int main(int argc, char **argv) {

  //------- Initialize open-mpi -------------------//

  MPI_Init(&argc, &argv);

  int WORLD_size;
  MPI_Comm_size(MPI_COMM_WORLD, &WORLD_size);

  int WORLD_rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &WORLD_rank);

  // Initialize random variables with a method for the extraction,
  // gsl_rng_mt19937, which correspond to the Mersenne Twister algorithm
  // and imposing a different seed for each rank: rank 0: 33, rank 1: 34 ...

  gsl_rng *rng = gsl_rng_alloc(gsl_rng_mt19937);
  gsl_rng_set(rng, WORLD_rank + 33);

  // Loading the cross sections
  DATA = X_Sec_manager::getInstance().getXsec();

  // Loading the neutron yields once, before entering the transport loops
  NEUTRON_YIELD_DATA = NeutronYieldManager::getInstance().getYieldData();

  std::array<double, 3> initial_position = {
      0,
      0,
      0,
  };

  auto *New_Nuclei_Produced = new double[6]();
  auto *Exhausted_Nuclei = new double[6]();
  auto **data_to_read = new double *[2];
  for (size_t i = 0; i < 2; i++) {
    data_to_read[i] = new double[8];
  }

  std::string input = "input.txt";
  fill_matrix(input, data_to_read, 2);
  if (WORLD_rank == 0) {
    for (size_t i = 0; i < 2; i++) {
      for (size_t j = 0; j < 8; j++) {
        std::cout << data_to_read[i][j] << " ";
      }
      std::cout << "\n";
    }
  }

  for (size_t i = 0; i < 6; i++) {
    Exhausted_Nuclei[i] = data_to_read[0][i];
  }

  for (size_t i = 0; i < 6; i++) {
    New_Nuclei_Produced[i] = data_to_read[1][i];
  }

  int Iteration = static_cast<int>(data_to_read[1][6]);
  // Possible update: lines from 51 to 67 can be moved inside a function ->
  // saves 17 lines to the main! std::cout << header << "\n";

  // srand(33) ; // NOLINT(*-msc51-cpp) -> I'mm changing the generator of random
  // numbers

  double initial_time = data_to_read[0][6] * day_in_seconds;
  double time_counter = 0;
  int Primary_or_Secondary = 0;
  std::vector<double> Half_Lifes(2);
  Half_Lifes[0] = 21.83 * 60;
  Half_Lifes[1] = 26.975 * day_in_seconds;
  // int size = 5 ;
  // double interval_length = 1;
  std::vector<double> N_0(2, 0);

  N_0[0] = New_Nuclei_Produced[2];
  N_0[1] = New_Nuclei_Produced[3];

  std::vector<double> Decay_Constants(2);

  decay_const_array(Half_Lifes, Decay_Constants);

  //------- Initial conditions of the beam  -------//
  double radius = nt_beam_radius_cm(); // in cm
  double Area = PI * radius * radius;
  double Energy = nt_beam_energy_ev(); // eV
  // double low_energy_days = 100 ;
  // double one_year_in_days = 365; // suppose a very longrun
  // Uncomment the next lines of code if you want a
  //  Run with a mixed approach, supposing to have a good control on the
  //  beam energy thanks to a moderator.
  /*if ( initial_time/day_in_seconds < one_year_in_days ){
     Energy = 300 ;
  } else if ( initial_time/day_in_seconds >= one_year_in_days ){
     Energy = 12e6 ;
     if(WORLD_rank == 0){ std::cout << "Energy changed correctly" << std::endl ;
  }
  }*/
  // double critical =  3.8e17; ; //The critical flux described by Rubbia in
  // cm^-2 *s^-1
  /*if ( Energy >=  1e6 ){ critical = 3.8e17; }
  else if( Energy < 1e6) { critical = 1.1e16; }*/
  // double overcritical = 0.5 ; //This value shows how much under or above the
  // critical value one is
  double N = nt_particles_per_second(Area); // Neutrons per second inciding on the target

  std::chrono::time_point<std::chrono::steady_clock> start =
      std::chrono::steady_clock::now();
  double first_beam_time = data_to_read[0][7] * day_in_seconds;

  if (WORLD_rank == 0) {
    std::filesystem::path path = "results/Positions/";
    if (exists(path) == false) {
      std::system("mkdir "
                  "results/Positions/");
    }
  }
  bool event_notification = true;
  if (event_notification == true) {
    Beam_on_Target(N, time_counter, initial_time, first_beam_time, Energy,
                   WORLD_rank, initial_position,
                   Decay_Constants, New_Nuclei_Produced, Exhausted_Nuclei,
                   Iteration, Primary_or_Secondary, N_0, rng);
    event_notification = false;
  }
  if (event_notification == false) {
    if (WORLD_rank == 0) {
      std::string syncrho = "To_delete_later";
      std::ifstream input(syncrho);
      int counter = 0;
      double data[6];
      std::string line;
      while (std::getline(input, line)) {
        std::stringstream ss(line);
        if (ss >> data[0] >> data[1] >> data[2] >> data[3] >> data[4] >>
            data[5]) {
          if (counter == 0) {
            for (size_t i = 0; i < 6; i++) {
              Exhausted_Nuclei[i] = data[i];
            }
          } else if (counter == 1) {
            for (size_t i = 0; i < 6; i++) {
              New_Nuclei_Produced[i] = data[i];
            }
          }
          counter++;
        }
      }
      input.close();
      std::system("rm To_delete_later");
      std::string output = "output.txt";
      std::ofstream outputfile(output, std::ios::trunc);
      for (size_t i = 0; i < 6; i++) {
        outputfile << Exhausted_Nuclei[i] << " ";
      }
      // new_time is the time the next run has to take as final time for the
      // beam time
      std::cout << "The number of incident neutrons each dt was: "
                << N * (days_in_seconds / nt_interval_length()) << std::endl;
      double first_beam_time_in_days = first_beam_time / day_in_seconds;
      // I'm gonna try different wait time in order to make the beam time
      // greater or lower The original I evaluated is of 27days
      // double five_yrs_in_days = 5 * 365;
      double new_time;

      // The idea behind this block is that after five years one has so much 
      // 233U that the probability to hit it is much larger than the one of
      // hitting 233Pa
      if (first_beam_time_in_days <= five_yrs_in_days) {
        new_time = first_beam_time_in_days + 30;
      }/* else if (first_beam_time_in_days > five_yrs_in_days) {
        new_time = first_beam_time_in_days + 20;
      }*/
      outputfile << first_beam_time_in_days << " " << new_time << std::endl;
      for (size_t i = 0; i < 6; i++) {
        outputfile << New_Nuclei_Produced[i] << " ";
      }
      std::cout << "La run termina all'iterazione: " << Iteration << std::endl;
      outputfile << Iteration << " " << 0;
      outputfile.close();
      std::system("cp output.txt input.txt");

      for (int i = 0; i < 6; i++) {
        std::cout << "Rank: " << WORLD_rank << " " << New_Nuclei_Produced[i]
                  << " ";
      }
      std::cout << "\n";
    }
  }

  std::chrono::time_point<std::chrono::steady_clock> end =
      std::chrono::steady_clock::now();
  std::cout << "Rank:" << WORLD_rank << ", duration:" << (end - start)
            << std::endl;

  delete[] New_Nuclei_Produced;
  delete[] Exhausted_Nuclei;
  for (size_t i = 0; i < 2; i++) {
    delete[] data_to_read[i]; // Free each array of doubles
  }
  delete[] data_to_read; // Free the array of pointers

  DATA.clear();
  NEUTRON_YIELD_DATA = {};
  gsl_rng_free(rng);
  MPI_Finalize();

  return 0;
}
