#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <cstdlib>
#include <cerrno>

constexpr double PI = 3.141592653589;

constexpr double Avogadro_Number = 6.02214076e23; // mol^-1
constexpr double Boltzmann_const = 8.6173332621e-5; //eV/K
constexpr double neutron_mass = 1.0086649158;  //uma
constexpr double proton_mass = 1.00782503224; //uma
constexpr double uma_to_mev_converter = 931.5; //MeV/uma
constexpr double m_n = 939.565378e6; //MeV

constexpr double hour_in_seconds = 3600.0;
constexpr double day_in_seconds = 86400.0;
constexpr double days_in_seconds = 86400.0;
constexpr double one_year_in_days = 365.0;
constexpr double five_yrs_in_days = 5.0 * 365.0;

constexpr double interval_length = 10.0;

constexpr int primary = 0;
constexpr int secondary = 1;

constexpr double little_side = 30.0; //cm
constexpr double side = 20.0; //cm
/*Determine the shape of the target: 0 represents a parallelogram, 1 a cylinder and 2 a sphere. 
 *In the first case we only need two parameters, two length. 
 *In the second case also, we only need two parameters, the radius and the height (or length) of the cylinder
 *In the third case we need only one parameter, the radius of the sphere.
*/
constexpr int shape = 1; 
constexpr double Th232_density = 11.724; // g/cm^3
constexpr double O_2Th232_density = 9.7; // g/cm^3

constexpr size_t Number_of_Isotopes = 6;
constexpr size_t packet_size = 2*Number_of_Isotopes + 1 ;


constexpr double Th233_half_life_seconds =  21.83*60 ;
constexpr double Pa233_half_life_seconds = 26.975*day_in_seconds ;  

enum Isotopes_indexes {
   O16 = 0,
   Th232 = 1, 
   Th233 = 2, 
   Pa233 = 3,
   U233 = 4,
   Pa234
};

/*This set of function is made to give the run paerameters via .sh file. This has been made to automatize the run start when we have to execute different run at different parameters. In such a way its possible to make a set of runs */

inline double nt_getenv_double(const char *name, double fallback) {
  const char *value = std::getenv(name);
  if (value == nullptr || *value == '\0') {
    return fallback;
  }

  char *end = nullptr;
  errno = 0;
  double parsed = std::strtod(value, &end);
  if (errno != 0 || end == value || *end != '\0') {
    return fallback;
  }
  return parsed;
}

inline int nt_getenv_int(const char *name, int fallback) {
  return static_cast<int>(nt_getenv_double(name, fallback));
}

inline double nt_interval_length() {
  return nt_getenv_double("NT_INTERVAL_LENGTH", interval_length);
}

inline double nt_target_radius_cm() {
  return nt_getenv_double("NT_TARGET_RADIUS_CM", little_side);
}

inline double nt_target_length_cm() {
  return nt_getenv_double("NT_TARGET_LENGTH_CM", side);
}

inline int nt_target_shape() {
  return nt_getenv_int("NT_TARGET_SHAPE", shape);
}
/*Those are default values*/
inline double nt_beam_radius_cm() {
  return nt_getenv_double("NT_BEAM_RADIUS_CM", 10.0);
}

inline double nt_beam_energy_ev() {
  return nt_getenv_double("NT_BEAM_ENERGY_EV", 10e6);
}

inline double nt_beam_energy_error_fraction() {
  return nt_getenv_double("NT_BEAM_ENERGY_ERROR_FRACTION", 0.01);
}

inline double nt_particle_flux_per_cm2_s() {
  return nt_getenv_double("NT_PARTICLE_FLUX_PER_CM2_S", 1e6);
}

inline double nt_particles_per_second(double beam_area_cm2) {
  return nt_getenv_double("NT_PARTICLES_PER_SECOND",
                          nt_particle_flux_per_cm2_s() * beam_area_cm2);
}

inline int nt_run_index(){
   return nt_getenv_int("NT_EXECUTION_INDEX", 0) ;
}

#endif
