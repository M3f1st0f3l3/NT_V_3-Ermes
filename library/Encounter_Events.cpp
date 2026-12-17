#include <iostream>
#include <fstream>
#include <array>
#include <iomanip>
#include "NT_functions.h"
#include "Encounter_Events.hpp"
#include <Director_Cosines.h>
#include <Neutron_Yield.h>
#include <armadillo>
#include <range.h>
#include <gsl/gsl_rng.h>
#include <print_in_file.h>
#include <Gamma.h>
#include <Reaction_Counters.h>
#include "constants.h"

// #define primary 0
// #define secondary 1

void initial_conditions(std::array<double, 3> &position, std::array<double, 3> &initial_position, std::array<double, 3> &director_cosines, double &E_residual, double Energy, gsl_rng* rng, int generation)
{
    E_residual = Energy;
    position[0] = initial_position[0];
    position[1] = initial_position[1];
    position[2] = initial_position[2];

    if ( generation == primary)
    {
        director_cosines[0] = 1.0;
        director_cosines[1] = 0.0;
        director_cosines[2] = 0.0;
    } else if (generation == secondary)
    {
        found_director_cosines(director_cosines, rng);
    }
}

//maybe I will no longer use this function and I will delete it later
void Packet_init(double &packet, double N_incidents)
{
    double ongoing_packet = 0.0;
    ongoing_packet = N_incidents;
    packet = ongoing_packet;
}


void Encounters_w(double &N_el, double &N_abs, double &N_fis, double &N_bank, double &packet, double &Exhausted_N, const double N_incidents, double &fraction_of_N_incidents, double &New_N, double P_fis, double P_abs, double P_el, int N, double &E_residual, double Energy, std::array<double, 3> &position, std::array<double, 3> &initial_position, std::array<double, 3> &director_cosines, const std::array<int, 6> &massnumbers, const std::array<int, 6> &Neutrons_Number, std::ofstream &file, gsl_rng* rng, int generation)
{
    N_fis = N_fis + packet * P_fis;
    N_abs = N_abs + packet * P_abs;

    double total_captured = packet * (P_fis + P_abs);
    double total_absorbed = packet * P_abs;
    double total_fissions = packet * P_fis;
    // std::cout << total_absorbed << " " << total_fissions << "\n" ;

    Exhausted_N += total_captured;

    for (size_t i = 0; i < Neutrons_Number.size(); i++)
    {
        if (Neutrons_Number[i] == (N + 1))
        {
            New_N += total_absorbed;
        }
    }

    fraction_of_N_incidents += total_captured;

    double mean_neutrons;
    size_t target_number = 0;

    for (size_t j = 0; j < Neutrons_Number.size(); j++)
    {
        if (N == Neutrons_Number[j])
        {
            target_number = j;
            break;
        }
    }

    if (massnumbers[target_number] != 16)
    {
        mean_neutrons = Neutron_Yield(E_residual, target_number);
    }
    else
    {
        mean_neutrons = 0;
    }

    double Neutrons_produced = mean_neutrons * total_fissions;

    // std::cout << mean_neutrons << "\n" ;
    // std::cout << Neutrons_produced << "\n";

    if (Neutrons_produced >= 1)
    {
        file << std::setprecision(4) << position[0] << " " << position[1] << " " << position[2] << " " << Neutrons_produced << " " << E_residual << " " << mean_neutrons << std::endl;
    }

    packet = packet * P_el;

    if (packet >= 1)
    {

        found_director_cosines(director_cosines, rng);

        if (E_residual > 0.025)
        {
            E_residual = E_residual * (1 - fraction(massnumbers[target_number]));
        }
        if (E_residual <= 0.025)
        {
            E_residual = 0.025; //Don't allow neutron energy to go below thermal
        }
    }

    if (packet < 1)
    {
        double approx_value = round(packet);
        if (approx_value == 1 && N_incidents > 1)
        {
            N_bank++;
            Packet_init(packet, N_bank);
            initial_conditions(position, initial_position, director_cosines, E_residual, Energy, rng, generation);
        }
        else if (approx_value == 0)
        {

            // packet = 0.0 ;
            /*
            initial_conditions( position, initial_position, director_cosines, E_residual, Energy ) ;
            */
            fraction_of_N_incidents = N_incidents;
        }
    }
    // I'm switching one condition here, from greater than to less then, because revisiting it, it seems a better suitable condition
    // Tryng a run without this part below
    /*
    if (abs(N_incidents - fraction_of_N_incidents) < N_bank && abs(N_incidents - fraction_of_N_incidents) < 1)
    {
        packet = N_bank;
        initial_conditions( position, initial_position, director_cosines, E_residual, Energy ) ;
    }
    */
}

bool Geometry_Checking(double &N_leaked, double &fraction_of_N_incidents, const double N_incidents, double &packet, double &E_residual, double Energy, std::array<double, 3> &initial_position, std::array<double, 3> &position, std::array<double, 3> &director_cosines, const std::array<double, 3> &xsi, const std::string &geometrical_shape, gsl_rng* rng)
{
    if (geometrical_shape == "Cylindrical")
    {
        if (xsi[0] > 1 || xsi[0] < 0 || xsi[1] > 1)
        {

            N_leaked += packet*N_incidents ;
            if (N_leaked > N_incidents + 1)
            {
                std::cerr << "Problem, the number of leaked neutrons is greater than the one of incident ones \n";
            }
            bool unitariety_of_weight = true;
            if (unitariety_of_weight)
            {
                fraction_of_N_incidents = N_incidents;
                if (N_leaked == 0.0)
                {
                    std::cerr << "Problem, the number of neutrons leaked wasn't updated as it should \n";
                }
            }
            else
            {
                fraction_of_N_incidents += packet*N_incidents ;
                initial_conditions(position, initial_position, director_cosines, E_residual, Energy, rng, secondary);
            }

            return 1 ;

        }



    } else if (geometrical_shape == "Parallelepiped")
    {
        if (xsi[0] > 1.0 || xsi[0] < 0.0 || xsi[1] > 0.5 || xsi[1] < -0.5 || xsi[2] > 0.5 || xsi[2] < -0.5)
        {
            N_leaked = N_leaked + packet;
            bool unitariety_of_weight = true;
            if (unitariety_of_weight)
            {
                fraction_of_N_incidents = N_incidents;
                if (N_leaked == 0.0)
                {
                    std::cerr << "Problem, the number of neutrons leaked wasn't updated as it should \n";
                }
            }
            else
            {
                fraction_of_N_incidents = fraction_of_N_incidents + packet;
                initial_conditions(position, initial_position, director_cosines, E_residual, Energy, rng, secondary);
                Packet_init(packet, N_incidents);
            }
            
            return 1 ;

        }



    }

    //To add the spherical geometry case. I need to implement the calculation I made by hand

    return 0 ;
}

size_t select_index(double random, std::vector<double> Encounter_Intervals){
    size_t index = 0 ;
    size_t size = Encounter_Intervals.size();
    //From here on
    for (size_t i = 0; i < (size - 1); i++)
    {
        if (in_range(random, Encounter_Intervals[i], Encounter_Intervals[i + 1]))
        {
            index = i;
            break;
        }
    }
    return index ;
}

void Encounters_w(double &N_el, double &N_abs, double &N_fis, double &N_bank, double &packet, double *&Exhausted_Nuclei, double *&New_Nuclei_Produced, double &N_incidents, double &fraction_of_N_incidents, const arma::mat &Probability_Matrix, const std::array<int, 6> neutron_number, double &E_residual, double &Energy, std::array<double, 3> &position, std::array<double, 3> &initial_position, std::array<double, 3> &director_cosines, const std::array<int, 6> mass_number, std::ofstream &file, double random, std::vector<double> Encounter_Intervals, gsl_rng* rng)
{

    size_t index = select_index(random, Encounter_Intervals) ;

    double P_abs = 0., P_fis = 0., P_el = 0.;

    if (index == 5)
    {
        P_el = 1.0;
        P_fis = 0.0;
        P_abs = 0.0;
    }
    else
    {
        P_el = Probability_Matrix(index, 0);
        P_fis = Probability_Matrix(index, 1);
        P_abs = Probability_Matrix(index, 2);
    }
    //To here. It can be encapsulated in a function
    double total_captured = packet * (P_fis + P_abs);
    double total_absorbed = packet * P_abs;
    double total_fissions = packet * P_fis;

    N_fis += N_incidents*total_fissions;
    N_abs += N_incidents*total_absorbed;
    fraction_of_N_incidents += N_incidents*total_captured; 
   //Can line 231-254 be generalized more?

    Exhausted_Nuclei[index] += N_incidents*total_captured;

    for (size_t i = 0; i < neutron_number.size(); i++)
    {
        // The double condition is posed because even if the first condition is right, nucleus can still have differents mass numbers and euquals neutron number. The conseguence is that you could produce differents nucleus from the ones you want
        double next_neutron_number = neutron_number[index] + 1 ;
        double next_mass_number = mass_number[index] + 1 ;
        if (neutron_number[i] == next_neutron_number && mass_number[i] == next_mass_number)
        {
            New_Nuclei_Produced[i] += N_incidents*total_absorbed;

            break;
        }
    }

    double mean_neutrons;
    //Here I should be able to replace this two conditiosn only with one, 
    //related to the number of fissions. Indeed, if total_fissions == 0.0 this should work
    if (mass_number[index] != 16 && mass_number[index] != 234)
    {
        mean_neutrons = Neutron_Yield(E_residual, index);
    }
    else
    {
        mean_neutrons = 0.0;
    }

    double Neutrons_produced = N_incidents * total_fissions * mean_neutrons;
    packet = packet * P_el;

    if (Neutrons_produced >= 1)
    {
        write_in_file(file, index, position, Neutrons_produced, E_residual, mean_neutrons ) ;
    }

    
    if ( packet > 0.001 )
    {

        found_director_cosines(director_cosines, rng);

        if (E_residual > 0.025)
        {
            E_residual = E_residual * (1 - fraction(mass_number[index]));
        }
    } else {
	    fraction_of_N_incidents = N_incidents ;
	    packet = 0.0 ;
    }
}

std::vector<double> matrix_horizontal_slice(const arma::mat Matrix, const size_t &index ){
    std::vector<double> slice(Matrix.n_cols) ;
    for(size_t i = 0; i < slice.size(); ++i){
        slice[i] = Matrix(index, i) ;
    }
    return slice ;

}

/*
This function should return probabilities of having various reactions, but it has to be designed in a way that at a certain point, encountered certain nuclei, their reaction will be only the elastic scattering. This is due to the physical limitation of the simulation and for the lack of real cross section for certain reactions. So at least we suppose there's scattering. 
*/

bool admissible_mass(const Material &target, const size_t &index){

    std::vector <std::pair<int, int> > mass_charge_numbers ={
        {16,8}, {232, 90}, {233,90}, {233, 91}, {233, 92}
    } ;
    
    size_t size = mass_charge_numbers.size() ;
    int A_i = target.get_ithMassNumber(index) ;
    int Z_i = target.get_ithAtomicNumber(index) ;
    for( size_t i = 0; i < size ; i++){
        if(A_i == mass_charge_numbers[i].first && Z_i == mass_charge_numbers[i].second) return true ;
    }
    return false;
};

std::vector<double> Probability_selection_from_target(const arma::mat Matrix, const Material &target, const size_t &index){

    bool valid_nuclei_encountered = admissible_mass(target, index) ;
    if( valid_nuclei_encountered){
        return matrix_horizontal_slice(Matrix, index) ;
    }
    std::vector<double> std_probability = {1.0, 0.0, 0.0, 0.0} ; /* elastic, absorption, fission and n2n */
    return std_probability ;

};

void transmute_target( double *&New_Nuclei_Produced, const size_t &index, const Material &target, const double &absorbed_part ){


    int next_neutron_number = target.get_ithNeutronNumber(index) + 1 ;
    int next_mass_number = target.get_ithMassNumber(index) + 1 ;
    for (size_t i = 0; i < target.get_Size(); ++i ){
            int neutron_number = target.get_ithNeutronNumber(i) ;
            int mass_number = target.get_ithMassNumber(i) ;
            if (neutron_number == next_neutron_number && mass_number == next_mass_number)
        {
            New_Nuclei_Produced[i] += absorbed_part ;

            break;
        }
    }
}

double fission_mean_neutrons(const size_t &index, const Material &target, const double &E_residual ){

    if(admissible_mass(target, index)){

        return Neutron_Yield(E_residual, index) ;

    }

    return 0.0;

}


void Encounters_w_V3(double &N_incidents, double &Fraction_of_N_incidents, double &packet, const Material &target, const arma::mat &Probability_Matrix, double *&Exhausted_Nuclei, double *&New_Nuclei_Produced, size_t index, double &E_residual, double &Energy, particle &n, std::vector<std::ofstream> &reaction_files, React_counts &N, gsl_rng *rng) {

    std::vector<double> current_Probabilities = Probability_selection_from_target(Probability_Matrix, target, index) ;

    double P_el = current_Probabilities[0]; 
    double P_fis = current_Probabilities[1];
    double P_abs = current_Probabilities[2];
    double P_n2n = current_Probabilities[3];

    double total_captured = packet*(P_abs+P_fis+P_n2n) ;
    double total_absorbed = packet*P_abs ;
    double total_fissions = packet*P_fis ;
    double total_n2n = packet*P_n2n ;

    Fraction_of_N_incidents += N_incidents*total_captured ;

    /*
    Here i will use the function admissable mass to upgrade only certains exhausted nuclei, while updating target consistency.
    This reduces the computational strain of the simulation, reducing also physical accuracy. But it should be a fair trade.
    */
   if(admissible_mass(target, index)){
        double absorbed_part = N_incidents*total_absorbed ;
        N.N_abs += absorbed_part ;
        transmute_target( New_Nuclei_Produced, index, target, absorbed_part) ;
   }

   double FISSION_MEAN_NEUTRONS = fission_mean_neutrons(index, target, E_residual) ;
   N.N_fis += N_incidents*total_fissions ; 
   double fission_neutrons = N_incidents*total_fissions*FISSION_MEAN_NEUTRONS;
   std::array<double,3> position = n.get_Position() ;

   packet *= P_el ;
   N.N_el += packet * N_incidents ;
   
   /*
    Simple convention: 1 refers to fission, 2 to n2n channel 
   */
   if (fission_neutrons >= 1) {
        const unsigned int fission_reaction_index = 1 ; 
        write_in_file(reaction_files[0], index, position, fission_neutrons, E_residual, FISSION_MEAN_NEUTRONS, fission_reaction_index ) ;
   }

   /* I will construct a function which returns the pair of energy of the two neutrons emitted in the n2n reaction */
   int A = target.get_ithMassNumber(index)+1 ;
   int Z = target.get_ithAtomicNumber(index) ;
   double total_neutrons_from_N2N = N_incidents*total_n2n ;
   N.N_n2n += total_neutrons_from_N2N ;
   Nucleus target_nucleus(Z, A) ; 
 
   
   const unsigned int N2N_reaction_index = 2 ;
   if(total_neutrons_from_N2N >= 1 ){
        std::pair<double, double> N2N_Energies = pair_n2n_energy(n, target_nucleus, rng);
        write_in_file(reaction_files[1], index, position, total_neutrons_from_N2N, N2N_Energies, N2N_reaction_index);
    }

   Exhausted_Nuclei[index] += N_incidents*total_captured ;
   

    if ( packet > 0.001 )
    {

        n.get_random_direction(rng) ;
        double E_n = n.get_Energy() ;
        if (E_n > 0.025)
        {
            n.Energy_after_collision(target.get_ithMassNumber(index)) ;
            E_residual = n.get_Energy() ;
        }
    } else {
	    Fraction_of_N_incidents = N_incidents ;
	    packet = 0.0 ;
    }

}
