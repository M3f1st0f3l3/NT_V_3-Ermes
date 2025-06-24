#include <iostream>
#include <fstream>
#include <array>
#include <iomanip>
#include "NT_functions.h"
#include "NT_utility.h"
#include "Encounter_Events.hpp"
#include <Director_Cosines.h>
#include <Neutron_Yield.h>
#include <armadillo>
#include <range.h>
#include <gsl/gsl_rng.h>

void initial_conditions(std::array<double, 3> &position, std::array<double, 3> &initial_position, std::array<double, 3> &director_cosines, double &E_residual, double Energy, gsl_rng* rng)
{
    E_residual = Energy;
    position[0] = initial_position[0];
    position[1] = initial_position[1];
    position[2] = initial_position[2];

    if (initial_position[0] == 0)
    {
        director_cosines[0] = 1;
        director_cosines[1] = 0;
        director_cosines[2] = 0;
    }

    if (initial_position[0] != 0)
    {
        /*double coin =drand48() ;
        director_cosines[0] = random_cosinetheta();
        director_cosines[1] = random_costheta_y(director_cosines[0], coin);
        director_cosines[2] = random_costheta_z(director_cosines[0], coin);*/
        found_director_cosines(director_cosines, rng);
    }
}

void Packet_init(double &packet, double N_incidents)
{
    double ongoing_packet = 0.0;
    ongoing_packet = N_incidents;
    packet = ongoing_packet;
}

void Encounters_w(double &N_el, double &N_abs, double &N_fis, double &N_bank, double &packet, double &Exhausted_N, const double N_incidents, double &fraction_of_N_incidents, double &New_N, double P_fis, double P_abs, double P_el, int N, double &E_residual, double Energy, std::array<double, 3> &position, std::array<double, 3> &initial_position, std::array<double, 3> &director_cosines, const std::array<int, 6> &massnumbers, const std::array<int, 6> &Neutrons_Number, std::ofstream &file, gsl_rng* rng)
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
            E_residual = 0.025;
        }
    }

    if (packet < 1)
    {
        double approx_value = round(packet);
        if (approx_value == 1 && N_incidents > 1)
        {
            N_bank++;
            Packet_init(packet, N_bank);
            initial_conditions(position, initial_position, director_cosines, E_residual, Energy, rng);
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

            N_leaked = N_leaked + packet;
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
                fraction_of_N_incidents = fraction_of_N_incidents + packet;
                initial_conditions(position, initial_position, director_cosines, E_residual, Energy, rng);
                Packet_init(packet, N_incidents);
            }

            return 1 ;

        }



    }

    if (geometrical_shape == "Parallelepiped")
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
                initial_conditions(position, initial_position, director_cosines, E_residual, Energy, rng);
                Packet_init(packet, N_incidents);
            }
            
            return 1 ;
            // Packet_init( packet, N_incidents );
            // packet = 0.0 ;
        }



    }

    return 0 ;
}

void Encounters_w(double &N_el, double &N_abs, double &N_fis, double &N_bank, double &packet, double *&Exhausted_Nuclei, double *&New_Nuclei_Produced, double &N_incidents, double &fraction_of_N_incidents, const arma::mat &Probability_Matrix, const std::array<int, 6> neutron_number, double &E_residual, double &Energy, std::array<double, 3> &position, std::array<double, 3> &initial_position, std::array<double, 3> &director_cosines, const std::array<int, 6> mass_number, std::ofstream &file, double random, std::vector<double> Encounter_Intervals, gsl_rng* rng)
{

    size_t index, second_index;
    size_t size = Encounter_Intervals.size();

    for (size_t i = 0; i < (size - 1); i++)
    {
        if (in_range(random, Encounter_Intervals[i], Encounter_Intervals[i + 1]))
        {
            index = i;
            break;
        }
    }

    double P_abs = 0, P_fis = 0, P_el = 0;

    if (index == 4)
    {
        P_el = 1.0;
        P_fis = 0.0;
        P_abs = 0.0;
    }
    else
    {

        if (index == 5)
        {
            second_index = 4;
        }
        else
        {
            second_index = index;
        }
        P_el = Probability_Matrix(second_index, 0);
        P_fis = Probability_Matrix(second_index, 1);
        P_abs = Probability_Matrix(second_index, 2);
    }

    double total_captured = packet * (P_fis + P_abs);
    double total_absorbed = packet * P_abs;
    double total_fissions = packet * P_fis;

    N_fis = N_fis + total_fissions;
    N_abs = N_abs + total_absorbed;
    fraction_of_N_incidents += total_captured;

    Exhausted_Nuclei[index] += total_captured;

    for (size_t i = 0; i < neutron_number.size(); i++)
    {
        // The double condition is posed because even if the first condition is right, nucleus can still have differents mass numbers and euquals neutron number. The conseguence is that you could produce differents nucleus from the ones you want
        double next_neutron_number = neutron_number[index] + 1 ;
        double next_mass_number = mass_number[index] + 1 ;
        if (neutron_number[i] == next_neutron_number && mass_number[i] == next_mass_number)
        {
            New_Nuclei_Produced[i] += total_absorbed;

            break;
        }
    }

    double mean_neutrons;
    if (mass_number[index] != 16 && mass_number[index] != 234)
    {
        mean_neutrons = Neutron_Yield(E_residual, index);
    }
    else
    {
        mean_neutrons = 0.0;
    }

    double Neutrons_produced = total_fissions * mean_neutrons;
    packet = packet * P_el;

    if (Neutrons_produced >= 1)
    {
        file << std::setprecision(4) << position[0] << " " << position[1] << " " << position[2] << " " << Neutrons_produced << " " << E_residual << " " << mean_neutrons << " " << index << std::endl;
    }

    

    if (packet > 1)
    {

        found_director_cosines(director_cosines, rng);

        if (E_residual > 0.025)
        {
            E_residual = E_residual * (1 - fraction(mass_number[index]));
        }
    }
    else if (packet <= 1)
    {

        double approx_value = round(packet);

       /*if (approx_value == 1 && N_incidents > 1)
        {
            N_bank++;
            Packet_init(packet, N_bank);  maybe this event can give problems with the counter 
            initial_conditions(position, initial_position, director_cosines, E_residual, Energy);
        } */
        if (approx_value == 0 && N_incidents > 1)
        {
            fraction_of_N_incidents = N_incidents;
            packet = approx_value;
        }
        else if (packet < 0.1 && N_incidents <= 1)
        {
            fraction_of_N_incidents = N_incidents;
            packet = approx_value;
        }
    }
}
