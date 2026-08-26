//
// Created by Antonio Cicchella on 02/10/24.
//

#include "print_time.h"
#include <iostream>
#include "constants.h"

// #define hour_in_seconds 3600.0
// #define day_in_seconds 86400.0
//This works with the time in seconds

void print_time( double &time_to_print) {
    if (time_to_print < hour_in_seconds) {
        std::cout << "Time: " << time_to_print << "s" << "\n" ;
    } else if( time_to_print >= hour_in_seconds && time_to_print < day_in_seconds ) {
        double time_in_hours = time_to_print/hour_in_seconds ;
        std::cout << "Time: " << time_in_hours << "h" << "\n" ;
    } else if (time_to_print >= day_in_seconds && time_to_print < 365*day_in_seconds) {
        double time_in_day = time_to_print/day_in_seconds ;
        std::cout << "Time: " << time_in_day << "days" << "\n" ;
    } else if ( time_to_print >= 365*day_in_seconds ){
        double time_in_year = time_to_print/(365*day_in_seconds) ;
        std::cout << "Time: " << time_in_year << "years" << "\n" ;
    }
}

void print_time( double & time_to_print, const std::string & phrase_to_print ) {

    if (time_to_print < hour_in_seconds) {
        std::cout << phrase_to_print << ": " << time_to_print << "s" << "\n" ;
    } else if( time_to_print >= hour_in_seconds && time_to_print < day_in_seconds ) {
        double time_in_hours = time_to_print/hour_in_seconds ;
        std::cout << phrase_to_print << ": " << time_in_hours << "h" << "\n" ;
    } else if (time_to_print >= day_in_seconds &&  time_to_print < 365*day_in_seconds ) {
        double time_in_day = time_to_print/day_in_seconds ;
        std::cout << phrase_to_print << ": " << time_in_day << "days" << "\n" ;
    }  else if ( time_to_print >= 365*day_in_seconds ){
        double time_in_year = time_to_print/(365*day_in_seconds) ;
        std::cout << phrase_to_print << ": " << time_in_year << "years" << "\n" ;
    }
}
