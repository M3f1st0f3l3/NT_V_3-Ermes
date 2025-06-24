#include "range.h"

bool in_range( double x, double lower_limit, double upper_limit ){
    //I'm doing a test with the skipping return statements
    //bool to_return ;
    if( x >= lower_limit && x < upper_limit ){
        return  true ;
    } /*else if ( x > upper_limit | x < lower_limit ) {
        return = false ;
    }*/

    return false ;
}

bool strict_in_range( double x, double lower_limit, double upper_limit ) {
    
    if( x > lower_limit && x < upper_limit ){
        return true ;
    }
    if ( x > upper_limit | x < lower_limit ) {
        return false ;
    }

    return false ;
}