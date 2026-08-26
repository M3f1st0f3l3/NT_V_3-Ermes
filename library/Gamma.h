#pragma once

#ifndef GAMMA_H
#define GAMMA_H
#include <gsl/gsl_rng.h>
#include <Nucleus.h>
#include <particle.h>

double rnd_exp(double &lambda, gsl_rng *rng);

double rnd_gamma(double &lambda, gsl_rng *rng);

std::pair<double, double> pair_n2n_energy(particle &incident_neutron, Nucleus &target_nucleus, gsl_rng *rng) ;

#endif
