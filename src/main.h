#pragma once

#ifndef MAIN_H_
#define MAIN_H_

#include "mcmc.h"

Rcpp::List build_mcmc_result(MCMC const &mcmc, bool max_runtime_reached,
                             float runtime);
Rcpp::List run_mcmc(Rcpp::List args);

#endif