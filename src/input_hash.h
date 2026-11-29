#ifndef INPUT_HASH_H_
#define INPUT_HASH_H_

#include <Rcpp.h>

#include <string>

/// Compute the SHA-256 hex digest of the canonical input data the sampler reads
/// from `args` without constructing `GenotypingData` or modifying static state.
std::string input_sha256(Rcpp::List args);

#endif  // INPUT_HASH_H_
