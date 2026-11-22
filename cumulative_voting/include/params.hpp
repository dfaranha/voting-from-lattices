/*
 * params.hpp
 *
 *  Created on: Sep 5, 2022
 *      Author: valeh
 */

#ifndef PARAMS_HPP_
#define PARAMS_HPP_

#include <gmpxx.h>
#include "zq.hpp"

namespace parameters{
	using poly_t = zq::poly<4096>;
	const size_t MU=1, LAMBDA=1;
}

using poly_t = zq::poly<4096>;

/* NV, NC, LC, LS, the plaintext modulus p and the bounds of the trustees'
 * decryption: sizes.hpp, which the trustees' code reads too. */
#include "sizes.hpp"
#define delta_1 (1L<<32)           // rejection sampling parameter
#define beta_1 1024                // rejection sampling and MSIS parameter
#define k 2                        // soundness boost and automorphism order parameter

#define SYMBYTES 32                // output of hash functions in bytes

#endif /* PARAMS_HPP_ */
