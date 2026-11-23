/*
 * The trustees' half of the program: lattice-verifiable-mixnet's include/
 * common.h, trimmed to what its commitments, its linear proof of decryption
 * and its PiSMALL engine use, on this tree's ring (include/zq.hpp,
 * q = 2^88 - 25 2^16 + 1) and this election's plaintext modulus.
 *
 * Nothing here is included by the voters' half (election.cpp, vericrypt):
 * params.hpp defines k as a macro and this file defines WIDTH, HEIGHT, SIZE
 * and the like, so the two are compiled apart and meet in threshold.h.
 */
#include <cstddef>

#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <iostream>
#include <memory>
#include <vector>
#include "zq.hpp"
#include "sizes.hpp"

#include "bench.h"
#include <sys/random.h>

using namespace std;

#ifndef COMMON_H
#define COMMON_H

/* Weight of each of the two ternary vectors a challenge is the difference of.
 * The paper takes 36, which is what its sigma_C is priced from. Nothing here
 * needs it that large: lattice-verifiable-mixnet's SOUNDNESS.md section 7
 * shows the linear proof is worth about 1 / q whatever the challenge set is,
 * since nothing makes the differences invertible in a fully split ring, so
 * the set only has to be too big to guess -- at 9 it has more than 2^98
 * elements against the 2^79 that would matter here. What the weight does buy
 * is the size of what the masking has to cover, ||beta r|| growing as its
 * square root, and so SIGMA_C and every published response with it. */
#define NONZERO     9
/* Security level to attain. */
#define LEVEL       128
/* Width k of the commitment matrix. */
#define WIDTH 	    4
/* Height of the commitment matrix. */
#define HEIGHT 	    1
/* Dimension of the committed messages. */
#ifndef SIZE
#define SIZE        2
#endif
/* Large modulus. Not named here: it is params::poly_q::moduli_product(), the
 * prime q = 2^88 - 25 2^16 + 1 of include/zq.hpp, lattice-verifiable-mixnet's.
 * q = 1 mod 2^16, so it is 1 mod 2N and Z_q supports the length-16384 NTT the
 * AEx encoding needs. 5 is the smallest non-residue, which keeps Y^2 - 5
 * irreducible and so lets pismall draw its challenges from the quadratic
 * extension; see AEX_NR there. */
/* Small modulus: the election's plaintext modulus p (include/sizes.hpp),
 * where lattice-verifiable-mixnet has 2. */
#define PRIMEP      plaintextModulus
/* Degree of the irreducible polynomial. */
#define DEGREE      4096
/* Sigma for the commitment gaussian distribution. The rejection sampling of
 * lattice-verifiable-mixnet's SOUNDNESS.md 8.1 takes its M from the norm it is
 * masking, so no value here is invalid and this is a trade of proof size
 * against restarts: ||beta r|| is about 380 at NONZERO = 9, and 2^11 leaves M
 * near 1.2. Each published coefficient costs about log2(6 SIGMA_C) bits. */
#define SIGMA_C     (1u << 11)
/* Parties that run the distributed decryption protocol: the trustees. It can
 * only be 4: B_Drown, and with it the q the tally needs, are for xi_2 = 4
 * (include/sizes.hpp, which refuses any other PARTIES). */
#ifndef PARTIES
#define PARTIES     4
#endif
#if PARTIES != 4
#error "cumulative_voting: B_Drown and q are sized for 4 trustees, so PARTIES must be 4"
#endif
static_assert(PARTIES == sizes::PARTIES_, "one count of trustees");

namespace params {
    /* One 88-bit prime, q = 2^88 - 25 2^16 + 1 (include/zq.hpp). The plaintext
     * ring is the same type, as in lattice-verifiable-mixnet. */
    using poly_p = zq::poly<DEGREE>;
    using poly_q = zq::poly<DEGREE>;
}

/* The hashes in pismall.cpp and threshold.cpp absorb a ring element as
 * 16 * DEGREE bytes. That is the whole element only while a coefficient is
 * 16 bytes, one unsigned __int128 under zq. */
static_assert(16 * DEGREE == sizeof(params::poly_q::value_type) *
              params::poly_q::nmoduli * params::poly_q::degree,
              "the hashes absorb 16 * DEGREE bytes a ring element");

/*============================================================================*/
/* Type definitions                                                           */
/*============================================================================*/

/* Class that represents a commitment key pair. */
class comkey_t {
    public:
       params::poly_q A1[HEIGHT][WIDTH - HEIGHT];
       params::poly_q A2[SIZE][WIDTH];
};

/* Class that represents a commitment. */
class commit_t {
    public:
      params::poly_q c1;
      vector<params::poly_q> c2;
};

#include "util.hpp"

void bdlop_sample_rand(vector<params::poly_q>& r);
void bdlop_sample_chal(params::poly_q& f);
bool bdlop_test_norm(params::poly_q r, uint64_t sigma_sqr);
void bdlop_commit(commit_t& com, vector<params::poly_q> m, comkey_t& key, vector<params::poly_q> r);
int  bdlop_open(commit_t& com, vector<params::poly_q> m, comkey_t& key, vector<params::poly_q> r, params::poly_q& f);
void bdlop_keygen(comkey_t& key);

#endif
