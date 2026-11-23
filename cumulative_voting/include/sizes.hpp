/*
 * sizes.hpp
 *
 * The size of the election and the bounds of its threshold decryption, for
 * both halves of the program: the voters' code (params.hpp includes this) and
 * the trustees' (trustees/common.h does). It defines no short macro names:
 * params.hpp defines k, and the trustees' code, from lattice-verifiable-mixnet,
 * defines R, V, WIDTH and the like, so the two halves are compiled apart and
 * meet only here and in trustees/threshold.h.
 *
 * The elections benchmarked against each other share the knobs MSGS (voters),
 * NCAND (candidates), MIXERS (mix servers) and PARTIES (trustees), as
 * make CONFIG="-D...". MSGS and NCAND are NV and NC here, which still work.
 * The tally is homomorphic, with no mix servers, so MIXERS can only be 0; it
 * is decrypted by PARTIES = 4 trustees, as in lattice-verifiable-mixnet.
 */
#ifndef SIZES_HPP
#define SIZES_HPP

#include <cstdint>
#include "zq.hpp"

#if defined(MSGS) && !defined(NV)
#define NV MSGS
#endif
#if defined(NCAND) && !defined(NC)
#define NC NCAND
#endif
#if defined(MIXERS) && MIXERS != 0
#error "cumulative_voting: the tally is homomorphic, with no mix servers, so MIXERS can only be 0"
#endif
#if defined(PARTIES) && PARTIES != 4
#error "cumulative_voting: the tally is decrypted by 4 trustees (B_Drown is sized for them), so PARTIES can only be 4"
#endif
#ifndef NV
#define NV 100                    // number of voters
#endif
#ifndef NC
#define NC 100                     // number of candidates
#endif
#ifndef LC
#define LC 32                      // maximum vote that can be given to a single candidate
#endif
#ifndef LS
#define LS 100                     // total amount of votes a single voter can give - vote budget
#endif

#define plaintextModulus 10000009  // set p next_prime after NV*LC

/*
 * The bounds of the threshold decryption (PLAN-THRESHOLD.md, "Final
 * parameters"), computed here from NV and LC, in integers.
 */
namespace sizes {

typedef unsigned __int128 u128;

/* Trustees, xi_2: the secret key is shared additively among them. */
static constexpr int PARTIES_ = 4;
/* The ring degree and the plaintext modulus p. */
static constexpr u128 DEG = 4096;
static constexpr u128 P_MOD = plaintextModulus;

/* B_Dec, the bound on ||v - s u||_inf for the tally, in the worst case, the
 * convention of ntru_voting_impl and lattice-verifiable-mixnet: the tally
 * decrypts to m + p e with ||m||_inf <= NV LC and e = sum_i (e r_i + e2_i -
 * s e1_i), every key and encryption polynomial ternary, so each of the NV
 * ballots adds at most N + 1 + N to a coefficient of e:
 *
 *   B_Dec = p NV (2N + 1) + NV LC,   2^46.22 at NV = 1000, LC = 1.
 *
 * (Commit a3f818c sized it by a 2^-128 tail bound instead, 2^38.54, with
 * q = 2^80 - 196607; that run is in BENCHMARKS.md, 2026-11-23.) */
static constexpr u128 B_E = (u128) NV * (2 * DEG + 1);
static constexpr u128 B_DEC = P_MOD * B_E + (u128) NV * LC;

/* The drowning noise each trustee adds, ||E_j||_inf <= B_Drown: the lvm
 * paper's rule, 2^40 B_Dec / (p xi_2), as ntru_voting_impl's NTRU_BOUND_D. */
static constexpr u128 B_DROWN = ((u128) 1 << 40) * B_DEC / (P_MOD * PARTIES_);

/* Correctness and soundness of the combination: v - sum_j t_j is
 * m + p (e - sum_j E_j), at most B_Dec + p xi_2 B_Drown, and has to stay
 * below (q - 1) / 2 for its centred residue to be that integer. At
 * q = 2^88 - 25 2^16 + 1 it holds for NV up to 1717 at LC = 1. */
static_assert(B_DEC + P_MOD * PARTIES_ * B_DROWN <= (zq::Q - 1) / 2,
		"B_Dec + p xi_2 B_Drown exceeds (q - 1)/2: q is too small for this many votes");
static_assert(B_DROWN < ((u128) 1 << 62), "B_Drown and its digits fit 64 bits");

/* ND, the number of base-3 digits of the exact bound proof: the least n with
 * 3^n - 1 >= 2 B_Drown (trustees/pismall.cpp). */
static constexpr u128 pow3(int n) {
	return n == 0 ? 1 : 3 * pow3(n - 1);
}
static constexpr int nd_from(int n) {
	return pow3(n) - 1 >= 2 * B_DROWN ? n : nd_from(n + 1);
}
static constexpr int ND = nd_from(1);

}	/* namespace sizes */

#endif
