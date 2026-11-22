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

/* ||e||_inf of the tally's noise e = sum_i (e r_i + e2_i - s e1_i), except
 * with probability 2^-128: each coefficient is a sum of NV (2N + 1)
 * independent terms in [-1, 1], so by Hoeffding and a union bound over the
 * N = 2^12 coefficients,
 *
 *   B_e = ceil(sqrt(2 NV (2N + 1) (128 + log2(2N)) ln 2)),   log2(2N) = 13.
 *
 * In integers: ln 2 < LN2_NUM / LN2_DEN, rounded up at the 16th digit, so the
 * B_e found is the true one or (when the radicand is within 10^-16 of a
 * square) one more, never less; it is the least b with
 * b^2 LN2_DEN >= 2 NV (2N + 1) 141 LN2_NUM, by bisection, and the squaring
 * is the check. 40019 at NV = 1000. */
static constexpr u128 LN2_NUM = 6931471805599454ULL;	/* ln 2 = 0.69314718055994530942... */
static constexpr u128 LN2_DEN = 10000000000000000ULL;
static constexpr u128 BE_RADICAND = 2 * (u128) NV * (2 * DEG + 1) * (128 + 13) * LN2_NUM;
static constexpr u128 ceil_sqrt_scaled(u128 lo, u128 hi) {
	/* the least b in (lo, hi] with b^2 LN2_DEN >= BE_RADICAND, given that
	 * lo fails and hi passes */
	return hi - lo <= 1 ? hi
		: ((lo + (hi - lo) / 2) * (lo + (hi - lo) / 2) * LN2_DEN >= BE_RADICAND
			? ceil_sqrt_scaled(lo, lo + (hi - lo) / 2)
			: ceil_sqrt_scaled(lo + (hi - lo) / 2, hi));
}
static_assert(NV >= 1 && NV <= 1000000, "the bisection below is sized for up to 10^6 voters");
/* 2^22 passes for NV up to 10^6 (B_e is then about 2^20.3), and keeps every
 * square times LN2_DEN below 2^98. */
static_assert(((u128) 1 << 44) * LN2_DEN >= BE_RADICAND, "the bisection starts above B_e");
static constexpr u128 B_E = ceil_sqrt_scaled(0, (u128) 1 << 22);
static_assert(B_E * B_E * LN2_DEN >= BE_RADICAND
		&& (B_E - 1) * (B_E - 1) * LN2_DEN < BE_RADICAND,
		"B_e is the least integer whose square covers the radicand");

/* B_Dec: the tally decrypts to m + p e with ||m||_inf <= NV LC. */
static constexpr u128 B_DEC = P_MOD * B_E + (u128) NV * LC;

/* The drowning noise each trustee adds, ||E_j||_inf <= B_Drown: the lvm
 * paper's rule, 2^40 B_Dec / (p xi_2), as ntru_voting_impl's NTRU_BOUND_D. */
static constexpr u128 B_DROWN = ((u128) 1 << 40) * B_DEC / (P_MOD * PARTIES_);

/* Correctness and soundness of the combination: v - sum_j t_j is
 * m + p (e - sum_j E_j), at most B_Dec + p xi_2 B_Drown, and has to stay
 * below (q - 1) / 2 for its centred residue to be that integer. It holds for
 * NV up to 1887 at LC = 1 (2^79.0 there). */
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
