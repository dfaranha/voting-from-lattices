#pragma once

/*
 * lattice-verifiable-mixnet's include/util.hpp, trimmed to what the trustees'
 * code calls, and to the one-prime zq overloads: the generic crt, rns,
 * centred and set_signed for NFLlib's residue representation are not used on
 * a one-prime ring and are left out.
 */

#include <cstddef>
#include <cstdint>
#include <cmath>

#include <gmp.h>
#include "zq.hpp"

namespace util {

/**
 * Center op1 modulo op2
 * @param rop     result
 * @param op1     number op1 already reduced modulo op2, i.e. such that 0 <= op1
 * < op2-1
 * @param op2     modulus
 * @param op2Div2 floor(modulus/2)
 * (mpz_srcptr for op2, where lattice-verifiable-mixnet takes mpz_t const &:
 * this tree's moduli_product() returns a pointer.)
 */
inline void center(mpz_t & rop, mpz_t const &op1, mpz_srcptr op2,
		mpz_t const &op2Div2) {
	mpz_set(rop, op1);
	if (mpz_cmp(op1, op2Div2) > 0) {
		mpz_sub(rop, rop, op2);
	}
}

/* Exact comparison of ring elements, kept from lattice-verifiable-mixnet,
 * where NFLlib's operator== was element-wise; zq's == is exact as well. Both
 * arguments have to be in the same domain. */
template <class P> inline bool equal(P const &a, P const &b) {
	for (size_t cm = 0; cm < P::nmoduli; cm++) {
		for (size_t i = 0; i < P::degree; i++) {
			if (a(cm, i) != b(cm, i)) {
				return false;
			}
		}
	}
	return true;
}

/* The coefficients of a, read as they are stored (the coefficient domain, for
 * them to mean anything), centred into (-q/2, q/2]. */
template <size_t D> inline void centred(__int128 out[], zq::poly<D> const &a) {
	for (size_t i = 0; i < D; i++) {
		const zq::u128 x = a(0, i);
		out[i] = (x > zq::MODULUS / 2) ? (__int128) x - (__int128) zq::MODULUS : (__int128) x;
	}
}

/* a = the polynomial with signed coefficients v, in the coefficient domain,
 * each reduced mod q. */
template <size_t D> inline void set_signed(zq::poly<D> &a, const __int128 v[]) {
	for (size_t i = 0; i < D; i++) {
		__int128 x = v[i];
		if (x >= (__int128) zq::MODULUS || x <= -(__int128) zq::MODULUS) {
			x %= (__int128) zq::MODULUS;
		}
		a(0, i) = (zq::u128) (x < 0 ? x + (__int128) zq::MODULUS : x);
	}
}

/* dot += sum_k a_k b_k and norm += sum_k b_k^2 over n centred coefficients.
 * Exact in 128 bits when every |a_k| and |b_k| is below 2^57, so that n <= 2^12
 * products stay below 2^126; in long double otherwise. The callers turn both
 * into doubles for a rejection test, as mpz_get_d did. */
inline void dot_norm(long double &dot, long double &norm, const __int128 a[],
		const __int128 b[], size_t n) {
	const __int128 lim = (__int128) 1 << 57;
	bool small = n <= 4096;

	for (size_t k = 0; k < n && small; k++) {
		small = a[k] > -lim && a[k] < lim && b[k] > -lim && b[k] < lim;
	}
	if (small) {
		__int128 d = 0, s = 0;

		for (size_t k = 0; k < n; k++) {
			d += (__int128) (int64_t) a[k] * (int64_t) b[k];
			s += (__int128) (int64_t) b[k] * (int64_t) b[k];
		}
		dot += (long double) d;
		norm += (long double) s;
	} else {
		for (size_t k = 0; k < n; k++) {
			dot += (long double) a[k] * (long double) b[k];
			norm += (long double) b[k] * (long double) b[k];
		}
	}
}

/* out = the exact squared l2-norm of a's centred coefficients, when every one
 * is below 2^57 in absolute value (then 2^12 squares stay below 2^126).
 * Returns false otherwise, for the caller to fall back on GMP: with q of 80
 * bits a coefficient can be far larger, and a verifier's check has to be
 * exact whatever it is given. */
template <class P> inline bool norm2_small(unsigned __int128 &out, P const &a) {
	static_assert(P::degree <= 4096, "2^12 squares below 2^114 fit 128 bits");
	__int128 c[P::degree];
	const __int128 lim = (__int128) 1 << 57;

	centred(c, a);
	out = 0;
	for (size_t i = 0; i < P::degree; i++) {
		if (c[i] <= -lim || c[i] >= lim) {
			return false;
		}
		out += (unsigned __int128) ((__int128) (int64_t) c[i] * (int64_t) c[i]);
	}
	return true;
}
} // namespace util
