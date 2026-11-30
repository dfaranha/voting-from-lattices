/*
 * dgauss.hpp
 *
 * An exact sampler of the discrete Gaussian on Z, centre 0, for an integer
 * sigma: P(x) proportional to exp(-x^2 / (2 sigma^2)). It is Canonne, Kamath
 * and Steinke's ("The Discrete Gaussian for Differential Privacy", NeurIPS
 * 2020, Algorithms 1 to 3): a discrete Laplace of scale t = sigma + 1 by
 * rejection, then accepted with probability exp(-(|y| - sigma^2/t)^2 /
 * (2 sigma^2)). Every Bernoulli trial is of a rational probability, decided
 * exactly from uniform bits (bern_frac), so the output is exactly the
 * discrete Gaussian, given uniform bits; there is no floating point.
 *
 * Randomness from zq62::prng. Not constant time: the prover's masks are
 * sampled once a proof, on the decryptor's own machine.
 */
#ifndef DGAUSS_HPP
#define DGAUSS_HPP

#include <cstdint>
#include <stdexcept>
#include "zq62.hpp"

namespace dgauss {

using zq62::u128;
using zq62::prng;

/* Bernoulli(a / b), for 0 <= a and 0 < b < 2^127: a uniform u in [0, 1) is
 * compared with a / b one binary digit at a time, both read lazily (two bits
 * of u expected). */
__attribute__((always_inline)) static inline bool bern_frac(prng &g, u128 a, u128 b) {
	if (a >= b) return true;
	if (a == 0) return false;
	if ((b >> 63) == 0) {		/* the same, in 64 bits */
		uint64_t r = (uint64_t) a, d64 = (uint64_t) b;
		for (;;) {
			r <<= 1;
			unsigned d = r >= d64;
			if (d) r -= d64;
			unsigned u = g.bit();
			if (u != d) return u < d;
		}
	}
	u128 r = a;
	for (;;) {
		r <<= 1;
		unsigned d = r >= b;
		if (d) r -= b;
		unsigned u = g.bit();
		if (u != d) return u < d;
	}
}

/* Bernoulli(exp(-a / b)) for 0 <= a <= b < 2^127 (CKS Algorithm 1, gamma in
 * [0, 1]): with K the first index whose Bernoulli(gamma / K) fails, true iff
 * K is odd. */
__attribute__((always_inline)) static inline bool bern_exp_small(prng &g, u128 a, u128 b) {
	const bool small = (b >> 64) == 0;
	uint64_t k = 1;
	for (;;) {
		/* gamma / k = a / (b k), or the product of Bernoulli(a / b) and
		 * Bernoulli(1 / k) where b k might not fit */
		bool t = (small && k < (1ULL << 62)) ? bern_frac(g, a, b * k)
			: (bern_frac(g, a, b) && bern_frac(g, 1, k));
		if (!t) break;
		k++;
	}
	return (k & 1) != 0;
}

/* Bernoulli(exp(-a / b)) for any a >= 0, 0 < b < 2^127: one
 * Bernoulli(exp(-1)) for each unit of a / b, then the fraction. */
static inline bool bern_exp(prng &g, u128 a, u128 b) {
	if (a <= b) return bern_exp_small(g, a, b);
	u128 whole = a / b, frac = a % b;
	for (u128 i = 0; i < whole; i++) {
		if (!bern_exp_small(g, 1, 1)) return false;
	}
	return bern_exp_small(g, frac, b);
}

/* The discrete Laplace of scale t: P(x) proportional to exp(-|x| / t)
 * (CKS Algorithm 2 with s = 1). 0 < t < 2^62. */
static inline int64_t laplace(prng &g, uint64_t t) {
	for (;;) {
		uint64_t u = g.uniform(t);
		if (!bern_exp_small(g, u, t)) continue;
		uint64_t v = 0;
		while (bern_exp_small(g, 1, 1)) v++;
		/* x = u + t v, below 2^63 but with probability exp(-2^63 / t) */
		u128 x = (u128) u + (u128) t * v;
		if (x >> 63) continue;
		unsigned y = g.bit();
		if (y == 1 && x == 0) continue;
		return y ? -(int64_t) x : (int64_t) x;
	}
}

/* The discrete Gaussian of parameter sigma, an integer in [1, 2^31] (CKS
 * Algorithm 3). With t = sigma + 1 and m = sigma t, the acceptance exponent
 * (|y| - sigma^2/t)^2 / (2 sigma^2) is D^2 / (2 m^2) with D = ||y| t - sigma^2|;
 * writing D = a m + r, 0 <= r < m, it is a^2/2 + a r/m + r^2/(2 m^2), so the
 * trial is three independent ones whose numerators and denominators fit in
 * 128 bits. */
static inline int64_t sample(prng &g, uint64_t sigma) {
	if (sigma < 1 || sigma > (1ULL << 31)) {
		throw std::invalid_argument("dgauss: sigma out of range");
	}
	const uint64_t t = sigma + 1;
	const u128 s2 = (u128) sigma * sigma;
	const u128 m = (u128) sigma * t;
	for (;;) {
		int64_t y = laplace(g, t);
		u128 ay = (u128) (y < 0 ? -(uint64_t) y : (uint64_t) y);
		u128 yt = ay * t;
		u128 d = (yt >= s2) ? yt - s2 : s2 - yt;
		u128 a = 0, r = d;
		if (d >= m) { a = d / m; r = d % m; }
		if (!bern_exp(g, a * a, 2)) continue;
		if (!bern_exp(g, a * r, m)) continue;
		if (!bern_exp(g, r * r, 2 * m * m)) continue;
		return y;
	}
}

}	/* namespace dgauss */

#endif
