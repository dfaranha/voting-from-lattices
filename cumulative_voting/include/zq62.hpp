/*
 * zq62.hpp
 *
 * The ring of the proof of correct decryption (src/verdec_bridge.cpp):
 * R_q = Z_q[X]/(X^4096 + 1), q = 4611686018326724609 < 2^62, which
 * ../verifiable-decryption-BGV computes in with NTL's ZZ_pE. The arithmetic is
 * that of include/zq.hpp on branch election (Barrett products, a negacyclic
 * NTT with Shoup twiddles), in a namespace of its own and with the degree
 * fixed, so that it does not depend on which ring zq.hpp is (branch threshold
 * has another q there).
 *
 * A poly is in the coefficient domain, coefficients in [0, q); an ntt is the
 * same element in NTT form. Products go through ntt.
 *
 * Randomness: SHAKE256 keyed with 32 bytes from getrandom(2), as zq.hpp's,
 * read as bytes or bits. Single-threaded.
 */
#ifndef ZQ62_HPP
#define ZQ62_HPP

#include <cstddef>
#include <cstdint>
#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <sys/random.h>

extern "C" {
#include "fips202.h"
}

namespace zq62 {

typedef unsigned __int128 u128;
typedef __int128 i128;

static constexpr uint64_t Q = 4611686018326724609ULL;	/* < 2^62, 2^25 | Q - 1 */
static constexpr size_t N = 4096;

/* a * b mod Q for a, b < Q, by Barrett reduction (zq.hpp). */
static inline uint64_t mulmod(uint64_t a, uint64_t b) {
	static const uint64_t MU = (uint64_t) ((((u128) 1) << 124) / Q);
	u128 x = (u128) a * b;
	uint64_t q1 = (uint64_t) (x >> 61);
	uint64_t q3 = (uint64_t) (((u128) q1 * MU) >> 63);
	uint64_t r = (uint64_t) x - q3 * Q;
	r -= (r >= Q) ? Q : 0;
	r -= (r >= Q) ? Q : 0;
	return r;
}

static inline uint64_t addmod(uint64_t a, uint64_t b) {
	uint64_t r = a + b;
	return r - ((r >= Q) ? Q : 0);
}

static inline uint64_t submod(uint64_t a, uint64_t b) {
	return (a >= b) ? a - b : a + Q - b;
}

static inline uint64_t powmod(uint64_t a, uint64_t e) {
	uint64_t r = 1;
	while (e) {
		if (e & 1) r = mulmod(r, a);
		a = mulmod(a, a);
		e >>= 1;
	}
	return r;
}

/* w * b mod Q for a fixed w < Q, with wp = floor(w * 2^64 / Q): Shoup. */
static inline uint64_t mulshoup(uint64_t w, uint64_t wp, uint64_t b) {
	uint64_t qh = (uint64_t) (((u128) wp * b) >> 64);
	uint64_t r = w * b - qh * Q;
	return r - ((r >= Q) ? Q : 0);
}

static inline uint64_t shoup_const(uint64_t w) {
	return (uint64_t) ((((u128) w) << 64) / Q);
}

/* The representative of v in (-q/2, q/2], as the NTL code centres
 * (v > q/2 with q/2 rounded down). */
static inline int64_t centred(uint64_t v) {
	return (v > Q / 2) ? (int64_t) (v - Q) : (int64_t) v;
}

/* x mod Q, for |x| < Q. */
static inline uint64_t from_signed(int64_t x) {
	return (x < 0) ? Q - (uint64_t) (-x) : (uint64_t) x;
}

/* Twiddle factors of the negacyclic NTT of degree N (zq.hpp). */
struct ntt_tables {
	uint64_t w[N], wp[N];		/* psi^brv(i), forward */
	uint64_t iw[N], iwp[N];		/* -psi^brv(i), inverse */
	uint64_t ninv, ninvp;
	ntt_tables() {
		uint64_t g = 2;
		while (powmod(g, (Q - 1) / 2) != Q - 1) g++;
		uint64_t psi = powmod(g, (Q - 1) / (2 * N));
		if (powmod(psi, N) != Q - 1) {
			throw std::runtime_error("zq62: no primitive 2N-th root of unity");
		}
		unsigned logn = 0;
		while ((1UL << logn) < N) logn++;
		for (size_t i = 0; i < N; i++) {
			size_t r = 0;
			for (unsigned b = 0; b < logn; b++) r |= ((i >> b) & 1) << (logn - 1 - b);
			w[i] = powmod(psi, r);
			wp[i] = shoup_const(w[i]);
			iw[i] = (Q - w[i]) % Q;
			iwp[i] = shoup_const(iw[i]);
		}
		ninv = powmod(N, Q - 2);
		ninvp = shoup_const(ninv);
	}
	static ntt_tables const &get() {
		static ntt_tables t;
		return t;
	}
};

static inline void ntt_forward(uint64_t *a) {
	auto const &T = ntt_tables::get();
	size_t k = 0;
	for (size_t len = N / 2; len >= 1; len >>= 1) {
		for (size_t start = 0; start < N; start += 2 * len) {
			k++;
			const uint64_t w = T.w[k], wp = T.wp[k];
			for (size_t j = start; j < start + len; j++) {
				uint64_t t = mulshoup(w, wp, a[j + len]);
				a[j + len] = submod(a[j], t);
				a[j] = addmod(a[j], t);
			}
		}
	}
}

static inline void ntt_inverse(uint64_t *a) {
	auto const &T = ntt_tables::get();
	size_t k = N;
	for (size_t len = 1; len < N; len <<= 1) {
		for (size_t start = 0; start < N; start += 2 * len) {
			k--;
			const uint64_t w = T.iw[k], wp = T.iwp[k];
			for (size_t j = start; j < start + len; j++) {
				uint64_t t = a[j];
				a[j] = addmod(t, a[j + len]);
				a[j + len] = mulshoup(w, wp, submod(t, a[j + len]));
			}
		}
	}
	for (size_t j = 0; j < N; j++) a[j] = mulshoup(T.ninv, T.ninvp, a[j]);
}

struct ntt;

/* An element of R_q in the coefficient domain. */
struct poly {
	alignas(32) uint64_t c[N];

	poly() { std::memset(c, 0, sizeof(c)); }
	/* The constant v mod Q. */
	static poly constant(uint64_t v) {
		poly r;
		r.c[0] = v % Q;
		return r;
	}

	poly &operator+=(poly const &o) {
		for (size_t i = 0; i < N; i++) c[i] = addmod(c[i], o.c[i]);
		return *this;
	}
	poly &operator-=(poly const &o) {
		for (size_t i = 0; i < N; i++) c[i] = submod(c[i], o.c[i]);
		return *this;
	}
	/* Times the constant v < Q. */
	poly &scale(uint64_t v) {
		const uint64_t vp = shoup_const(v);
		for (size_t i = 0; i < N; i++) c[i] = mulshoup(v, vp, c[i]);
		return *this;
	}
	friend poly operator+(poly a, poly const &b) { return a += b; }
	friend poly operator-(poly a, poly const &b) { return a -= b; }
	friend poly operator-(poly const &a) { return poly() - a; }
	friend bool operator==(poly const &a, poly const &b) {
		return std::memcmp(a.c, b.c, sizeof(a.c)) == 0;
	}
	friend bool operator!=(poly const &a, poly const &b) { return !(a == b); }
	bool is_zero() const {
		uint64_t o = 0;
		for (size_t i = 0; i < N; i++) o |= c[i];
		return o == 0;
	}
};

/* An element of R_q in NTT form. */
struct ntt {
	alignas(32) uint64_t c[N];

	ntt() { std::memset(c, 0, sizeof(c)); }
	explicit ntt(poly const &a) {
		std::memcpy(c, a.c, sizeof(c));
		ntt_forward(c);
	}
	poly to_poly() const {
		poly r;
		std::memcpy(r.c, c, sizeof(c));
		ntt_inverse(r.c);
		return r;
	}
	ntt &operator+=(ntt const &o) {
		for (size_t i = 0; i < N; i++) c[i] = addmod(c[i], o.c[i]);
		return *this;
	}
	/* this += a * b, slot by slot. */
	ntt &fma(ntt const &a, ntt const &b) {
		for (size_t i = 0; i < N; i++) c[i] = addmod(c[i], mulmod(a.c[i], b.c[i]));
		return *this;
	}
	friend ntt operator*(ntt a, ntt const &b) {
		for (size_t i = 0; i < N; i++) a.c[i] = mulmod(a.c[i], b.c[i]);
		return a;
	}
};

/* The ring product. */
static inline poly operator*(poly const &a, poly const &b) {
	return (ntt(a) * ntt(b)).to_poly();
}

static inline poly operator*(ntt const &a, poly const &b) {
	return (a * ntt(b)).to_poly();
}

/* a * b for a with few non-zero coefficients (a challenge): as many shifted
 * copies of b, negacyclically. Falls back to the NTT for a dense a. */
static inline poly sparse_mul(poly const &a, poly const &b) {
	size_t nz = 0;
	for (size_t i = 0; i < N; i++) nz += a.c[i] != 0;
	if (nz > 64) return a * b;
	poly r;
	for (size_t i = 0; i < N; i++) {
		const uint64_t ai = a.c[i];
		if (ai == 0) continue;
		/* r += ai X^i b: coefficient j of b goes to i + j, negated past N. */
		for (size_t j = 0; j < N; j++) {
			uint64_t t = (ai == 1) ? b.c[j] : (ai == Q - 1) ? submod(0, b.c[j])
				: mulmod(ai, b.c[j]);
			size_t d = i + j;
			if (d < N) r.c[d] = addmod(r.c[d], t);
			else r.c[d - N] = submod(r.c[d - N], t);
		}
	}
	return r;
}

/* The stream every sampler draws from: SHAKE256 keyed from the system, read
 * in blocks, as bytes or as bits. */
class prng {
	shake256incctx st;
	bool keyed = false;
	uint8_t buf[SHAKE256_RATE * 8];
	size_t pos = sizeof(buf);
	uint64_t word = 0;
	unsigned left = 0;		/* bits of word not yet used */

	void key() {
		uint8_t seed[32];
		size_t got = 0;
		while (got < sizeof(seed)) {
			ssize_t n = getrandom(seed + got, sizeof(seed) - got, 0);
			if (n > 0) got += (size_t) n;
		}
		shake256_inc_init(&st);
		shake256_inc_absorb(&st, seed, sizeof(seed));
		shake256_inc_finalize(&st);
		keyed = true;
	}
	void refill() {
		if (!keyed) key();
		shake256_inc_squeeze(buf, sizeof(buf), &st);
		pos = 0;
	}

public:
	prng() = default;
	prng(const prng &) = delete;
	prng &operator=(const prng &) = delete;

	void bytes(uint8_t *out, size_t len) {
		while (len > 0) {
			if (pos == sizeof(buf)) refill();
			size_t n = std::min(len, sizeof(buf) - pos);
			std::memcpy(out, buf + pos, n);
			pos += n; out += n; len -= n;
		}
	}
	uint64_t u64() {
		uint64_t v;
		if (pos + sizeof(v) > sizeof(buf)) refill();	/* sizeof(buf) % 8 == 0 */
		std::memcpy(&v, buf + pos, sizeof(v));
		pos += sizeof(v);
		return v;
	}
	/* n uniform bits, n <= 64. */
	uint64_t bits(unsigned n) {
		if (n == 0) return 0;
		if (n <= left) {
			uint64_t v = (n == 64) ? word : word & ((1ULL << n) - 1);
			word = (n == 64) ? 0 : word >> n;
			left -= n;
			return v;
		}
		uint64_t v = word;
		unsigned have = left;
		word = u64();
		left = 64;
		return v | (bits(n - have) << have);
	}
	unsigned bit() {
		if (left == 0) { word = u64(); left = 64; }
		unsigned b = (unsigned) (word & 1);
		word >>= 1;
		left--;
		return b;
	}
	/* Uniform in [0, n), 0 < n <= 2^63, by rejection. */
	uint64_t uniform(uint64_t n) {
		if (n <= 1) return 0;
		const unsigned len = 64 - __builtin_clzll(n - 1);
		for (;;) {
			uint64_t v = bits(len);
			if (v < n) return v;
		}
	}
	/* Uniform in [0, 1), with 53 bits. */
	double unit() {
		return (double) (u64() >> 11) * 0x1p-53;
	}
	static prng &get() {
		static prng p;
		return p;
	}
};

/* Uniform in [0, q), as zq.hpp's set_uniform. */
static inline poly uniform_poly() {
	poly r;
	size_t i = 0;
	while (i < N) {
		uint64_t v = prng::get().u64() & ((1ULL << 62) - 1);
		if (v < Q) r.c[i++] = v;
	}
	return r;
}

/* Every coefficient uniform in [-bound, bound], as NTL's
 * RandomBnd(2 bound + 1) - bound. */
static inline poly bounded_poly(uint64_t bound) {
	poly r;
	for (size_t i = 0; i < N; i++) {
		int64_t x = (int64_t) prng::get().uniform(2 * bound + 1) - (int64_t) bound;
		r.c[i] = from_signed(x);
	}
	return r;
}

}	/* namespace zq62 */

#endif
