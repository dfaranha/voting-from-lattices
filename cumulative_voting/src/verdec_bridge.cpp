/*
 * verdec_bridge.cpp
 *
 * The proof of correct decryption of ../verifiable-decryption-BGV, for one
 * ciphertext (tau = 1, its homomorphic-tallying parameters), reimplemented on
 * include/zq62.hpp instead of NTL. It is the same proof, step for step:
 * the same commitment, the same linear proof and amortized proof of
 * shortness, the same Fiat-Shamir transcripts (SHAKE256 of the same labels
 * and the same coefficients, so the same challenges) and the same encoding,
 * so a proof made by that code verifies here and one made here verifies
 * there (make oracle checks both, against that code).
 *
 * Where it differs:
 *   - The masks are sampled from the discrete Gaussian, exactly
 *     (include/dgauss.hpp), where that code rounded std::normal_distribution,
 *     seeded from std::random_device; the ternary openings, the commitment
 *     key and the rejection-sampling coins come from zq62::prng (SHAKE256
 *     keyed from getrandom), where it used NTL's RandomBnd, random_ZZ_pE and
 *     rand(). The rejection-sampling probabilities are as there, in double.
 *   - Norms and inner products are computed exactly, over the integers, then
 *     converted to double for the same comparisons. That code converted each
 *     coefficient to double before centring it, which rounds a negative one
 *     by up to 2^9.
 */
#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>
#include "zq62.hpp"
#include "dgauss.hpp"
#include "verdec_bridge.h"

namespace verdec {

using zq62::poly;
using zq62::ntt;
using zq62::i128;

namespace {

/* parameters.h of ../verifiable-decryption-BGV, homomorphic tallying. */
const size_t N = zq62::N;
const uint64_t q = zq62::Q;
const uint64_t p = 10000009;
const long tau = 1;
const long lambda = 128;
const uint64_t B = 1;
const double MLinInv = 1 / std::sqrt(3.0);
const double MAInv = 1 / 3.0;
const uint64_t Sigma_A = 636904594;
const double Bound_A = 73;
const double TwoSigmaA2 = 2.0 * (double) Sigma_A * (double) Sigma_A;
const uint64_t Sigma_C = 43238;
const double Bound_C = 44.8;
const double TwoSigmaC2 = 2.0 * (double) Sigma_C * (double) Sigma_C;
const long COLS = lambda + 2;

static_assert(tau == 1, "the tally is one ciphertext");
static_assert(N == 4096, "12-bit positions in the encoding");

/* An element with its NTT form, for the keys. */
struct keyed {
	poly e;
	ntt f;
	void set(const poly &x) { e = x; f = ntt(x); }
};

/* ComKey: B1 = (1, b11, b12), B2 = (0, 1, b22). */
struct com_key {
	keyed b11, b12, b22;
};

/* Commitment: com = (r0 + b11 r1 + b12 r2, r1 + b22 r2 + msg), with the
 * opening (r, msg). */
struct commitment {
	poly com[2];
	poly r[3];
	poly msg;
};

struct lin_proof {
	poly t1, t2, u, c;
	poly z1[3], z2[3];
};

/* W (2 x COLS), C (tau x COLS, entries 0 or 1) and Z (4 x COLS), by row. */
struct short_proof {
	std::vector<poly> W, Z;
	std::vector<uint8_t> C;
	short_proof() : W(2 * COLS), Z(4 * COLS), C(COLS, 0) {}
};

zq62::prng &rng() { return zq62::prng::get(); }

uint64_t pinv() {
	static const uint64_t v = zq62::powmod(p, q - 2);
	return v;
}

/* x / p in R_q. */
poly div_p(poly x) { return x.scale(pinv()); }

poly gaussian(uint64_t sigma) {
	poly r;
	for (size_t i = 0; i < N; i++) {
		r.c[i] = zq62::from_signed(dgauss::sample(rng(), sigma));
	}
	return r;
}

/* sum of squares of the centred coefficients, exactly */
i128 square_norm(const poly &a) {
	i128 s = 0;
	for (size_t i = 0; i < N; i++) {
		int64_t x = zq62::centred(a.c[i]);
		s += (i128) x * x;
	}
	return s;
}

i128 inner(const poly &a, const poly &b) {
	i128 s = 0;
	for (size_t i = 0; i < N; i++) {
		s += (i128) zq62::centred(a.c[i]) * zq62::centred(b.c[i]);
	}
	return s;
}

/* helper.cpp's CheckNorm, for one entry: log2 of its square norm at most
 * bound. */
bool norm_ok(const poly &a, double bound) {
	return !(std::log2((double) square_norm(a)) > bound);
}

/* ---------------------------------------------------------------------------
 * Fiat-Shamir, as fiatshamir.cpp: a ring element is absorbed as its N
 * coefficients in [0, q), 8 bytes each, little-endian. */

static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "coefficients absorbed as stored");

class transcript {
	shake256incctx st;
	bool squeezing = false;
public:
	explicit transcript(const char *label) {
		shake256_inc_init(&st);
		shake256_inc_absorb(&st, (const uint8_t *) label, std::strlen(label) + 1);
	}
	~transcript() { shake256_inc_ctx_release(&st); }
	transcript(const transcript &) = delete;
	transcript &operator=(const transcript &) = delete;
	void absorb(const poly &x) {
		shake256_inc_absorb(&st, (const uint8_t *) x.c, sizeof(x.c));
	}
	void squeeze(uint8_t *out, size_t len) {
		if (!squeezing) { shake256_inc_finalize(&st); squeezing = true; }
		shake256_inc_squeeze(out, len, &st);
	}
};

/* c with exactly 36 coefficients +-1 at distinct positions. */
poly linear_challenge(transcript &t) {
	poly c;
	std::vector<bool> used(N, false);
	int set = 0;
	uint8_t buf[3];
	while (set < 36) {
		t.squeeze(buf, sizeof(buf));
		size_t pos = (buf[0] | ((size_t) buf[1] << 8)) & (N - 1);
		if (used[pos]) continue;
		used[pos] = true;
		set++;
		c.c[pos] = (buf[2] & 1) ? 1 : q - 1;
	}
	return c;
}

/* ---------------------------------------------------------------------------
 * The decryptor's state. */

poly sk_s;
com_key ck;
commitment key_com;

/* The rows of A = (B1, 0; B2, 1), as the transcripts absorb them. */
void absorb_B1(transcript &t) {
	t.absorb(poly::constant(1)); t.absorb(ck.b11.e); t.absorb(ck.b12.e);
}
void absorb_B2(transcript &t) {
	t.absorb(poly()); t.absorb(poly::constant(1)); t.absorb(ck.b22.e);
}

/* (b11 x1 + b12 x2, b22 x2) with x1, x2 in NTT form once. */
void key_products(const poly &x1, const poly &x2, poly *b1x, poly *b22x2) {
	ntt f1(x1), f2(x2);
	ntt s = ck.b11.f * f1;
	s.fma(ck.b12.f, f2);
	*b1x = s.to_poly();
	*b22x2 = (ck.b22.f * f2).to_poly();
}

commitment commit(const poly &m) {
	commitment c;
	for (int j = 0; j < 3; j++) c.r[j] = zq62::bounded_poly(B);
	c.msg = m;
	poly b1r, b22r2;
	key_products(c.r[1], c.r[2], &b1r, &b22r2);
	c.com[0] = c.r[0] + b1r;
	c.com[1] = c.r[1] + b22r2 + m;
	return c;
}

/* ---------------------------------------------------------------------------
 * The linear proof (linearityproof.cpp), for X1 the key commitment, X2 the
 * noise commitment, alpha = -u/p and beta = (v - m)/p. */

poly linear_challenge_for(const poly X1[2], const poly X2[2], const poly &alpha,
		const poly &beta, const poly &t1, const poly &t2, const poly &u) {
	transcript t("verifiable-decryption-BGV linear relation");
	absorb_B1(t); absorb_B2(t);
	t.absorb(X1[0]); t.absorb(X1[1]); t.absorb(X2[0]); t.absorb(X2[1]);
	t.absorb(alpha); t.absorb(beta); t.absorb(t1); t.absorb(t2); t.absorb(u);
	return linear_challenge(t);
}

/* RejectionSamplingLinearity */
bool rs_linearity(const poly z[3], const poly cr[3]) {
	double u = rng().unit();
	i128 ip = 0, norm = 0;
	for (int i = 0; i < 3; i++) {
		norm += square_norm(cr[i]);
		ip += inner(z[i], cr[i]);
	}
	return u < MLinInv * std::exp((-2 * (double) ip + (double) norm) / TwoSigmaC2);
}

/* t = y0 + b11 y1 + b12 y2 and the part b22 of a = y1 + b22 y2. */
void lin_first(const poly y[3], poly *t, poly *a) {
	poly b1y, b22y2;
	key_products(y[1], y[2], &b1y, &b22y2);
	*t = y[0] + b1y;
	*a = y[1] + b22y2;
}

void prove_linear(lin_proof &pr, const commitment &X1, const commitment &X2,
		const poly &alpha, const poly &beta) {
	const ntt alpha_f(alpha);
	for (;;) {
		poly y1[3], y2[3], a1, a2, cr1[3], cr2[3];
		for (int j = 0; j < 3; j++) y1[j] = gaussian(Sigma_C);
		for (int j = 0; j < 3; j++) y2[j] = gaussian(Sigma_C);
		lin_first(y1, &pr.t1, &a1);
		lin_first(y2, &pr.t2, &a2);
		pr.u = (alpha_f * a1) - a2;
		pr.c = linear_challenge_for(X1.com, X2.com, alpha, beta, pr.t1, pr.t2, pr.u);
		for (int j = 0; j < 3; j++) {
			cr1[j] = zq62::sparse_mul(pr.c, X1.r[j]);
			cr2[j] = zq62::sparse_mul(pr.c, X2.r[j]);
			pr.z1[j] = y1[j] + cr1[j];
			pr.z2[j] = y2[j] + cr2[j];
		}
		bool ok1 = rs_linearity(pr.z1, cr1);
		bool ok2 = rs_linearity(pr.z2, cr2);
		if (ok1 && ok2) return;
	}
}

bool verify_linear(const lin_proof &pr, const poly X1[2], const poly X2[2],
		const poly &alpha, const poly &beta) {
	bool b = true;
	poly c = linear_challenge_for(X1, X2, alpha, beta, pr.t1, pr.t2, pr.u);
	if (c != pr.c) b = false;
	for (int j = 0; j < 3; j++) {
		if (!norm_ok(pr.z1[j], Bound_C) || !norm_ok(pr.z2[j], Bound_C)) b = false;
	}
	poly t1, t2, a1, a2;
	lin_first(pr.z1, &t1, &a1);
	lin_first(pr.z2, &t2, &a2);
	if (t1 != pr.t1 + zq62::sparse_mul(pr.c, X1[0])) b = false;
	if (t2 != pr.t2 + zq62::sparse_mul(pr.c, X2[0])) b = false;
	poly lhs = (ntt(alpha) * a1) - a2;
	poly rhs = zq62::sparse_mul(pr.c, (alpha * X1[1]) + beta - X2[1]) + pr.u;
	if (lhs != rhs) b = false;
	return b;
}

/* ---------------------------------------------------------------------------
 * The amortized proof of shortness (shortnessproof.cpp): A S = T with
 * A = (1 b11 b12 0; 0 1 b22 1), S = (r0 r1 r2 msg)^T the noise's opening and
 * T its commitment. */

/* The columns of W = A Y, for Y given by rows of COLS. */
void times_A(std::vector<poly> &W, const std::vector<poly> &Y) {
	for (long j = 0; j < COLS; j++) {
		poly b1y, b22y2;
		key_products(Y[1 * COLS + j], Y[2 * COLS + j], &b1y, &b22y2);
		W[0 * COLS + j] = Y[0 * COLS + j] + b1y;
		W[1 * COLS + j] = Y[1 * COLS + j] + b22y2 + Y[3 * COLS + j];
	}
}

/* The challenge from A, T and W; the matrices absorbed row by row. */
std::vector<uint8_t> shortness_challenge(const poly T[2], const std::vector<poly> &W) {
	transcript t("verifiable-decryption-BGV shortness");
	absorb_B1(t); t.absorb(poly());
	absorb_B2(t); t.absorb(poly::constant(1));
	t.absorb(T[0]); t.absorb(T[1]);
	for (const poly &w : W) t.absorb(w);
	std::vector<uint8_t> C(COLS);
	uint8_t byte = 0;
	int left = 0;
	for (long j = 0; j < COLS; j++) {
		if (left == 0) { t.squeeze(&byte, 1); left = 8; }
		C[j] = byte & 1;
		byte >>= 1;
		left--;
	}
	return C;
}

/* The rows of S C, with S the opening of X. */
std::vector<poly> times_C(const commitment &X, const std::vector<uint8_t> &C) {
	std::vector<poly> SC(4 * COLS);
	const poly *S[4] = {&X.r[0], &X.r[1], &X.r[2], &X.msg};
	for (int i = 0; i < 4; i++)
		for (long j = 0; j < COLS; j++)
			if (C[j]) SC[i * COLS + j] = *S[i];
	return SC;
}

/* RejectionSamplingShortness */
bool rs_shortness(const std::vector<poly> &Z, const std::vector<poly> &SC) {
	i128 maxnorm = 0, ip = 0;
	for (long j = 0; j < COLS; j++) {
		i128 norm = 0;
		for (int i = 0; i < 4; i++) norm += square_norm(SC[i * COLS + j]);
		if (norm > maxnorm) maxnorm = norm;
	}
	for (int i = 0; i < 4; i++)
		for (long j = 0; j < COLS; j++) ip += inner(Z[i * COLS + j], SC[i * COLS + j]);
	double u = rng().unit();
	return u < MAInv * std::exp((-2 * (double) ip + (double) maxnorm) / TwoSigmaA2);
}

/* Z = S C + Y, W = A Y, C from the transcript; long_noise adds 2^37 to the
 * constant coefficient of Y's first entry in the noise's row and skips the
 * rejection (verify_forged's NOISE_ROW). */
void prove_shortness(short_proof &sp, const commitment &X, bool long_noise) {
	std::vector<poly> Y(4 * COLS);
	for (;;) {
		for (poly &y : Y) y = gaussian(Sigma_A);
		if (long_noise) {
			Y[3 * COLS].c[0] = zq62::addmod(Y[3 * COLS].c[0], 1ULL << 37);
		}
		times_A(sp.W, Y);
		sp.C = shortness_challenge(X.com, sp.W);
		std::vector<poly> SC = times_C(X, sp.C);
		for (size_t i = 0; i < Y.size(); i++) sp.Z[i] = SC[i] + Y[i];
		if (long_noise || rs_shortness(sp.Z, SC)) return;
	}
}

/* A Z == T C + W */
bool shortness_equations(const short_proof &sp, const poly T[2]) {
	std::vector<poly> AZ(2 * COLS);
	times_A(AZ, sp.Z);
	for (int i = 0; i < 2; i++)
		for (long j = 0; j < COLS; j++) {
			poly rhs = sp.W[i * COLS + j];
			if (sp.C[j]) rhs += T[i];
			if (AZ[i * COLS + j] != rhs) return false;
		}
	return true;
}

bool verify_shortness(const short_proof &sp, const poly T[2]) {
	bool b = true;
	if (shortness_challenge(T, sp.W) != sp.C) b = false;
	if (!shortness_equations(sp, T)) b = false;
	for (const poly &z : sp.Z)
		if (!norm_ok(z, Bound_A)) b = false;
	return b;
}

poly from_array(const uint64_t c[]) {
	poly r;
	for (size_t i = 0; i < N; i++) r.c[i] = c[i] % q;
	return r;
}

/* alpha = -u/p and beta = (v - m)/p, as ProveLinearRelations passes them. */
void alpha_beta(const uint64_t u[], const uint64_t v[], const uint64_t m[],
		poly *alpha, poly *beta) {
	*alpha = div_p(-from_array(u));
	*beta = div_p(from_array(v) - from_array(m));
}

}	/* namespace */

struct proof {
	commitment noise;	/* the prover's copy keeps the opening */
	lin_proof lin;
	short_proof sp;
};

size_t degree() {
	return N;
}

void setup(const uint64_t a[], const uint64_t b[], const uint64_t s[]) {
	(void) a; (void) b;	/* the statement is (u, v, m) and the commitment to s */
	sk_s = from_array(s);
	ck.b11.set(zq62::uniform_poly());
	ck.b12.set(zq62::uniform_poly());
	ck.b22.set(zq62::uniform_poly());
	key_com = commit(sk_s);
}

proof *prove(const uint64_t u[], const uint64_t v[], const uint64_t m[]) {
	proof *pi = new proof;
	const poly U = from_array(u);
	/* ExtractNoise: d = (v - s u - m) / p */
	poly d = div_p(from_array(v) - (sk_s * U) - from_array(m));
	pi->noise = commit(d);
	prove_shortness(pi->sp, pi->noise, false);
	poly alpha, beta;
	alpha_beta(u, v, m, &alpha, &beta);
	prove_linear(pi->lin, key_com, pi->noise, alpha, beta);
	return pi;
}

/* Reads only the commitments' com: the statement of the proof of shortness
 * is rebuilt from the commitment key and the noise commitment. */
bool verify(const proof *pi, const uint64_t u[], const uint64_t v[],
		const uint64_t m[]) {
	poly alpha, beta;
	alpha_beta(u, v, m, &alpha, &beta);
	bool bShort = verify_shortness(pi->sp, pi->noise.com);
	bool bLin = verify_linear(pi->lin, key_com.com, pi->noise.com, alpha, beta);
	return bShort && bLin;
}

void release(proof *pi) {
	delete pi;
}

bool verify_forged(part which, const proof *pi, const uint64_t u[],
		const uint64_t v[], const uint64_t m[], bool *equations_hold) {
	proof forged = *pi;
	if (which == SHORTNESS) {
		/* A Z = T C + W with C = 0 and W = A Z: true for any T. */
		std::fill(forged.sp.C.begin(), forged.sp.C.end(), 0);
		times_A(forged.sp.W, forged.sp.Z);
		*equations_hold = shortness_equations(forged.sp, forged.noise.com);
	} else if (which == NOISE_ROW) {
		/* the honest proof, without rejection sampling, Y[3] made long */
		prove_shortness(forged.sp, pi->noise, true);
		*equations_hold = shortness_equations(forged.sp, forged.noise.com) &&
			shortness_challenge(forged.noise.com, forged.sp.W) == forged.sp.C;
	} else {
		/* With c = 0 the three equations are t1 = B1 z1, t2 = B1 z2 and
		 * u = alpha (z1[1] + B2[2] z1[2]) - (z2[1] + B2[2] z2[2]). */
		lin_proof &lp = forged.lin;
		poly alpha, beta, a1, a2;
		alpha_beta(u, v, m, &alpha, &beta);
		lp.c = poly();
		lin_first(lp.z1, &lp.t1, &a1);
		lin_first(lp.z2, &lp.t2, &a2);
		lp.u = (alpha * a1) - a2;
		*equations_hold = true;	/* by construction, given c = 0 */
	}
	return verify(&forged, u, v, m);
}

/* ---------------------------------------------------------------------------
 * The proof as bytes, exactly as the NTL bridge wrote it. */

namespace {

const int Q_BITS = 62;			/* q < 2^62 */
const int RICE_CAP = 24;		/* unary runs past this escape to 64 bits */

struct bits_t {
	std::vector<uint8_t> *out;	/* writing */
	const uint8_t *in;			/* reading */
	size_t len, at;
	bool bad;
	/* n <= 64 bits of v, least significant first, a byte at a time */
	void put(uint64_t v, int n) {
		while (n > 0) {
			if (at % 8 == 0) out->push_back(0);
			int off = at % 8, take = std::min(8 - off, n);
			(*out)[at / 8] |= (uint8_t) ((v & ((1u << take) - 1)) << off);
			v >>= take; n -= take; at += take;
		}
	}
	uint64_t get(int n) {
		uint64_t v = 0;
		if ((at + n + 7) / 8 > len) { bad = true; return 0; }
		for (int got = 0; got < n; ) {
			int off = at % 8, take = std::min(8 - off, n - got);
			v |= (uint64_t) ((in[at / 8] >> off) & ((1u << take) - 1)) << got;
			got += take; at += take;
		}
		return v;
	}
};

void put_uniform(bits_t &w, const poly &a) {
	for (size_t i = 0; i < N; i++) w.put(a.c[i], Q_BITS);
}

void get_uniform(bits_t &r, poly &a) {
	for (size_t i = 0; i < N; i++) {
		uint64_t v = r.get(Q_BITS);
		if (v >= q) { r.bad = true; v = 0; }
		a.c[i] = v;
	}
}

/* Rice parameter for a discrete Gaussian of width sigma: the mean of the
 * zigzagged value is about 1.6 sigma. */
int rice_k(double sigma) {
	int k = 0;
	while ((1.5957691 * sigma) / 2 >= (double) (1ULL << k)) k++;
	return k;
}

void put_gauss(bits_t &w, const poly &a, int k) {
	for (size_t i = 0; i < N; i++) {
		int64_t x = zq62::centred(a.c[i]);
		uint64_t u = ((uint64_t) x << 1) ^ (uint64_t) (x >> 63);
		uint64_t hi = u >> k;
		if (hi >= (uint64_t) RICE_CAP) {
			w.put((1ULL << RICE_CAP) - 1, RICE_CAP);
			w.put(u, 64);
			continue;
		}
		w.put((1ULL << hi) - 1, (int) hi);
		w.put(0, 1);
		w.put(u & ((1ULL << k) - 1), k);
	}
}

void get_gauss(bits_t &r, poly &a, int k) {
	for (size_t i = 0; i < N; i++) {
		int hi = 0;
		uint64_t u;
		while (hi < RICE_CAP && r.get(1) == 1) hi++;
		if (hi == RICE_CAP) {
			u = r.get(64);
			if ((u >> k) < (uint64_t) RICE_CAP) r.bad = true;	/* needless escape */
		} else {
			u = ((uint64_t) hi << k) | r.get(k);
		}
		int64_t x = (int64_t) (u >> 1) ^ -(int64_t) (u & 1);
		if (x > (int64_t) (q / 2) || x < -(int64_t) (q / 2)) { r.bad = true; x = 0; }
		a.c[i] = zq62::from_signed(x);
	}
}

bool put_chall(bits_t &w, const poly &c) {
	int set = 0;
	for (size_t i = 0; i < N; i++) {
		uint64_t v = c.c[i];
		if (v == 0) continue;
		if (v != 1 && v != q - 1) return false;
		w.put((uint64_t) i, 12);
		w.put(v == 1 ? 1 : 0, 1);
		set++;
	}
	return set == 36;
}

void get_chall(bits_t &r, poly &c) {
	c = poly();
	long last = -1;
	for (int j = 0; j < 36; j++) {
		long pos = (long) r.get(12);
		bool plus = r.get(1) != 0;
		if (pos <= last) { r.bad = true; continue; }
		last = pos;
		c.c[pos] = plus ? 1 : q - 1;
	}
}

}

std::vector<uint8_t> encode(const proof *pi) {
	std::vector<uint8_t> out;
	bits_t w{&out, nullptr, 0, 0, false};
	const int kc = rice_k((double) Sigma_C), ka = rice_k((double) Sigma_A);
	bool ok = true;

	put_uniform(w, pi->noise.com[0]);
	put_uniform(w, pi->noise.com[1]);
	const lin_proof &lp = pi->lin;
	put_uniform(w, lp.t1);
	put_uniform(w, lp.t2);
	put_uniform(w, lp.u);
	ok &= put_chall(w, lp.c);
	for (int j = 0; j < 3; j++) put_gauss(w, lp.z1[j], kc);
	for (int j = 0; j < 3; j++) put_gauss(w, lp.z2[j], kc);
	const short_proof &sp = pi->sp;
	for (const poly &x : sp.W) put_uniform(w, x);
	for (uint8_t b : sp.C) {
		ok &= b <= 1;
		w.put(b, 1);
	}
	for (const poly &x : sp.Z) put_gauss(w, x, ka);
	if (!ok) out.clear();
	return out;
}

proof *decode(const uint8_t *buf, size_t len) {
	bits_t r{nullptr, buf, len, 0, false};
	const int kc = rice_k((double) Sigma_C), ka = rice_k((double) Sigma_A);
	proof *pi = new proof;

	get_uniform(r, pi->noise.com[0]);
	get_uniform(r, pi->noise.com[1]);
	lin_proof &lp = pi->lin;
	get_uniform(r, lp.t1);
	get_uniform(r, lp.t2);
	get_uniform(r, lp.u);
	get_chall(r, lp.c);
	for (int j = 0; j < 3; j++) get_gauss(r, lp.z1[j], kc);
	for (int j = 0; j < 3; j++) get_gauss(r, lp.z2[j], kc);
	short_proof &sp = pi->sp;
	for (poly &x : sp.W) get_uniform(r, x);
	for (uint8_t &b : sp.C) b = (uint8_t) r.get(1);
	for (poly &x : sp.Z) get_gauss(r, x, ka);
	if (!r.bad && ((r.at + 7) / 8 != len ||
			(r.at % 8 != 0 && (buf[r.at / 8] >> (r.at % 8)) != 0))) r.bad = true;
	if (r.bad) {
		delete pi;
		return nullptr;
	}
	return pi;
}

/* For the tests (test/verdec_keys.h): the public keys, B1[1], B1[2], B2[2]
 * and the key commitment's com, as 5 N coefficients; and setting them, for a
 * verifier of another prover's proofs. */
namespace testing {

void public_keys(uint64_t out[]) {
	const poly *k[5] = {&ck.b11.e, &ck.b12.e, &ck.b22.e, &key_com.com[0], &key_com.com[1]};
	for (int i = 0; i < 5; i++) std::memcpy(out + i * N, k[i]->c, N * sizeof(uint64_t));
}

void use_public_keys(const uint64_t in[]) {
	ck.b11.set(from_array(in));
	ck.b12.set(from_array(in + N));
	ck.b22.set(from_array(in + 2 * N));
	key_com = commitment();
	key_com.com[0] = from_array(in + 3 * N);
	key_com.com[1] = from_array(in + 4 * N);
}

}

}
