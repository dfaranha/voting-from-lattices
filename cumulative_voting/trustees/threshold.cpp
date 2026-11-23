/*
 * threshold.cpp
 *
 * The trustees' threshold decryption of the tally (threshold.h): the dealer
 * and the combination of lattice-verifiable-mixnet's src/bgv.cpp
 * (bgv_keyshare, bgv_distdec_noise, bgv_comb), adapted to this tree's BGV,
 * which decrypts (c0, c1) as c1 - c0 s; the linear proof of decryption of its
 * src/voting.cpp (dlin_*), with the helpers it takes from src/shuffle.cpp
 * (lin_chal, rej_accum, rej_decide); and the exact bound proof of
 * pismall.cpp, ntru_voting_impl's PISMALL_DEC relation.
 *
 * Departures from lattice-verifiable-mixnet, all deliberate:
 *   - p is this election's plaintext modulus, 10000009, not 2;
 *   - E_j is uniform in the symmetric [-B_Drown, B_Drown], exactly, as the
 *     paper has it, where lattice-verifiable-mixnet draws it one-sided from
 *     [0, BOUND_D) with a slight bias; and its norm is proven exactly
 *     (PiSMALL), not by the relaxed Pi_BND, whose slack times p would need
 *     q ~ 2^102 (PLAN-THRESHOLD.md);
 *   - the dealer makes s_PARTIES the remainder, where bgv_keyshare makes s_1;
 *   - one ciphertext, the tally, so the linear proof's index is 0 and a
 *     trustee publishes one bound proof of one statement, padded to TAU = 2.
 */
#include <cstring>
#include <cmath>
#include <gmp.h>

/* First: threshold.h is self-contained; common.h defines PARTIES as a macro
 * (the election knob), which is why threshold.h names the count TRUSTEES. */
#include "threshold.h"
#include "common.h"
#include "serial.h"
#include "pismall.h"
#include "sample_z.h"
#include "blake3.h"

/* --- From lattice-verifiable-mixnet's src/shuffle.cpp ------------------- */

/* floor(log2(q)). A challenge is a uniform element of R_q and the ring is
 * fully split into N copies of Z_q, so what a false statement needs is a
 * challenge vanishing in one slot, which is 1 / q. q = 2^88 - 25 2^16 + 1,
 * lattice-verifiable-mixnet's own. */
static constexpr int Q_LOG2 = 87;
static_assert(((zq::u128) 1 << Q_LOG2) <= zq::MODULUS && zq::MODULUS < ((zq::u128) 1 << (Q_LOG2 + 1)),
		"Q_LOG2 is floor(log2(q))");

/* How many times each linear proof is run. Its final check reduces to
 * beta L = 0 for the residual L of the relation, so a prover whose committed
 * messages violate it passes exactly when beta vanishes in a slot where L does
 * not. beta is a sparse ternary difference, not uniform, and in a fully split
 * ring nothing proves such differences invertible -- see lattice-verifiable-
 * mixnet's SOUNDNESS.md section 7 -- so the 1 / q a slot is a heuristic. The
 * LIN_REPS challenges come from one hash of all LIN_REPS first messages, so
 * re-rolling any of them re-rolls all, and a forged relation has to survive
 * every one of them at once: (1 / q)^LIN_REPS, 2^-174 here. */
static constexpr int LIN_REPS = (LEVEL + Q_LOG2 - 1) / Q_LOG2;
static_assert(LIN_REPS > 1, "one linear proof cannot reach LEVEL on its own");
static_assert(LIN_REPS == 2, "two repetitions at q = 2^88 - 25 2^16 + 1");

/* The LIN_REPS challenges the hash commits to, from the stream keyed with it
 * and switched back to the secret one straight after. */
static void lin_chal(params::poly_q beta[LIN_REPS],
		const uint8_t hash[BLAKE3_OUT_LEN]) {
	nfl::fastrandombytes_seed(hash);
	for (int j = 0; j < LIN_REPS; j++) {
		bdlop_sample_chal(beta[j]);
	}
	nfl::fastrandombytes_reseed();
}

/* Accumulate <z, v> and ||v||^2 over one masked opening, centred. A proof has
 * several of them and they are folded into one pair: the rejection sampling
 * below is then Figure 2 run on the concatenation, which is the standard
 * procedure, pays the halfspace test once and leaks one bit. See
 * lattice-verifiable-mixnet's SOUNDNESS.md section 8.1.
 * zc holds the mask y in the coefficient domain on entry and the response
 * z = y + v there on return, the form it is published in. */
static void rej_accum(params::poly_q zc[WIDTH], params::poly_q v[WIDTH],
		long double &dot, long double &norm) {
	__int128 a[params::poly_q::degree], b[params::poly_q::degree];
	params::poly_q t;

	for (int i = 0; i < WIDTH; i++) {
		t = v[i];
		t.invntt_pow_invphi();
		zc[i] = zc[i] + t;
		util::centred(a, zc[i]);
		util::centred(b, t);
		util::dot_norm(dot, norm, a, b, params::poly_q::degree);
	}
}

/* Reject when <z, v> < 0, then accept with probability min(1, r) for
 * r = exp((-2<z, v> + ||v||^2) / 2 s2) / M. The first step is what SIGMA_C is
 * chosen for: inside the halfspace the ratio to dominate is at most
 * exp(||v||^2 / 2 s2), which is M. */
static int rej_decide(long double dot, long double norm, uint64_t s2) {
	double r, M;
	int64_t seed;
	mpf_t u;
	uint8_t buf[8];
	gmp_randstate_t state;
	int result;

	mpf_init(u);
	gmp_randinit_mt(state);
	if (getrandom(buf, sizeof(buf), 0) != sizeof(buf)) {
		fprintf(stderr, "ERROR: could not read entropy for rejection sampling\n");
		abort();
	}
	memcpy(&seed, buf, sizeof(buf));
	gmp_randseed_ui(state, seed);
	mpf_urandomb(u, state, mpf_get_default_prec());

	M = exp((double) norm / (2.0 * s2));
	result = dot < 0;
	r = (double) (-2.0L * dot + norm);
	r = r / (2.0 * s2);
	r = exp(r) / M;
	result |= mpf_get_d(u) > r;

	mpf_clear(u);
	gmp_randclear(state);
	return result;
}

/* How many times the prover retries rejection sampling before giving up; a
 * prover that gives up must not publish (see lattice-verifiable-mixnet). */
#define LIN_TRIES   256

/* --- From lattice-verifiable-mixnet's src/voting.cpp --------------------
 *
 * Trustee j has its key share s_j committed as S_j = [[s_j]] at key
 * generation. For the ciphertext (u, v) it publishes its partial decryption
 * t_j = s_j u + p E_j, a commitment Y_j = [[E_j]] to the drowning noise, and
 * the proof below that the openings of S_j and Y_j satisfy u s + p E = t_j.
 * Both messages sit in the first slot of their commitments, so only c1 and
 * c2[0] are involved.
 *
 * It is the linear proof of the proof of shuffle with two openings instead of
 * three, under the same SIGMA_C, the same rejection sampling over all the
 * openings at once, and LIN_REPS repetitions against challenges from one hash.
 */
static void dlin_hash(uint8_t h[BLAKE3_OUT_LEN], comkey_t & key, commit_t & X,
		commit_t & Y, const params::poly_q & u, const params::poly_q & t,
		params::poly_q w[LIN_REPS], params::poly_q _w[LIN_REPS],
		params::poly_q v[LIN_REPS], uint32_t trustee, uint32_t index) {
	/* (lattice-verifiable-mixnet's label is "lvm_voting/ddec/".) */
	static const char label[] = "cumulative_voting/ddec/";
	blake3_hasher hasher;

	blake3_hasher_init(&hasher);
	blake3_hasher_update(&hasher, (const uint8_t *)label, sizeof(label) - 1);
	blake3_hasher_update(&hasher, (const uint8_t *)&trustee, sizeof(trustee));
	blake3_hasher_update(&hasher, (const uint8_t *)&index, sizeof(index));
	for (int k = 0; k < WIDTH - HEIGHT; k++) {
		blake3_hasher_update(&hasher, (const uint8_t *)key.A1[0][k].data(),
				16 * DEGREE);
	}
	for (int k = 0; k < WIDTH; k++) {
		blake3_hasher_update(&hasher, (const uint8_t *)key.A2[0][k].data(),
				16 * DEGREE);
	}
	blake3_hasher_update(&hasher, (const uint8_t *)X.c1.data(), 16 * DEGREE);
	blake3_hasher_update(&hasher, (const uint8_t *)X.c2[0].data(), 16 * DEGREE);
	blake3_hasher_update(&hasher, (const uint8_t *)Y.c1.data(), 16 * DEGREE);
	blake3_hasher_update(&hasher, (const uint8_t *)Y.c2[0].data(), 16 * DEGREE);
	blake3_hasher_update(&hasher, (const uint8_t *)u.data(), 16 * DEGREE);
	blake3_hasher_update(&hasher, (const uint8_t *)t.data(), 16 * DEGREE);
	for (int j = 0; j < LIN_REPS; j++) {
		blake3_hasher_update(&hasher, (const uint8_t *)w[j].data(), 16 * DEGREE);
		blake3_hasher_update(&hasher, (const uint8_t *)_w[j].data(), 16 * DEGREE);
		blake3_hasher_update(&hasher, (const uint8_t *)v[j].data(), 16 * DEGREE);
	}
	blake3_hasher_finalize(&hasher, h, BLAKE3_OUT_LEN);
}

/* A1 z, the first row of a commitment equation, for a response z. */
static params::poly_q dlin_row0(comkey_t & key, params::poly_q z[WIDTH]) {
	params::poly_q a = z[0];

	for (int k = 0; k < WIDTH - HEIGHT; k++) {
		a = a + key.A1[0][k] * z[k + HEIGHT];
	}
	return a;
}

/* A2[0] z, the second row less the message. */
static params::poly_q dlin_row1(comkey_t & key, params::poly_q z[WIDTH]) {
	params::poly_q a = 0;

	for (int k = 0; k < WIDTH; k++) {
		a = a + key.A2[0][k] * z[k];
	}
	return a;
}

/* The responses of the last proof dlin_prove made, in the coefficient domain,
 * which is where they are published from. */
static params::poly_q dlin_zc[2][LIN_REPS][WIDTH];

/* Prove that the openings of X = [[s]] (randomness rs) and Y = [[E]]
 * (randomness re) satisfy u s + p E = t. The responses go to z and _z, the
 * hash the challenges come from to h. Returns 0 if rejection sampling did not
 * succeed within LIN_TRIES, in which case nothing may be published. */
static int dlin_prove(params::poly_q z[LIN_REPS][WIDTH],
		params::poly_q _z[LIN_REPS][WIDTH], uint8_t h[BLAKE3_OUT_LEN],
		commit_t & X, commit_t & Y, const params::poly_q & u,
		const params::poly_q & t, comkey_t & key,
		const vector < params::poly_q > &rs, const vector < params::poly_q > &re,
		uint32_t trustee, uint32_t index) {
	params::poly_q beta[LIN_REPS], w[LIN_REPS], _w[LIN_REPS], v[LIN_REPS];
	params::poly_q tmp[WIDTH], _tmp[WIDTH], p = PRIMEP;
	__int128 coeffs[params::poly_q::degree];
	long double dot, norm;
	int rej, tries = 0;

	p.ntt_pow_phi();
	do {
		for (int j = 0; j < LIN_REPS; j++) {
			for (int i = 0; i < WIDTH; i++) {
				for (size_t k = 0; k < params::poly_q::degree; k++) {
					coeffs[k] = sample_z(0.0, SIGMA_C);
				}
				util::set_signed(dlin_zc[0][j][i], coeffs);
				z[j][i] = dlin_zc[0][j][i];
				z[j][i].ntt_pow_phi();
				for (size_t k = 0; k < params::poly_q::degree; k++) {
					coeffs[k] = sample_z(0.0, SIGMA_C);
				}
				util::set_signed(dlin_zc[1][j][i], coeffs);
				_z[j][i] = dlin_zc[1][j][i];
				_z[j][i].ntt_pow_phi();
			}
			w[j] = dlin_row0(key, z[j]);
			_w[j] = dlin_row0(key, _z[j]);
			v[j] = u * dlin_row1(key, z[j]) + p * dlin_row1(key, _z[j]);
		}

		dlin_hash(h, key, X, Y, u, t, w, _w, v, trustee, index);
		lin_chal(beta, h);

		dot = 0;
		norm = 0;
		for (int j = 0; j < LIN_REPS; j++) {
			for (int i = 0; i < WIDTH; i++) {
				tmp[i] = beta[j] * rs[i];
				_tmp[i] = beta[j] * re[i];
				z[j][i] = z[j][i] + tmp[i];
				_z[j][i] = _z[j][i] + _tmp[i];
			}
			rej_accum(dlin_zc[0][j], tmp, dot, norm);
			rej_accum(dlin_zc[1][j], _tmp, dot, norm);
		}
		rej = rej_decide(dot, norm, SIGMA_C * SIGMA_C);
	} while (rej && ++tries < LIN_TRIES);

	return !rej;
}

/* The verifier's side; the responses' norms are checked where they are read
 * (verify_partial), as lattice-verifiable-mixnet's election does with
 * checked = 1. */
static int dlin_verify(params::poly_q z[LIN_REPS][WIDTH],
		params::poly_q _z[LIN_REPS][WIDTH], uint8_t h[BLAKE3_OUT_LEN],
		commit_t & X, commit_t & Y, const params::poly_q & u,
		const params::poly_q & t, comkey_t & key, uint32_t trustee,
		uint32_t index) {
	params::poly_q beta[LIN_REPS], w[LIN_REPS], _w[LIN_REPS], v[LIN_REPS];
	params::poly_q a, p = PRIMEP;
	uint8_t h2[BLAKE3_OUT_LEN];

	p.ntt_pow_phi();
	lin_chal(beta, h);
	for (int j = 0; j < LIN_REPS; j++) {
		/* The first messages, as the checks say they are. */
		w[j] = dlin_row0(key, z[j]) - beta[j] * X.c1;
		_w[j] = dlin_row0(key, _z[j]) - beta[j] * Y.c1;
		a = u * X.c2[0] + p * Y.c2[0] - t;
		v[j] = u * dlin_row1(key, z[j]) + p * dlin_row1(key, _z[j])
				- beta[j] * a;
	}
	dlin_hash(h2, key, X, Y, u, t, w, _w, v, trustee, index);
	return memcmp(h, h2, BLAKE3_OUT_LEN) == 0;
}

/* Commit to a single message m, in the coefficient domain, under fresh
 * randomness. */
static void commit_one(commit_t & c, vector < params::poly_q > &rc,
		const params::poly_q & m, comkey_t & key) {
	vector < params::poly_q > msg(1, m);

	rc.resize(WIDTH);
	bdlop_sample_rand(rc);
	bdlop_commit(c, msg, key, rc);
}

/* --- The protocol of threshold.h ----------------------------------------- */

namespace threshold {

struct key {
	comkey_t ck;
};

key *key_new() {
	key *k = new key;
	bdlop_keygen(k->ck);
	return k;
}

void key_free(key *ck) {
	delete ck;
}

void deal(secret sh[TRUSTEES], std::vector<uint8_t> S[TRUSTEES], const poly &sk,
		key &ck) {
	poly rest = sk;

	for (int j = 0; j < PARTIES - 1; j++) {
		sh[j].s = nfl::uniform();
		sh[j].s.ntt_pow_phi();
		rest = rest - sh[j].s;
	}
	sh[PARTIES - 1].s = rest;
	for (int j = 0; j < PARTIES; j++) {
		commit_t c;
		poly m = sh[j].s;
		serial::bits b;

		m.invntt_pow_invphi();
		commit_one(c, sh[j].r, m, ck.ck);
		serial::put_commit(b, c);
		S[j] = std::move(b.buf);
	}
}

/* S_j as read; false unless it is exactly one commitment. */
static bool read_commit(commit_t &c, const std::vector<uint8_t> &S) {
	serial::bits rd(S.data(), S.size());

	serial::get_commit(rd, c, 1);
	return rd.finish();
}

bool commitment_reads(const std::vector<uint8_t> &S) {
	commit_t c;
	return read_commit(c, S);
}

bool partial_decrypt(std::vector<uint8_t> &pub, part_sizes &sz, const secret &sj,
		int j, const poly &u, key &ck, cheat c) {
	static params::poly_q z[LIN_REPS][WIDTH], _z[LIN_REPS][WIDTH];
	uint8_t h[BLAKE3_OUT_LEN];
	params::poly_q E[1], e, t, p = PRIMEP;
	commit_t S, Y[1];
	vector < params::poly_q > ry[1];
	serial::bits b;
	size_t at;
	int ok;

	/* S_j again, from the share and its randomness: the statement. */
	{
		params::poly_q m = sj.s;
		m.invntt_pow_invphi();
		bdlop_commit(S, vector < params::poly_q > (1, m), ck.ck, sj.r);
	}

	/* E_j uniform in [-B_Drown, B_Drown]: set_bounded(b) draws from
	 * [-(b - 1), b - 1]. */
	E[0].set_bounded((uint64_t) sizes::B_DROWN + 1);
	if (c == cheat::noise_past_bound) {
		__int128 cf[params::poly_q::degree];
		util::centred(cf, E[0]);
		cf[0] = (__int128) sizes::B_DROWN + 1;
		util::set_signed(E[0], cf);
	}
	commit_one(Y[0], ry[0], E[0], ck.ck);
	e = E[0];
	e.ntt_pow_phi();
	p.ntt_pow_phi();
	t = sj.s * u + p * e;

	if (c == cheat::t_plus_one) {
		/* t + 1, with the proof made for it from the true witness. */
		params::poly_q one = 1;

		one.ntt_pow_phi();
		t = t + one;
	}
	ok = dlin_prove(z, _z, h, S, Y[0], u, t, ck.ck, sj.r, ry[0], j, 0);

	at = b.bytes();
	serial::put_uniform(b, t);
	sz.t = b.bytes() - at;
	at = b.bytes();
	serial::put_commit(b, Y[0]);
	sz.Y = b.bytes() - at;
	at = b.bytes();
	serial::put_bytes(b, h, BLAKE3_OUT_LEN);
	for (int k = 0; k < LIN_REPS; k++) {
		for (int l = 0; l < WIDTH; l++) {
			serial::put_gauss(b, dlin_zc[0][k][l], SIGMA_C);
			serial::put_gauss(b, dlin_zc[1][k][l], SIGMA_C);
		}
	}
	sz.lin = b.bytes() - at;
	at = b.bytes();
	pismall_dec_t *bp = pismall_dec_prove(ck.ck, Y, ry, E, 1);
	ok &= pismall_dec_write(bp, b);
	pismall_dec_free(bp);
	sz.bnd = b.bytes() - at;
	pub = std::move(b.buf);
	return ok;
}

verdict verify_partial(poly &t, const std::vector<uint8_t> &pub,
		const std::vector<uint8_t> &Sb, int j, const poly &u, key &ck) {
	static params::poly_q z[LIN_REPS][WIDTH], _z[LIN_REPS][WIDTH];
	uint8_t h[BLAKE3_OUT_LEN];
	commit_t S, Y[1];
	verdict out = { false, false, false };
	int norms_ok = 1;

	if (!read_commit(S, Sb)) {
		return out;
	}
	serial::bits rd(pub.data(), pub.size());
	serial::get_uniform(rd, t);
	serial::get_commit(rd, Y[0], 1);
	serial::get_bytes(rd, h, BLAKE3_OUT_LEN);
	for (int k = 0; k < LIN_REPS; k++) {
		for (int l = 0; l < WIDTH; l++) {
			serial::get_gauss(rd, z[k][l], SIGMA_C);
			serial::get_gauss(rd, _z[k][l], SIGMA_C);
			/* The norms where the responses are read, so that each is
			 * transformed once, to the NTT domain. */
			norms_ok &= bdlop_test_norm(z[k][l], 4 * SIGMA_C * SIGMA_C)
					&& bdlop_test_norm(_z[k][l], 4 * SIGMA_C * SIGMA_C);
			z[k][l].ntt_pow_phi();
			_z[k][l].ntt_pow_phi();
		}
	}
	pismall_dec_t *bp = pismall_dec_read(rd);
	out.read = !rd.bad && rd.finish();
	if (out.read) {
		out.lin = norms_ok && dlin_verify(z, _z, h, S, Y[0], u, t, ck.ck, j, 0);
		out.bnd = pismall_dec_verify(bp, ck.ck, Y, 1) == 1;
	}
	pismall_dec_free(bp);
	return out;
}

void combine(poly &m, const poly &v, const poly t[TRUSTEES]) {
	const __int128 P = PRIMEP;
	__int128 cf[params::poly_q::degree];

	m = v;
	for (int j = 0; j < PARTIES; j++) {
		m = m - t[j];
	}
	m.invntt_pow_invphi();
	util::centred(cf, m);
	for (size_t i = 0; i < params::poly_q::degree; i++) {
		__int128 r = cf[i] % P;
		m(0, i) = (zq::u128) (r < 0 ? r + P : r);
	}
}

void clear() {
	pismall_dec_clear();
}

}	/* namespace threshold */
