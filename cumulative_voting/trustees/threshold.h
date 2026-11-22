/*
 * threshold.h
 *
 * Threshold decryption of the homomorphic tally by PARTIES = 4 trustees, done
 * as lattice-verifiable-mixnet's election does it (src/voting.cpp and
 * src/bgv.cpp there), with the exact bound proof on the drowning noise of
 * ntru_voting_impl (PISMALL_DEC):
 *
 *   1. A dealer shares the BGV secret key s additively, s_1 .. s_3 uniform in
 *      R_q and s_4 = s - s_1 - s_2 - s_3, and each trustee's share is
 *      committed to and published as S_j = [[s_j]].
 *   2. For the tally (u, v) = (c0, c1), which decrypts as v - u s, trustee j
 *      publishes t_j = s_j u + p E_j, with E_j uniform in [-B_Drown, B_Drown],
 *      a commitment Y_j = [[E_j]], a linear proof that the openings of S_j and
 *      Y_j satisfy u s + p E = t_j, and an exact proof that
 *      ||E_j||_inf <= B_Drown.
 *   3. Anyone checks every trustee's proofs and computes
 *      m = (v - sum_j t_j) centred mod q, reduced mod p.
 *
 * Everything a trustee publishes is bytes, and is verified as read from them.
 *
 * This is the only header of the trustees' half (trustees/) that the voters'
 * half includes, so it names nothing outside namespace threshold.
 */
#ifndef THRESHOLD_H
#define THRESHOLD_H

#include <cstddef>
#include <cstdint>
#include <vector>

#include "zq.hpp"
#include "sizes.hpp"

namespace threshold {

typedef zq::poly<4096> poly;
static constexpr int TRUSTEES = sizes::PARTIES_;

/* The trustees' commitment key (lattice-verifiable-mixnet's BDLOP key), which
 * is public. */
struct key;
key *key_new();
void key_free(key *ck);

/* What trustee j keeps from key generation: its share s_j, in the NTT domain,
 * and the randomness of S_j. */
struct secret {
	poly s;
	std::vector<poly> r;
};

/* The dealer: the shares of sk (in the NTT domain, as BGV keeps it) and each
 * S_j as published bytes. */
void deal(secret sh[TRUSTEES], std::vector<uint8_t> S[TRUSTEES], const poly &sk,
		key &ck);

/* Whether S reads back as one commitment, and nothing more. */
bool commitment_reads(const std::vector<uint8_t> &S);

/* What a trustee can do wrong, for the tests: publish t_j + 1 with a proof
 * made from the true witness; or draw E_j with one coefficient at
 * B_Drown + 1, with t_j and Y_j consistent with it, so that only the bound
 * proof can fail. */
enum class cheat { none, t_plus_one, noise_past_bound };

/* The bytes of each part of a publication. */
struct part_sizes {
	size_t t, Y, lin, bnd;
};

/* Trustee j's partial decryption of a ciphertext whose first component is u
 * (NTT domain), with its proofs, as published bytes in pub. Returns false if
 * the prover gave up (the linear proof's rejection sampling did not succeed
 * within its budget), in which case pub is not to be published. */
bool partial_decrypt(std::vector<uint8_t> &pub, part_sizes &sz, const secret &sj,
		int j, const poly &u, key &ck, cheat c = cheat::none);

/* Anyone: read trustee j's publication against its S_j (bytes) and u. On
 * success t holds t_j, NTT domain. */
struct verdict {
	bool read, lin, bnd;
	bool ok() const { return read && lin && bnd; }
};
verdict verify_partial(poly &t, const std::vector<uint8_t> &pub,
		const std::vector<uint8_t> &S, int j, const poly &u, key &ck);

/* m = (v - sum_j t_j) centred mod q, reduced mod p into [0, p), in the
 * coefficient domain; v and the t_j in the NTT domain. */
void combine(poly &m, const poly &v, const poly t[TRUSTEES]);

/* Release the setup the bound proofs share. */
void clear();

}	/* namespace threshold */

#endif
