/*
 * election.cpp
 *
 * A cumulative-voting election with homomorphic tallying, end to end: NV
 * voters each spread LS votes over NC candidates, at most LC to one; each
 * encrypts the ballot with BGV and proves it valid (vericrypt); the board
 * checks every proof; the accepted ciphertexts are added; four trustees,
 * holding additive shares of the secret key committed at key generation, each
 * publish a partial decryption of the sum with drowning noise, a linear proof
 * that it is consistent with their committed share and noise, and an exact
 * proof that the noise is bounded (trustees/threshold.h, as
 * lattice-verifiable-mixnet and ntru_voting_impl do it); and anyone checks
 * every trustee's proofs, from their bytes, and combines the partial
 * decryptions into the tally. Each ballot proof is bound to the election and the voter. It also
 * checks that invalid ballots (over the budget, over LC to a candidate, or with
 * a vote past the last candidate), a ballot changed after its proof, a ballot
 * proof moved to another voter or election, a second ballot from one voter, a
 * trustee's wrong partial decryption, a trustee's noise past its bound, and a
 * trustee's proofs moved to another trustee or ciphertext are all rejected. Exits non-zero if
 * any check fails.
 *
 * Build and run with make election && ./election; the sizes are params.hpp's
 * NV, NC, LC and LS, which make CONFIG="-DNV=... " overrides.
 */
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

/* vericrypt.hpp and the headers it includes name std:: types unqualified,
 * as main.cpp does. */
using namespace std;

/* The trustees' half, first: params.hpp, which vericrypt.hpp includes,
 * defines k as a macro. */
#include "threshold.h"
#include "vericrypt.hpp"

static_assert(threshold::TRUSTEES == 4, "four trustees");

static_assert(LS < NC * LC, "a valid ballot, and one vote over the budget, must exist");
static_assert(NC <= P::degree, "one coefficient per candidate");

/* ---------------------------------------------------------------------------
 * Reporting
 */
static int failures = 0, checks = 0;

static void check(const string &what, bool ok) {
	string line = "Testing if " + what + "...";
	if (line.size() < 78) line.append(78 - line.size(), ' ');
	cout << line << (ok ? "[PASS]" : "[FAIL]") << endl;
	failures += !ok;
	checks++;
}

static double seconds_since(chrono::steady_clock::time_point t0) {
	return chrono::duration<double>(chrono::steady_clock::now() - t0).count();
}

/* ---------------------------------------------------------------------------
 * Ballots: one coefficient per candidate, in the coefficient domain, which is
 * how vericrypt takes the message.
 */
typedef array<uint64_t, NC> votes_t;

static mt19937_64 &rng() {
	static mt19937_64 g{random_device{}()};
	return g;
}

/* LS votes, one at a time, each to a candidate that has fewer than LC. */
static votes_t valid_votes() {
	votes_t v{};
	uniform_int_distribution<size_t> pick(0, NC - 1);
	for (int cast = 0; cast < LS; cast++) {
		size_t j;
		do {
			j = pick(rng());
		} while (v[j] >= LC);
		v[j]++;
	}
	return v;
}

static P ballot(const votes_t &v) {
	P m{0};
	copy(v.begin(), v.end(), m.begin());
	return m;
}

/* ---------------------------------------------------------------------------
 * The context a ballot proof is bound to: the election's identifier and the
 * voter's index on the roll.
 */
typedef array<uint8_t, 16> election_id_t;

static election_id_t new_election_id() {
	election_id_t id;
	random_device rd;
	for (auto &b : id) b = (uint8_t) rd();
	return id;
}

static vector<uint8_t> context(const election_id_t &eid, uint32_t voter) {
	static const char label[] = "cumulative voting ballot";
	vector<uint8_t> c(label, label + sizeof(label));
	c.insert(c.end(), eid.begin(), eid.end());
	for (int i = 0; i < 4; i++) c.push_back((uint8_t) (voter >> (8 * i)));
	return c;
}

/* Checks a copy of the proof, since verify() moves the proof's responses into
 * NTT form in place. */
static bool check_proof(const proof_t &pf, const pk_t &pk, const comm_key_t &ck,
		const election_id_t &eid, uint32_t voter) {
	auto copy = make_unique<proof_t>(pf);
	vector<uint8_t> c = context(eid, voter);
	return verify(*copy, ck, pk, c.data(), c.size());
}

static void prove(proof_t &out, const P &m, const pk_t &pk,
		const comm_key_t &ck, const election_id_t &eid, uint32_t voter) {
	vector<uint8_t> c = context(eid, voter);
	vericrypt(out, pk, ck, m, c.data(), c.size());
}

static void prove(proof_t &out, const votes_t &v, const pk_t &pk,
		const comm_key_t &ck, const election_id_t &eid, uint32_t voter) {
	prove(out, ballot(v), pk, ck, eid, voter);
}

/* The bulletin board: one ballot per voter on the roll, each checked against
 * that voter's context, added to the tally if accepted. */
struct board_t {
	election_id_t eid;
	vector<bool> voted = vector<bool>(NV, false);
	BGV::ciphertext_t tally;

	bool cast(uint32_t voter, const proof_t &pf, const pk_t &pk,
			const comm_key_t &ck) {
		if (voter >= NV || voted[voter]) return false;
		if (!check_proof(pf, pk, ck, eid, voter)) return false;
		voted[voter] = true;
		tally += pf.ct;
		return true;
	}
};

int main() {
	cout << "\n** End-to-end test of cumulative voting with homomorphic tallying:\n\n";
	cout << "    " << NV << " voters, " << NC << " candidates, at most " << LC
		<< " votes to one, " << LS << " votes each\n";
	cout << "    ballot proof: " << proof_bytes() / 1024.0 << " KiB as published ("
		<< sizeof(proof_t) / 1024.0 << " KiB in memory)\n\n";

	/* Keys. */
	auto t0 = chrono::steady_clock::now();
	sk_t sk;
	pk_t pk(sk);
	auto ck = make_unique<comm_key_t>();
	double t_keys = seconds_since(t0);

	/* The trustees' commitment key, and the dealer: shares of sk, each
	 * committed to and published as S_j. */
	t0 = chrono::steady_clock::now();
	threshold::key *tk = threshold::key_new();
	static threshold::secret share[threshold::TRUSTEES];
	vector<uint8_t> S[threshold::TRUSTEES];
	threshold::deal(share, S, sk.value, *tk);
	double t_deal = seconds_since(t0);

	/* Voting and the board's check. */
	double t_cast = 0, t_check = 0;
	vector<uint64_t> expected(NC, 0);
	board_t board;
	board.eid = new_election_id();
	bool all_accepted = true, all_encoded = true;
	auto pf = make_unique<proof_t>();
	auto rd = make_unique<proof_t>();
	/* The first accepted ballot's u, for a trustee's proof moved to another
	 * ciphertext. */
	P other_u;
	vector<uint8_t> published(proof_bytes());
	for (uint32_t i = 0; i < NV; i++) {
		votes_t v = valid_votes();
		t0 = chrono::steady_clock::now();
		prove(*pf, v, pk, *ck, board.eid, i);
		all_encoded &= proof_encode(published.data(), *pf);
		t_cast += seconds_since(t0);

		/* The board reads the proof, ciphertext included, from its bytes. */
		t0 = chrono::steady_clock::now();
		bool ok = proof_decode(*rd, published.data(), published.size()) &&
			board.cast(i, *rd, pk, *ck);
		t_check += seconds_since(t0);

		all_accepted &= ok;
		if (ok && i == 0) other_u = rd->ct.c0;
		if (ok) {
			for (size_t j = 0; j < NC; j++) expected[j] += v[j];
		}
	}
	check("every ballot proof is published as bytes", all_encoded);
	check("the board accepts every voter's ballot proof", all_accepted);
	{
		/* The last ballot's bytes, a byte longer, or with a z coefficient
		 * past the bound: both are encodings no prover writes. */
		vector<uint8_t> longer(published);
		longer.push_back(0);
		check("a published ballot proof with a byte appended is refused",
				!proof_decode(*rd, longer.data(), longer.size()));
		vector<uint8_t> wide(published);
		size_t at = (parameters::MU + kappa + 2) * P::degree * zq::Q_BITS;
		for (int b = 0; b < 33; b++) wide[(at + b) / 8] |= (uint8_t) (1u << ((at + b) % 8));
		check("a published ballot proof with a response past its bound is refused",
				!proof_decode(*rd, wide.data(), wide.size()));
	}
	BGV::ciphertext_t &tally = board.tally;

	/* The last voter's proof, elsewhere. */
	{
		check("a ballot proof moved to another voter is rejected",
				!check_proof(*pf, pk, *ck, board.eid, NV > 1 ? 0 : 1));
		election_id_t other = board.eid;
		other[0] ^= 1;
		check("a ballot proof moved to another election is rejected",
				!check_proof(*pf, pk, *ck, other, NV - 1));
		/* A second, valid ballot from a voter who has voted. */
		auto again = make_unique<proof_t>();
		prove(*again, valid_votes(), pk, *ck, board.eid, 0);
		check("the board rejects a second ballot from the same voter",
				check_proof(*again, pk, *ck, board.eid, 0) &&
				!board.cast(0, *again, pk, *ck));
	}

	/* Invalid ballots: the prover runs, but the board must refuse the proof. */
	{
		votes_t v = valid_votes();
		/* One more vote than the budget, to a candidate with room for it. */
		size_t j = 0;
		while (v[j] >= LC) j++;
		v[j]++;
		prove(*pf, v, pk, *ck, board.eid, NV);
		check("a ballot over the vote budget is rejected",
				!check_proof(*pf, pk, *ck, board.eid, NV));
	}
	{
		/* LC + 1 votes to one candidate, the budget kept where it can be. */
		votes_t v{};
		v[0] = LC + 1;
		int left = LS - (LC + 1);
		for (size_t j = 1; j < NC && left > 0; j++) {
			int give = min(left, LC);
			v[j] = give;
			left -= give;
		}
		prove(*pf, v, pk, *ck, board.eid, NV);
		check("a ballot with more than LC votes to one candidate is rejected",
				!check_proof(*pf, pk, *ck, board.eid, NV));
	}
	if (NC < P::degree) {
		/* A valid ballot with one vote moved past the last candidate, to a
		 * coefficient no candidate reads: within the budget and LC, but the
		 * board must refuse it. */
		votes_t v = valid_votes();
		size_t j = 0;
		while (v[j] == 0) j++;
		v[j]--;
		P m = ballot(v);
		m.data()[NC] = 1;
		prove(*pf, m, pk, *ck, board.eid, NV);
		check("a ballot with a vote past the last candidate is rejected",
				!check_proof(*pf, pk, *ck, board.eid, NV));
	}
	{
		/* A valid proof, then its ciphertext changed: one vote moved. */
		votes_t v = valid_votes();
		prove(*pf, v, pk, *ck, board.eid, NV);
		bool honest = check_proof(*pf, pk, *ck, board.eid, NV);
		P delta{0};
		delta.data()[0] = 1;
		delta.ntt_pow_phi();
		pf->ct.c1 = pf->ct.c1 + delta;
		check("a ballot changed after its proof is rejected",
				honest && !check_proof(*pf, pk, *ck, board.eid, NV));
	}

	/* Decryption. */
	t0 = chrono::steady_clock::now();
	P result;
	BGV::decrypt_poly(result, sk, pk, tally);
	double t_decrypt = seconds_since(t0);
	bool tally_ok = true;
	for (size_t j = 0; j < P::degree; j++) {
		tally_ok &= result.data()[j] == (j < NC ? expected[j] : 0);
	}
	check("the decrypted tally is the votes cast", tally_ok);

	/* Threshold decryption: each trustee publishes its partial decryption of
	 * the tally with its proofs, as bytes; anyone reads them, checks every
	 * proof, and only then combines. */
	bool S_read = true;
	for (int j = 0; j < threshold::TRUSTEES; j++) S_read &= threshold::commitment_reads(S[j]);
	check("the trustees' key-share commitments read back from their bytes", S_read);

	const P &u = tally.c0, &v = tally.c1;
	vector<uint8_t> pub[threshold::TRUSTEES];
	threshold::part_sizes sz[threshold::TRUSTEES];
	P t[threshold::TRUSTEES];
	double t_prove[threshold::TRUSTEES], t_verify[threshold::TRUSTEES];
	bool proved = true, read = true, lin = true, bnd = true;
	for (int j = 0; j < threshold::TRUSTEES; j++) {
		t0 = chrono::steady_clock::now();
		proved &= threshold::partial_decrypt(pub[j], sz[j], share[j], j, u, *tk);
		t_prove[j] = seconds_since(t0);
		t0 = chrono::steady_clock::now();
		threshold::verdict d = threshold::verify_partial(t[j], pub[j], S[j], j, u, *tk);
		t_verify[j] = seconds_since(t0);
		read &= d.read;
		lin &= d.lin;
		bnd &= d.bnd;
	}
	check("every trustee publishes its partial decryption and proofs", proved);
	check("every trustee's publication reads back from its bytes", read);
	check("every trustee's linear proof of decryption verifies", lin);
	check("every trustee's exact proof that its noise is bounded verifies", bnd);
	t0 = chrono::steady_clock::now();
	P combined;
	threshold::combine(combined, v, t);
	double t_comb = seconds_since(t0);
	bool comb_ok = proved && read && lin && bnd;
	for (size_t j = 0; j < P::degree; j++) {
		comb_ok &= combined.data()[j] == (j < NC ? expected[j] : 0);
	}
	check("the trustees' combined tally is the votes cast", comb_ok);

	/* The attacks, on the last trustee. */
	{
		const int j = threshold::TRUSTEES - 1;
		vector<uint8_t> bad;
		threshold::part_sizes bs;
		P tb;

		threshold::partial_decrypt(bad, bs, share[j], j, u, *tk,
				threshold::cheat::t_plus_one);
		threshold::verdict d = threshold::verify_partial(tb, bad, S[j], j, u, *tk);
		check("a trustee whose partial decryption is wrong (t_j + 1) is rejected",
				d.read && !d.lin && !d.ok());

		threshold::partial_decrypt(bad, bs, share[j], j, u, *tk,
				threshold::cheat::noise_past_bound);
		d = threshold::verify_partial(tb, bad, S[j], j, u, *tk);
		check("a trustee whose noise is past B_Drown is rejected by its bound proof",
				d.read && d.lin && !d.bnd);

		d = threshold::verify_partial(tb, pub[0], S[1], 1, u, *tk);
		check("a trustee's proofs moved to another trustee are rejected",
				d.read && !d.ok());
		d = threshold::verify_partial(tb, pub[j], S[j], j, other_u, *tk);
		check("a trustee's proofs moved to another ciphertext are rejected",
				d.read && !d.ok());

		bad = pub[j];
		bad.push_back(0);
		d = threshold::verify_partial(tb, bad, S[j], j, u, *tk);
		check("a trustee's publication with a byte appended is refused", !d.ok());
	}
	threshold::clear();
	threshold::key_free(tk);


	cout << "\n    tally:";
	for (size_t j = 0; j < NC; j++) cout << " " << (unsigned long long) result.data()[j];
	cout << "\n    log2 of the tally's noise: " << BGV::noise(sk, pk, tally) << "\n";
	cout << "    timing, wall clock: keys " << t_keys << " s; voting "
		<< t_cast << " s, " << 1000 * t_cast / NV << " ms per ballot; board check "
		<< t_check << " s, " << 1000 * t_check / NV << " ms per ballot\n";
	/* The whole-key decryption above is a reference for the tests only; the
	 * tally is what the trustees' partial decryptions combine to. */
	cout << "    timing: decryption with the whole key " << 1000 * t_decrypt
		<< " ms (reference, no proof)\n";
	cout << "    sizes: ballot proof (ciphertext included) " << proof_bytes() / 1024.0
		<< " KiB\n";
	cout << "\n    threshold decryption, " << threshold::TRUSTEES << " trustees: B_e = "
		<< (unsigned long long) sizes::B_E << ", B_Dec = "
		<< (unsigned long long) sizes::B_DEC << ", B_Drown = "
		<< (unsigned long long) sizes::B_DROWN << " (2^"
		<< log2((double) sizes::B_DROWN) << "), ND = " << sizes::ND << "\n";
	cout << "    timing: dealer (shares and their commitments) " << 1000 * t_deal
		<< " ms; combination " << 1000 * t_comb << " ms\n";
	double sp = 0, sv = 0;
	for (int j = 0; j < threshold::TRUSTEES; j++) {
		cout << "    trustee " << j + 1 << ": prove " << t_prove[j] << " s, verify "
			<< t_verify[j] << " s; partial decryption " << sz[j].t / 1024.0
			<< " KiB, noise commitment " << sz[j].Y / 1024.0 << " KiB, linear proof "
			<< sz[j].lin / 1024.0 << " KiB, bound proof " << sz[j].bnd / 1024.0
			<< " KiB; " << pub[j].size() / 1024.0 << " KiB in all\n";
		sp += t_prove[j];
		sv += t_verify[j];
	}
	cout << "    per trustee, mean: prove " << sp / threshold::TRUSTEES << " s, verify "
		<< sv / threshold::TRUSTEES << " s; key-share commitment " << S[0].size() / 1024.0
		<< " KiB\n\n";
	cout << (failures ? "FAILED: " : "All checks passed: ") << checks - failures
		<< " of " << checks << "\n";
	return failures != 0;
}
