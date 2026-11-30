/*
 * verdec_oracle.cpp
 *
 * make oracle: the decryption proof of src/verdec_bridge.cpp against the NTL
 * code it replaced (test/verdec_bridge_ntl.cpp on ../verifiable-decryption-BGV):
 * the ring's products and division by p agree with NTL's ZZ_pE; proofs made by
 * the NTL prover decode, re-encode to the same bytes and verify under the new
 * verifier; proofs made by the new prover do the same under the NTL code.
 * Needs NTL. ./verdec-oracle R runs R proofs each way (default 2).
 */
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <NTL/ZZ_pE.h>
#include "zq62.hpp"
#include "verdec_bridge.h"
#include "verdec_keys.h"
#include "verdec_ntl.h"

using zq62::poly;
using zq62::N;
using zq62::Q;

static int failures = 0, checks = 0;

static void check(const std::string &what, bool ok) {
	std::string line = "Testing if " + what + "...";
	if (line.size() < 78) line.append(78 - line.size(), ' ');
	std::printf("%s%s\n", line.c_str(), ok ? "[PASS]" : "[FAIL]");
	std::fflush(stdout);
	failures += !ok;
	checks++;
}

static NTL::ZZ_pE to_ntl(const poly &a) {
	NTL::ZZ_pX f;
	for (size_t i = 0; i < N; i++) {
		NTL::SetCoeff(f, (long) i, NTL::conv<NTL::ZZ_p>(NTL::conv<NTL::ZZ>((unsigned long) a.c[i])));
	}
	return NTL::to_ZZ_pE(f);
}

static poly from_ntl(const NTL::ZZ_pE &a) {
	poly r;
	for (size_t i = 0; i < N; i++) {
		r.c[i] = NTL::conv<unsigned long>(NTL::rep(NTL::coeff(NTL::rep(a), (long) i)));
	}
	return r;
}

static std::vector<uint64_t> coeffs(const poly &p) {
	return std::vector<uint64_t>(p.c, p.c + N);
}

static void ring_tests() {
	NTL::ZZ_p::init(NTL::conv<NTL::ZZ>((unsigned long) Q));
	NTL::ZZ_pE::init(NTL::ZZ_pX(NTL::INIT_MONO, (long) N) + 1);
	const uint64_t pt = 10000009;
	bool prod = true, conv = true, divp = true, sparse = true;
	for (int t = 0; t < 4; t++) {
		poly a = zq62::uniform_poly();
		poly b = (t & 1) ? zq62::bounded_poly(1) : zq62::uniform_poly();
		NTL::ZZ_pE A = to_ntl(a), B = to_ntl(b);
		conv &= from_ntl(A) == a;
		prod &= from_ntl(A * B) == a * b;
		prod &= from_ntl(A + B) == a + b && from_ntl(A - B) == a - b &&
			from_ntl(-A) == -a;
		poly ainv = a;
		ainv.scale(zq62::powmod(pt, Q - 2));
		divp &= from_ntl(A / NTL::ZZ_p(pt)) == ainv;
		poly c;
		for (int j = 0; j < 36; j++) c.c[(j * 977 + t) % N] = (j % 3) ? 1 : Q - 1;
		sparse &= from_ntl(to_ntl(c) * B) == zq62::sparse_mul(c, b);
	}
	check("coefficients convert to and from NTL unchanged", conv);
	check("products, sums and negation agree with NTL's ZZ_pE", prod);
	check("division by p agrees with NTL's", divp);
	check("the sparse product agrees with NTL's", sparse);
}

int main(int argc, char **argv) {
	int R = argc > 1 ? std::atoi(argv[1]) : 2;
	std::printf("\n** The decryption proof against the NTL code it replaced, %d "
			"proofs each way:\n\n", R);
	ring_tests();

	const uint64_t pt = 10000009;
	poly a = zq62::uniform_poly(), s = zq62::bounded_poly(1), e = zq62::bounded_poly(1);
	poly b = a * s + e.scale(pt);
	poly m;
	for (size_t i = 0; i < 8; i++) m.c[i] = (i * 125 + 3) % pt;
	poly r = zq62::bounded_poly(1), e1 = zq62::bounded_poly(1), e2 = zq62::bounded_poly(1);
	poly u = a * r + e1.scale(pt), v = b * r + e2.scale(pt) + m;
	auto A = coeffs(a), B = coeffs(b), S = coeffs(s), U = coeffs(u), V = coeffs(v),
		M = coeffs(m);
	auto M2 = M;
	M2[0] = (M2[0] + 1) % pt;
	std::vector<uint64_t> keys(5 * N);

	int old_ok = 0, new_ok = 0, old_same = 0, new_same = 0, old_rej = 0, new_rej = 0;
	int new_self = 0, old_self = 0;
	for (int i = 0; i < R; i++) {
		/* The NTL prover; the new verifier with its keys. */
		verdec_ntl::setup(A.data(), B.data(), S.data());
		verdec_ntl::proof *op = verdec_ntl::prove(U.data(), V.data(), M.data());
		std::vector<uint8_t> ob = verdec_ntl::encode(op);
		old_self += verdec_ntl::verify(op, U.data(), V.data(), M.data());
		verdec_ntl::release(op);
		verdec_ntl::testing::public_keys(keys.data());
		verdec::testing::use_public_keys(keys.data());
		verdec::proof *np = verdec::decode(ob.data(), ob.size());
		if (np) {
			old_same += verdec::encode(np) == ob;
			old_ok += verdec::verify(np, U.data(), V.data(), M.data());
			old_rej += !verdec::verify(np, U.data(), V.data(), M2.data());
			verdec::release(np);
		}
		std::printf("    NTL proof %d: %zu bytes\n", i, ob.size());

		/* The new prover; the NTL verifier with its keys. */
		verdec::setup(A.data(), B.data(), S.data());
		verdec::proof *pp = verdec::prove(U.data(), V.data(), M.data());
		std::vector<uint8_t> nb = verdec::encode(pp);
		new_self += verdec::verify(pp, U.data(), V.data(), M.data());
		verdec::release(pp);
		verdec::testing::public_keys(keys.data());
		verdec_ntl::testing::use_public_keys(keys.data());
		verdec_ntl::proof *qp = verdec_ntl::decode(nb.data(), nb.size());
		if (qp) {
			new_same += verdec_ntl::encode(qp) == nb;
			new_ok += verdec_ntl::verify(qp, U.data(), V.data(), M.data());
			new_rej += !verdec_ntl::verify(qp, U.data(), V.data(), M2.data());
			verdec_ntl::release(qp);
		}
		std::printf("    new proof %d: %zu bytes\n", i, nb.size());
	}
	auto all = [R](int n) { return n == R; };
	check("every NTL proof verifies under the NTL verifier", all(old_self));
	check("every new proof verifies under the new verifier", all(new_self));
	check("every NTL proof decodes and re-encodes to the same bytes in the new code", all(old_same));
	check("every new proof decodes and re-encodes to the same bytes in the NTL code", all(new_same));
	check("every NTL proof verifies under the new verifier", all(old_ok));
	check("every new proof verifies under the NTL verifier", all(new_ok));
	check("neither verifier accepts the other's proof for another plaintext",
			all(old_rej) && all(new_rej));

	std::printf("\n%s%d of %d\n", failures ? "FAILED: " : "All checks passed: ",
			checks - failures, checks);
	return failures != 0;
}
