/*
 * verdec_test.cpp
 *
 * make test: the decryption proof's ring (include/zq62.hpp), its exact
 * discrete Gaussian sampler (include/dgauss.hpp) and the proof itself
 * (src/verdec_bridge.cpp), without NTL. make oracle checks them against the
 * NTL code they replace.
 */
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>
#include "zq62.hpp"
#include "dgauss.hpp"
#include "verdec_bridge.h"

using namespace zq62;

static int failures = 0, checks = 0;

static void check(const std::string &what, bool ok) {
	std::string line = "Testing if " + what + "...";
	if (line.size() < 78) line.append(78 - line.size(), ' ');
	std::printf("%s%s\n", line.c_str(), ok ? "[PASS]" : "[FAIL]");
	std::fflush(stdout);
	failures += !ok;
	checks++;
}

static poly schoolbook(const poly &a, const poly &b) {
	poly r;
	for (size_t i = 0; i < N; i++)
		for (size_t j = 0; j < N; j++) {
			uint64_t t = mulmod(a.c[i], b.c[j]);
			size_t d = i + j;
			if (d < N) r.c[d] = addmod(r.c[d], t);
			else r.c[d - N] = submod(r.c[d - N], t);
		}
	return r;
}

static poly monomial(size_t i) {
	poly r;
	r.c[i] = 1;
	return r;
}

static void ring_tests() {
	poly a = uniform_poly(), b = uniform_poly();
	check("the NTT product is the schoolbook negacyclic product", a * b == schoolbook(a, b));
	check("X^(N-1) X = -1", monomial(N - 1) * monomial(1) == -poly::constant(1));
	check("the NTT and its inverse round-trip", ntt(a).to_poly() == a);
	poly c;
	for (int j = 0; j < 36; j++) c.c[(j * 113 + 7) % N] = (j & 1) ? 1 : Q - 1;
	poly t = bounded_poly(1);
	check("the sparse product is the ring product", sparse_mul(c, t) == c * t &&
			sparse_mul(c, a) == c * a);
	bool in_range = true, all = true;
	std::map<int64_t, int> seen;
	for (size_t i = 0; i < N; i++) {
		int64_t x = centred(t.c[i]);
		in_range &= x >= -1 && x <= 1;
		seen[x]++;
		all &= a.c[i] < Q;
	}
	check("bounded and uniform samples are in range", in_range && seen.size() == 3 && all);
}

/* The discrete Gaussian's probabilities, centre 0, by direct summation. */
static std::vector<double> pmf(double sigma, int64_t cut) {
	std::vector<double> w(2 * cut + 1);
	double z = 0;
	for (int64_t x = -cut; x <= cut; x++) z += w[x + cut] = std::exp(-(double) (x * x) / (2 * sigma * sigma));
	for (double &v : w) v /= z;
	return w;
}

static void sampler_tests() {
	prng &g = prng::get();
	const int T = 1000000;

	int hits = 0;
	for (int i = 0; i < T; i++) hits += dgauss::bern_frac(g, 1, 3);
	double sd = std::sqrt(T * (1.0 / 3) * (2.0 / 3));
	check("Bernoulli(1/3) is within 5 sd", std::fabs(hits - T / 3.0) < 5 * sd);

	hits = 0;
	const double pe = std::exp(-2.5);
	for (int i = 0; i < T; i++) hits += dgauss::bern_exp(g, 5, 2);
	sd = std::sqrt(T * pe * (1 - pe));
	check("Bernoulli(exp(-5/2)) is within 5 sd", std::fabs(hits - T * pe) < 5 * sd);

	/* chi-square of the histogram against the exact probabilities, cells with
	 * an expected count of at least 20 (the tails pooled) */
	bool chi_ok = true;
	for (uint64_t sigma : {1ULL, 2ULL, 5ULL}) {
		const int64_t cut = 12 * (int64_t) sigma;
		std::vector<double> w = pmf((double) sigma, cut);
		std::vector<long> h(2 * cut + 1, 0);
		long out = 0;
		for (int i = 0; i < T; i++) {
			int64_t x = dgauss::sample(g, sigma);
			if (x < -cut || x > cut) out++;
			else h[x + cut]++;
		}
		double chi = 0, tail_e = 0, tail_o = (double) out;
		int df = -1;
		for (int64_t x = -cut; x <= cut; x++) {
			double e = T * w[x + cut];
			if (e < 20) { tail_e += e; tail_o += h[x + cut]; continue; }
			chi += (h[x + cut] - e) * (h[x + cut] - e) / e;
			df++;
		}
		if (tail_e > 0) { chi += (tail_o - tail_e) * (tail_o - tail_e) / tail_e; df++; }
		/* the 1 - 10^-6 quantile is below df + 7 sqrt(2 df) + 25 for these df */
		bool ok = chi < df + 7 * std::sqrt(2.0 * df) + 25;
		std::printf("    sigma %llu: chi^2 %.1f on %d degrees of freedom\n",
				(unsigned long long) sigma, chi, df);
		chi_ok &= ok;
	}
	check("the sampler's histogram fits the discrete Gaussian (sigma 1, 2, 5)", chi_ok);

	bool moments_ok = true;
	for (uint64_t sigma : {43238ULL, 636904594ULL}) {
		const int n = 1000000;
		double s1 = 0, s2 = 0;
		long tail = 0;
		for (int i = 0; i < n; i++) {
			double x = (double) dgauss::sample(g, sigma) / (double) sigma;
			s1 += x; s2 += x * x;
			tail += std::fabs(x) > 3;
		}
		double mean = s1 / n, var = s2 / n;
		/* sd of the mean 1/sqrt(n), of the variance sqrt(2/n); P(|x| > 3)
		 * = 0.0027, sd sqrt(0.0027/n) */
		bool ok = std::fabs(mean) < 5 / std::sqrt((double) n) &&
			std::fabs(var - 1) < 5 * std::sqrt(2.0 / n) &&
			std::fabs(tail / (double) n - 0.0026998) < 5 * std::sqrt(0.0027 / n);
		std::printf("    sigma %llu: mean %.5f sigma, variance %.5f sigma^2, "
				"P(|x| > 3 sigma) %.5f\n", (unsigned long long) sigma, mean, var,
				tail / (double) n);
		moments_ok &= ok;
	}
	check("the sampler's moments are right at the proof's two sigmas", moments_ok);
}

static std::vector<uint64_t> coeffs(const poly &p) {
	return std::vector<uint64_t>(p.c, p.c + N);
}

static void proof_tests() {
	const uint64_t pt = 10000009;
	/* BGV as election.cpp has it: b = a s + p e, (u, v) = (a r + p e1,
	 * b r + p e2 + m). */
	poly a = uniform_poly(), s = bounded_poly(1), e = bounded_poly(1);
	poly b = a * s + e.scale(pt);
	poly m;
	for (size_t i = 0; i < 8; i++) m.c[i] = (i * 125) % pt;
	poly r = bounded_poly(1), e1 = bounded_poly(1), e2 = bounded_poly(1);
	poly u = a * r + e1.scale(pt), v = b * r + e2.scale(pt) + m;
	auto A = coeffs(a), Bv = coeffs(b), S = coeffs(s), U = coeffs(u), V = coeffs(v),
		M = coeffs(m);

	verdec::setup(A.data(), Bv.data(), S.data());
	check("the degree is 4096", verdec::degree() == N);
	verdec::proof *pi = verdec::prove(U.data(), V.data(), M.data());
	check("the proof verifies", verdec::verify(pi, U.data(), V.data(), M.data()));
	std::vector<uint8_t> bytes = verdec::encode(pi);
	verdec::proof *rp = verdec::decode(bytes.data(), bytes.size());
	std::printf("    proof: %.1f KiB\n", bytes.size() / 1024.0);
	check("the proof decodes and verifies from its bytes", !bytes.empty() && rp &&
			verdec::verify(rp, U.data(), V.data(), M.data()));
	check("decoding then encoding gives the same bytes", rp && verdec::encode(rp) == bytes);
	{
		std::vector<uint8_t> longer(bytes);
		longer.push_back(0);
		verdec::proof *lp = verdec::decode(longer.data(), longer.size());
		verdec::proof *sp = verdec::decode(bytes.data(), bytes.size() - 1);
		check("a byte appended or removed is refused", lp == nullptr && sp == nullptr);
		if (lp) verdec::release(lp);
		if (sp) verdec::release(sp);
	}
	{
		/* a bit of the last Gaussian response flipped: the encoding still
		 * parses or not, but cannot verify */
		std::vector<uint8_t> bad(bytes);
		bad[bad.size() - 3] ^= 0x10;
		verdec::proof *bp = verdec::decode(bad.data(), bad.size());
		check("a flipped bit is refused or rejected", bp == nullptr ||
				!verdec::verify(bp, U.data(), V.data(), M.data()));
		if (bp) verdec::release(bp);
	}
	if (!rp) rp = pi;
	{
		auto M2 = M;
		M2[0] = (M2[0] + 1) % pt;
		check("the proof does not verify for another plaintext",
				!verdec::verify(rp, U.data(), V.data(), M2.data()));
		poly r2 = bounded_poly(1), f1 = bounded_poly(1), f2 = bounded_poly(1);
		poly u2 = u + a * r2 + f1.scale(pt), v2 = v + b * r2 + f2.scale(pt);
		auto U2 = coeffs(u2), V2 = coeffs(v2);
		check("the proof does not verify for another ciphertext",
				!verdec::verify(rp, U2.data(), V2.data(), M.data()));
	}
	bool eq = false, acc;
	acc = verdec::verify_forged(verdec::SHORTNESS, pi, U.data(), V.data(), M.data(), &eq);
	check("a shortness proof with a challenge of its own is rejected", eq && !acc);
	acc = verdec::verify_forged(verdec::LINEAR, pi, U.data(), V.data(), M.data(), &eq);
	check("a linear proof with a challenge of its own is rejected", eq && !acc);
	acc = verdec::verify_forged(verdec::NOISE_ROW, pi, U.data(), V.data(), M.data(), &eq);
	check("a shortness proof with a long noise row is rejected", eq && !acc);
	if (rp != pi) verdec::release(rp);
	verdec::release(pi);
}

int main() {
	std::printf("\n** The decryption proof without NTL:\n\n");
	ring_tests();
	sampler_tests();
	proof_tests();
	std::printf("\n%s%d of %d\n", failures ? "FAILED: " : "All checks passed: ",
			checks - failures, checks);
	return failures != 0;
}
