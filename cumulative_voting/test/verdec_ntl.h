/*
 * verdec_ntl.h
 *
 * The interface of include/verdec_bridge.h, and of test/verdec_keys.h, under
 * the namespace verdec_ntl: the NTL implementation the bridge had before
 * src/verdec_bridge.cpp replaced it (test/verdec_bridge_ntl.cpp, on
 * ../verifiable-decryption-BGV), kept as the oracle of make oracle.
 */
#ifndef VERDEC_NTL_H
#define VERDEC_NTL_H

#include <cstddef>
#include <cstdint>
#include <vector>

namespace verdec_ntl {

size_t degree();
void setup(const uint64_t a[], const uint64_t b[], const uint64_t s[]);
struct proof;
proof *prove(const uint64_t u[], const uint64_t v[], const uint64_t m[]);
bool verify(const proof *pi, const uint64_t u[], const uint64_t v[],
		const uint64_t m[]);
void release(proof *pi);
std::vector<uint8_t> encode(const proof *pi);
proof *decode(const uint8_t *buf, size_t len);
enum part { SHORTNESS, LINEAR, NOISE_ROW };
bool verify_forged(part which, const proof *pi, const uint64_t u[],
		const uint64_t v[], const uint64_t m[], bool *equations_hold);

namespace testing {
void public_keys(uint64_t out[]);
void use_public_keys(const uint64_t in[]);
}

}

#endif
