/*
 * verdec_keys.h
 *
 * For the tests only: the decryption proof's public keys, so that a proof
 * made by one implementation (src/verdec_bridge.cpp, or the NTL one in
 * test/verdec_bridge_ntl.cpp) can be checked by the other. The keys are
 * B1[1], B1[2], B2[2] of the commitment key and the two elements of the
 * commitment to s, 5 N coefficients in [0, q). use_public_keys replaces the
 * verifier's; the prover's opening of the key commitment is then lost.
 */
#ifndef VERDEC_KEYS_H
#define VERDEC_KEYS_H

#include <cstdint>

namespace verdec {
namespace testing {
void public_keys(uint64_t out[]);
void use_public_keys(const uint64_t in[]);
}
}

#endif
