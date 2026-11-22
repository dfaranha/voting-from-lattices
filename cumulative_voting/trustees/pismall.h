#ifndef PISMALL_H
#define PISMALL_H

#include <vector>

#include "common.h"
#include "serial.h"

/**
 * The amortized exact proof of src/pismall.cpp (lattice-verifiable-mixnet's
 * PiSMALL engine), at the trustees' relation of ntru_voting_impl's
 * PISMALL_DEC build: each of the n BDLOP commitments Y[i] opens, under ternary
 * randomness, to a noise E_i with ||E_i||_inf <= B_Drown exactly
 * (include/sizes.hpp). A trustee proves one, n = 1, padded to the
 * compile-time TAU.
 */
typedef struct pismall_dec pismall_dec_t;

/** Smallest power of two at least n, for n up to 8192. The proof interpolates
 * over the TAU-th roots of unity, so its amortization parameter has to be a
 * power of two; a caller with a different number of relations pads. */
#define AEX_PAD2(n)	((n) <= 1 ? 1 : (n) <= 2 ? 2 : (n) <= 4 ? 4 :			\
					 (n) <= 8 ? 8 : (n) <= 16 ? 16 : (n) <= 32 ? 32 :		\
					 (n) <= 64 ? 64 : (n) <= 128 ? 128 : (n) <= 256 ? 256 :	\
					 (n) <= 512 ? 512 : (n) <= 1024 ? 1024 :				\
					 (n) <= 2048 ? 2048 : (n) <= 4096 ? 4096 : 8192)

/**
 * Prove that each Y[i] commits to a noise bounded by B_Drown.
 *
 * @param[in] key			- the commitment key Y was committed under.
 * @param[in] Y				- the n commitments.
 * @param[in] r				- their randomness, WIDTH ternary polynomials each,
 *							  in the NTT domain.
 * @param[in] E				- the noises, in the coefficient domain.
 * @param[in] n				- the number of commitments, at most the
 *							  compile-time TAU of src/pismall.cpp.
 * @return the proof, to be released with pismall_dec_free().
 */
pismall_dec_t *pismall_dec_prove(comkey_t & key, commit_t * Y,
		std::vector < params::poly_q > *r, params::poly_q * E, size_t n);

/** Verify a proof produced by pismall_dec_prove(). @return 1 if it verifies. */
int pismall_dec_verify(pismall_dec_t * pi, comkey_t & key, commit_t * Y,
		size_t n);

/** Bytes the proof occupies by lattice-verifiable-mixnet's formula (every
 * element at its width in bytes, the column indices included); the published
 * size is what pismall_dec_write() writes. */
size_t pismall_dec_bytes(const pismall_dec_t * pi);

/** Release a proof. */
void pismall_dec_free(pismall_dec_t * pi);
/* The proof as published bytes (pismall.cpp): write returns 0 if the proof
 * is not of the form a prover makes; read returns a proof to verify, or one
 * to free if the reader is left bad or unfinished. */
int pismall_dec_write(const pismall_dec_t * pi, serial::bits & b);
pismall_dec_t *pismall_dec_read(serial::bits & b);
/** Release the setup the proofs share. */
void pismall_dec_clear(void);

#endif
