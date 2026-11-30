# Instructions

The ring arithmetic, in R_q = Z_q[X]/(X^4096 + 1) with q = 4611686018326724609,
is `include/zq.hpp`; the code no longer uses NFLlib. GMP is the only library it
needs. The proof of correct decryption no longer uses NTL either (see below).

## Ballot proofs are bound to the election and the voter
`vericrypt` and `verify` take a context, bytes the caller chooses (`election`
uses an election identifier and the voter's index). The first Fiat-Shamir hash
absorbs a digest of that context, the BGV public key, the commitment key and
the ciphertext, so a proof holds only for that voter, election, key and
ciphertext.

## Compile & Run
To test the verifiable encryption of cumulative ballots:
```sh
make vericrypt
./vericrypt
```

The election size is set in `include/params.hpp` (`NV` voters, `NC`
candidates, at most `LC` votes to one candidate, `LS` votes per voter) and can
be overridden at build time, e.g. `make CONFIG="-DNV=10 -DNC=8 -DLC=4 -DLS=8"`.
The proofs are large at the default `LC = 32`, so `ulimit -s unlimited` may be
needed.

## End-to-end election
`election` runs a whole election with homomorphic tallying: every voter
encrypts a random valid cumulative ballot and proves it valid, the board checks
each proof, the accepted ciphertexts are added, and the decryptor decrypts the
sum and proves the decryption correct with the proof of
`../verifiable-decryption-BGV` (reimplemented here without NTL, see below),
which the program then checks. It also checks
that a ballot over the vote budget, a ballot with more than `LC` votes to one
candidate, a ballot with a vote past the last candidate and a ballot changed
after its proof are rejected, and that the
decryption proof does not verify for another tally or another ciphertext, that
a ballot proof does not verify for another voter or another election and the
board takes one ballot per voter, and
that a decryption proof whose challenges the prover chose itself is rejected
even though its verification equations hold. It exits non-zero if any check
fails.
```sh
make CONFIG="-DNV=4 -DNC=8 -DLC=4 -DLS=8" election
./election
```

Both proofs go through bytes: the board decodes each ballot proof, ciphertext
included (`proof_encode` and `proof_decode` in `src/vericrypt.cpp`: uniform
elements at 62 bits a coefficient, the responses at 33, 2750 KiB in all), and
the decryption proof is checked as read back from its encoding (`encode` and
`decode` in `src/verdec_bridge.cpp`: uniform elements at 62 bits, the Gaussian
responses Golomb-Rice coded, about 16 MiB). The program prints both sizes.

The ballot proof shows every coefficient of the vote in [0, `LC`] and a
weighted sum of them equal to `LS`: weight 1 on the `NC` candidates'
coefficients and `LS + 1` on the rest. The sum is far below q, so it holds over
the integers, and a vote in a coefficient no candidate reads would alone exceed
the budget; the paper's sum of all coefficients left those free.

The decryption proof is the one of `../verifiable-decryption-BGV`,
reimplemented without NTL in `src/verdec_bridge.cpp`, on its own copy of the
ring arithmetic (`include/zq62.hpp`, the same q, in a namespace of its own).
It is the same proof: the same commitments, linear proof and proof of
shortness, the same Fiat-Shamir transcripts and the same encoding, so proofs
made by either implementation verify under the other. Two things differ: the
masks are sampled from the discrete Gaussian exactly (`include/dgauss.hpp`,
Canonne-Kamath-Steinke's sampler, integer arithmetic only), where the NTL code
rounded a continuous Gaussian in double precision, and all randomness comes
from SHAKE256 keyed from the system (`zq62::prng`), where it used NTL's
generator and `rand()`; and norms and inner products are computed exactly.
`include/verdec_bridge.h` keeps the coefficient-array interface the NTL code
needed, so the proof is still compiled apart from `params.hpp`'s macros.

```sh
make test     # the ring, the sampler and the proof, no NTL needed
make oracle   # against the NTL code (test/verdec_bridge_ntl.cpp); needs NTL
```

`make oracle` checks that the ring agrees with NTL's `ZZ_pE`, that proofs made
by the NTL prover re-encode to the same bytes and verify under the new
verifier, and the converse. It is the only target that links NTL.

The decryption proof's challenges are derived by Fiat-Shamir (as
`../verifiable-decryption-BGV/fiatshamir.cpp` derives them) and recomputed by
the verifier. Its commitments carry their openings next to `com` on the
prover's side; the verifier reads only `com`, and rebuilds the statement of the proof of
shortness from the commitment key and those `com` rather than taking the
prover's.
