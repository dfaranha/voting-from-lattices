# Plan: threshold decryption for the homomorphic tally (branch `threshold`)

*2026-11-22. Our variant, not the paper's scheme: Section 5 of the paper
(J. Cryptol. 38:6, 2025) keeps one decryptor, the key rebuilt in a ceremony,
because "lattice-based distributed decryption add[s] extra bits to the ring
modulus [6]". This branch measures those bits, with the trustees' decryption
done as lattice-verifiable-mixnet `full-protocol` does it, so that the SoK
compares like with like.*

## Decisions (2026-11-22)

- **Trustees as in lattice-verifiable-mixnet** (also BGV, N = 4096, one prime
  of 88 bits, `zq::poly<4096>`): xi_2 = `PARTIES` = 4; the secret key shared
  additively by a dealer; each trustee publishes [[s_j]] at key generation;
  for the tally (u, v) it publishes t_j = s_j u + p E_j with drowning noise
  E_j, a commitment [[E_j]], a linear proof (`dlin_*`, Pi_LIN) and the noise
  bound proof (`pibnd` built with `-DPIBND_DEC`). The paper's own decryption
  proof (`verifiable-decryption-BGV`, an l2 shortness proof) is not used: its
  slack, sqrt(130 * 2 * 4 * N) on top of the l2-to-infinity sqrt(N), would
  need q ~ 2^109, which N = 4096 cannot hold at 128 bits.
- **B_Dec is a 2^-128 tail bound**, not the worst case (user's choice): the
  tally noise sum_i (e r_i + e2_i - s e1_i) is sub-Gaussian with
  sigma <= sqrt(NV (2/3) (2N + 1)) ~ 2^11.2 at NV = 1000; with a union bound
  over the 4096 coefficients, ||.||_inf <= 14 sigma ~ 2^15 except with
  probability 2^-128, so B_Dec = p 2^15 + NV LC ~ 2^38.3. The worst case,
  NV (2N + 1) p ~ 2^46.2, would need q > 2^87.2: about 126.5 bits at N = 4096
  (rough core-SVP), under the 128 target. State the convention in
  BENCHMARKS.md next to ntru/lvm's worst-case B_Dec.
- **B_Drown = 2^40 B_Dec / (p xi_2)**, the lvm paper's rule (as ntru's
  `NTRU_BOUND_D`).
- **q is one prime**, not a CRT product: the ballot proof needs a challenge
  difference invertible in every NTT slot, probability ~ d / q per proof
  (2^-50 today at q ~ 2^62; two 40-bit primes would give ~2^-27). Candidate:
  q = 2^80 - 196607 = 1208925819614629174509569, 2^16 | q - 1, ~143 bits
  (rough core-SVP, ternary secret and noise, m = N). **To be confirmed**
  against lvm's correctness condition q > 2 (B_Dec + B_DDec), B_DDec carrying
  Pi_BND's extraction slack; the room at N = 4096 goes to about 2^87
  (128 bits). If the slack does not fit, the next prime up, as lvm chose its
  88 bits.

## Security of BGV at N = 4096 (`LWE.estimate.rough`, ternary s and e, m = N)

| log2 q | 62 (today) | 80 | 86 | 87 | 88 | 90 | 100 | 106 |
|---|---|---|---|---|---|---|---|---|
| bits | 197.5 | 142.1 | 129.1 | 127.0 | 125.0 | 121.2 | 104.8 | 96.7 |

(N = 8192 at log2 q = 106: 248 bits. The paper itself targets 192 bits with
2^64 random-oracle queries; this variant targets the SoK's 128.)

## Phases

| # | Phase | Work |
|---|---|---|
| 0 | Parameters (remaining) | lvm's B_DDec for our B_Drown and Pi_BND's sigma; final q; the ballot proof's MSIS/MLWE and BDLOP hiding at that q (estimator) |
| 1 | Arithmetic | `zq.hpp` for the new prime, after lvm's 128-bit `zq.hpp` (pseudo-Mersenne reduction); every `uint64_t` coefficient path in vericrypt.cpp, util.hpp, BGV.hpp (encoding at log q bits, `mpz_mod_ui`, centring) |
| 2 | Ballot proof | unchanged protocol at the new q; all existing ballot tests |
| 3 | Threshold | port lvm's dealer, key-share commitments, partial decryptions, `dlin_*` and `pibnd` (DEC) to this tree; combining; tests: wrong partial decryption, noise out of bounds, proof moved to another trustee |
| 4 | Measure | 1000 votes on alice next to `election`; BENCHMARKS.md, labelled as our variant |

## Pre-existing issues seen, not fixed here

- `verifiable-decryption-BGV`'s rejection sampling draws from `rand()` and
  takes the largest column norm of S C rather than the whole matrix's (helper.cpp).
