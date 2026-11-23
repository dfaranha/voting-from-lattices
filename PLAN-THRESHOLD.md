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
  E_j, a commitment [[E_j]], a linear proof (`dlin_*`, Pi_LIN) and an
  **exact** bound proof on E_j: ntru_voting_impl's `PISMALL_DEC` relation
  (E_j + B in ND base-3 digits with a closing weight, so exactly [-B, B]) on
  lattice-verifiable-mixnet's PiSMALL engine, which already runs on
  `zq::poly<4096>` over one large prime. Not lvm's `pibnd` (`-DPIBND_DEC`):
  it is relaxed, B-hat = sqrt(2N) * 0.954 B N sqrt(NTI tau / 2), and its slack
  enters q multiplied by p. lvm's p is 2; here p ~ 2^23.3, and even at tau = 1
  B_DDec = 2 p xi B-hat ~ 2^100.8, so q ~ 2^102, past what N = 4096 holds. The paper's own decryption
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
  q = 2^80 - 196607 = 1208925819614629174509569, 2^16 | q - 1, ~142 bits
  (rough core-SVP, ternary secret and noise, m = N).

## Final parameters (Phase 0, 2026-11-22)

- Tally noise: Hoeffding over NV (2N + 1) independent terms in [-1, 1] and a
  union bound over N coefficients at 2^-128: ||e||_inf <= 40019 (2^15.29)
  at NV = 1000. B_Dec = p 40019 + NV LC ~ 2^38.54.
- B_Drown = floor(2^40 B_Dec / (p xi_2)) = 11000338985479701 (2^53.29) at
  NV = 1000, LC = 1; ND = 35 digits.
- Correctness and soundness, B_Dec + p xi_2 B_Drown <= (q - 1)/2: q must
  exceed 2^79.54; 2^80 - 196607 clears it by 0.46 bits, for NV up to about
  1900 (2^80.04 at NV = 2000). The code derives B_Drown from NV and LC and
  checks this at compile time.
- Ballot proof at the new q: BDLOP hiding, rank-1 MLWE with ternary secret
  and errors, 142.1 bits whatever the number of samples (1 to 40 N);
  binding, MSIS of height MU = 1 at the same infinity bound (~2^33), only
  harder than at 2^62; a challenge difference fails to be invertible with
  probability about d / q = 2^-68 (2^-50 today). The protocol and its
  rejection sampling (delta_1, beta_1) do not depend on q; its uniform
  elements are published at 80 bits instead of 62.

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
| 3 | Threshold (**done** 2026-11-23) | port lvm's dealer, key-share commitments, partial decryptions, `dlin_*` and the exact bound (ntru's `PISMALL_DEC` on lvm's PiSMALL, not `pibnd`) to this tree; combining; tests: wrong partial decryption, noise out of bounds, proof moved to another trustee. Done in `cumulative_voting/trustees/` (`threshold.h`): TAU = 2 (TAU = 1 is unsupported by the engine), AEX_NR = 3, bounds from NV and LC in `include/sizes.hpp`; `election` 23 checks; about 10.2 MiB a trustee, nearly all the bound proof (V = WIDTH + ND = 36 at NV = 4) |
| 4 | Measure | **Done 2026-11-23**, 1000 votes on alice, 23 of 23 checks each. Worst-case B_Dec at lvm's q = 2^88 - 25 2^16 + 1 (`8367e94`, run as `5b03136`, the same tree; the like-for-like run): 41 min 7 s; voter 1531 ms, board 904 ms, ballot 935.0 KiB; each trustee 2.38 s / 0.79 s, 13 917.3 KiB; 991 KiB a vote against 782 for `election`. Tail bound at q = 2^80 - 196607 (`d9b097d`): 37 min 27 s, 929 KiB a vote. In ~/projects/mixnets/BENCHMARKS.md, labelled as our variant |

## Pre-existing issues seen, not fixed here

- `verifiable-decryption-BGV`'s rejection sampling draws from `rand()` and
  takes the largest column norm of S C rather than the whole matrix's (helper.cpp).
