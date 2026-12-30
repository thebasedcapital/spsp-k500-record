**Title:** New Certified Record: Strong Carmichael Pseudoprime to the First 500 Prime Bases (4,584 digits, ECPP-certified)

I constructed and deterministically certified a **4,584-digit (15,227-bit)** 3-prime Strong Carmichael Pseudoprime $n = p_1 p_2 p_3$ that passes the Miller–Rabin strong probable prime test for the **first 500 consecutive prime bases (`2` through `3,571`)** and **all 3,579 consecutive integer bases (`2` through `3,580`)**, first failing at `3,581`.

This improves on Yu. F. Boltnev's (2025) record of 352 consecutive prime bases (through `2,377`, `3,055` digits) by **+148 prime bases** and **+1,210 consecutive integer bases**.

### Construction & Search
- Family: $p_1 = 1 + t$, $p_2 = 1 + 5t$, $p_3 = 1 + 29t$ with $t \equiv 6 \pmod 8$, $t \equiv 0 \pmod{15}$, $t \equiv 22 \pmod{29}$, and CRT quadratic reciprocity matching across all odd primes $7 \le q \le 3{,}571$ ($q \ne 29$).
- CRT modulus: $\log_2 M = 5{,}051$ bits (`1,521` digits).
- Search: 10-core Apple M4 Mac mini, C + GMP 6.3.0 with a $5 \times 10^7$ segmented sieve (`3,000,634` primes), sustaining `450 mpz_powm/s`. Hit at $m = 6{,}513{,}325$ in `1,125.88 s` (`1,258.33 s` total with direct 500-prime GMP verification).

### Deterministic Primality Certification (FastECPP)
All three factors were proven prime using Andreas Enge's **CM 0.4.4** (`ecpp-mpi` with FLINT 3.6.0, PARI 2.19.1, MPFR 4.2.2, MPC 1.4.1, MPFRCX 0.6.3) in `22m 21s` total and verified with `ecpp-check`:

- `p1` (`1,528` digits, `5,074` bits): **88** ECPP steps, $\max |D| = 16{,}209{,}172$ (`145270564830...587756593361511`)
- `p2` (`1,528` digits, `5,076` bits): **97** ECPP steps, $\max |D| = 16{,}105{,}640$ (`726352824152...2938782966807551`)
- `p3` (`1,529` digits, `5,078` bits): **90** ECPP steps, $\max |D| = 16{,}525{,}652$ (`421284638008...7044941207483791`)
- `n` (`4,584` digits, `15,227` bits): `444529797416...0211276512485751`

### Full Archive & Certificates
- GitHub / Zenodo archive (full decimal numbers, CM & Primo ECPP certificates, C source, standalone Python verifier, SHA-256 manifest): `https://github.com/thebasedcapital/spsp-k500-record`
- FactorDB links: https://factordb.com/index.php?id=1100000016707962383 (n, FF); p1 https://factordb.com/index.php?id=1100000016707952177, p2 https://factordb.com/index.php?id=1100000016707953718, p3 https://factordb.com/index.php?id=1100000016707954146 (all P)

Independent verification is very welcome!
