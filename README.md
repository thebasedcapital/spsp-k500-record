> **Moved to [thebasedcapital/math/spsp-k500-record](https://github.com/thebasedcapital/math/tree/main/spsp-k500-record).**
> This standalone repository is archived for historical links and citations. All active files, releases, and future math work live in [`thebasedcapital/math`](https://github.com/thebasedcapital/math).

# A Certified Strong Carmichael Pseudoprime to the First 500 Prime Bases

This archive contains a deterministically certified **4,584-digit (`15,227`-bit)** 3-prime Strong Carmichael Pseudoprime $n = p_1 p_2 p_3$ that passes the Miller–Rabin strong probable prime test for the **first 500 consecutive prime bases (`2` through `3,571`)** and **all 3,579 consecutive integer bases (`2` through `3,580`)**, first failing at base `3,581`.

This improves on Yu. F. Boltnev's (2025) record of 352 consecutive prime bases (through `2,377`, `3,055` digits) by **+148 prime bases** and **+1,210 consecutive integer bases**.

## Summary of the Number

Constructed in the Erdős–Arnault $(1, 5, 29)$ Carmichael family ($p_1 = 1 + t$, $p_2 = 1 + 5t$, $p_3 = 1 + 29t$ with $t = m \cdot M + t_0$, $m = 6{,}513{,}325$, $\log_2 M = 5{,}051$ bits):

| Factor | Decimal Digits | Bit Length | ECPP Steps | Max $\|D\|$ | Prefix ... Suffix |
| :--- | :---: | :---: | :---: | :---: | :--- |
| $p_1$ | 1,528 | 5,074 | 88 | 16,209,172 | `145270564830...587756593361511` |
| $p_2$ | 1,528 | 5,076 | 97 | 16,105,640 | `726352824152...2938782966807551` |
| $p_3$ | 1,529 | 5,078 | 90 | 16,525,652 | `421284638008...7044941207483791` |
| $n = p_1 p_2 p_3$ | 4,584 | 15,227 | — | — | `444529797416...0211276512485751` |

- **Search runtime:** `1,125.88 s` to find (`1,258.33 s` including direct GMP verification across all 500 prime bases) on a 10-core Apple M4 Mac mini (`450 mpz_powm/s`, $5 \times 10^7$ segmented sieve).
- **Deterministic primality certification:** FastECPP via Andreas Enge's **CM 0.4.4** (`ecpp-mpi` with FLINT 3.6.0, PARI 2.19.1, MPFR 4.2.2, MPC 1.4.1, MPFRCX 0.6.3) completed all three proofs in `22m 21s` (`1,341 s`), and each certificate independently passed `ecpp-check`.

## Archive Contents

- `spsp_500_record.txt` — Full decimal representations of `p1`, `p2`, `p3`, and `n`.
- `certs/p{1,2,3}_cert.txt` — Deterministic ECPP primality certificates in CM / PARI-GP format.
- `certs/p{1,2,3}_cert.txt.primo` — Deterministic ECPP primality certificates in Primo format (compatible with Primo and FactorDB).
- `src/spsp_m4_500.c` — Multi-threaded C/GMP search and verification source code.
- `verify.py` — Zero-dependency Python 3 verifier for the factorization, Korselt criterion, Jacobi symbol proof across all 500 primes (`2..3571`), and direct modular exponentiation checks.
- `paper/arxiv_draft.tex` — Draft LaTeX note for arXiv (`math.NT`).
- `paper/mersenneforum_post.md` — Draft community announcement.
- `SHA256SUMS.txt` — SHA-256 checksums for all release files.

## Independent Verification

1. **Verify the pseudoprime properties (Python 3, zero external dependencies):**
   ```bash
   python3 verify.py
   ```
   (Pass `--all-direct` to run direct `pow(a, d, n)` on all 500 prime bases in pure Python.)

2. **Verify the deterministic primality certificates:**
   - With CM 0.4.4:
     ```bash
     ecpp-check -f certs/p1_cert.txt
     ecpp-check -f certs/p2_cert.txt
     ecpp-check -f certs/p3_cert.txt
     ```
   - Or upload `certs/p{1,2,3}_cert.txt.primo` to [FactorDB](https://factordb.com/) or verify locally with Primo.

3. **Verify file integrity:**
   ```bash
   shasum -a 256 -c SHA256SUMS.txt
   ```

## Live records

- FactorDB: n (FF) https://factordb.com/index.php?id=1100000016707962383 ; p1 https://factordb.com/index.php?id=1100000016707952177 ; p2 https://factordb.com/index.php?id=1100000016707953718 ; p3 https://factordb.com/index.php?id=1100000016707954146 (all proven prime via the Primo certificates)

- Zenodo DOI: https://doi.org/10.5281/zenodo.25775521 (record https://zenodo.org/records/25775521)

- Formal proof (Lean, from first principles): https://github.com/thebasedcapital/spsp-k500-lean (v1.0.0 release: https://github.com/thebasedcapital/spsp-k500-lean/releases/tag/v1.0.0)
