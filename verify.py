#!/usr/bin/env python3
"""
Standalone, zero-dependency verifier for the K=500 Strong Carmichael Pseudoprime.

Checks:
  1. Exact factorization n = p1 * p2 * p3 with distinct factors in the (1, 5, 29) family.
  2. Korselt's Carmichael criterion: (p_i - 1) | (n - 1) for i = 1, 2, 3.
  3. Probabilistic Miller-Rabin primality sanity check on p1, p2, p3
     (deterministic primality is certified separately by ECPP in certs/).
  4. Algebraic strong-pseudoprime proof for ALL integer bases 2 <= a <= 3580:
       - p_i == 7 (mod 8) => v_2(p_i - 1) = 1 and v_2(n - 1) = 1, so d = (n - 1)/2 is odd.
       - (p_i - 1)/2 divides d with odd quotient, so a^d == (a / p_i) (mod p_i).
       - Exact Jacobi symbol equality (q / p1) == (q / p2) == (q / p3) in {+1, -1}
         for every prime q <= 3571 (first 500 primes), which by complete multiplicativity
         implies a^d == +-1 (mod n) for every integer 2 <= a <= 3580.
  5. Direct modular exponentiation pow(a, d, n) checks on boundary bases
     (or all 500 prime bases when run with --all-direct).
"""

import argparse
import re
import sys
import time
from pathlib import Path

sys.set_int_max_str_digits(20000)


def is_spsp(n: int, a: int) -> bool:
    if n % a == 0:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(s - 1):
        x = (x * x) % n
        if x == n - 1:
            return True
    return False


def jacobi(a: int, n: int) -> int:
    a %= n
    t = 1
    while a != 0:
        while (a & 1) == 0:
            a >>= 1
            if (n & 7) in (3, 5):
                t = -t
        a, n = n, a
        if (a & 3) == 3 and (n & 3) == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def primes_up_to(limit: int) -> list[int]:
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return [i for i, ok in enumerate(sieve) if ok]


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify the K=500 Strong Carmichael Pseudoprime.")
    parser.add_argument(
        "--file",
        type=Path,
        default=Path(__file__).resolve().parent / "spsp_500_record.txt",
        help="Path to spsp_500_record.txt",
    )
    parser.add_argument(
        "--all-direct",
        action="store_true",
        help="Run direct pow(a, d, n) Miller-Rabin checks for all 500 primes (slower in pure Python).",
    )
    args = parser.parse_args()

    t0 = time.time()
    text = args.file.read_text(encoding="utf-8")
    data = {}
    for k in ("p1", "p2", "p3", "n"):
        m = re.search(rf"^{k}\s*=\s*([0-9]+)", text, re.M)
        if not m:
            raise ValueError(f"Missing {k} in {args.file}")
        data[k] = int(m.group(1))

    p1, p2, p3, n = data["p1"], data["p2"], data["p3"], data["n"]

    # 1. Exact product and family structure
    assert p1 * p2 * p3 == n, "Product mismatch: p1 * p2 * p3 != n"
    assert len({p1, p2, p3}) == 3, "Factors are not distinct"
    assert (p2 - 1) == 5 * (p1 - 1), "p2 - 1 != 5 * (p1 - 1)"
    assert (p3 - 1) == 29 * (p1 - 1), "p3 - 1 != 29 * (p1 - 1)"

    # 2. Korselt's Carmichael criterion
    for name, p in (("p1", p1), ("p2", p2), ("p3", p3)):
        assert (n - 1) % (p - 1) == 0, f"Korselt failed for {name}"

    # 3. Miller-Rabin sanity check on p1, p2, p3
    mr_bases = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    for name, p in (("p1", p1), ("p2", p2), ("p3", p3)):
        assert all(is_spsp(p, a) for a in mr_bases), f"{name} failed MR primality sanity check"
    print(
        f"[OK] Structure, Korselt, and 12-base MR on factors "
        f"(p1={len(str(p1))}d, p2={len(str(p2))}d, p3={len(str(p3))}d, n={len(str(n))}d / {n.bit_length()}b) "
        f"in {time.time() - t0:.2f}s"
    )

    # 4. Exact algebraic spsp verification via Jacobi symbols + 2-adic valuation
    assert (n - 1) % 2 == 0 and ((n - 1) // 2) % 2 == 1, "Expected v_2(n - 1) = 1"
    d = (n - 1) // 2
    for p in (p1, p2, p3):
        assert p % 8 == 7, "Expected p_i == 7 (mod 8)"
        q_div, rem = divmod(d, (p - 1) // 2)
        assert rem == 0 and (q_div & 1) == 1, "Expected odd quotient d / ((p_i - 1)/2)"

    primes = primes_up_to(3700)
    passed_primes = 0
    first_fail = None
    for q in primes:
        s1, s2, s3 = jacobi(q, p1), jacobi(q, p2), jacobi(q, p3)
        if s1 != 0 and s1 == s2 == s3:
            passed_primes += 1
        else:
            first_fail = q
            break

    assert passed_primes == 500 and primes[passed_primes - 1] == 3571 and first_fail == 3581
    print(
        f"[OK] Algebraic Jacobi proof: passes first {passed_primes} consecutive prime bases "
        f"(2..{primes[passed_primes - 1]}) and all {first_fail - 2} consecutive integer bases "
        f"(2..{first_fail - 1}); first failing base = {first_fail}."
    )

    # 5. Direct mod-n Miller-Rabin verification
    t1 = time.time()
    direct_bases = primes[:500] if args.all_direct else [2, 3571, 3580]
    for a in direct_bases:
        assert is_spsp(n, a), f"Direct spsp(n, {a}) failed"
    assert not is_spsp(n, first_fail), f"Unexpectedly passed spsp(n, {first_fail})"
    print(
        f"[OK] Direct mod-n Miller-Rabin checks passed ({len(direct_bases)} pass bases + fail at {first_fail}) "
        f"in {time.time() - t1:.2f}s."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
