# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fulede9394/makefun-factor-128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fulede9394/makefun-factor-128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` reads the sole `.in` file from the input directory
(`MAKEFUN_INPUT_DIR`, falling back to `/input`): N (1–128) followed by
N integers below 2^62. It writes the matching `.out` file with each
number's prime factors in non-decreasing order, single-space separated.

Approach, per number:

1. Small factors are stripped with primorial-chunk gcds — primes up to
   1000 are grouped so each chunk's product stays under 2^62, and one
   `gcd` per chunk decides whether any of its primes can divide the
   number, skipping whole chunks at C speed.
2. Primality uses the deterministic Miller-Rabin base set for < 2^64,
   so large primes exit without any rho work.
3. Perfect squares are peeled with `isqrt`, so prime squares never
   reach rho.
4. Remaining composites split with Brent's Pollard rho, batching 128
   steps per gcd, retrying with the next polynomial constant on the
   rare unlucky cycle.

Run: `python3 main.py`
