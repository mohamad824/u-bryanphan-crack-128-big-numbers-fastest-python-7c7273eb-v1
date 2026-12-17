[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/mohamad824/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-v1/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/mohamad824/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-v1/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Primorial-GCD + Pollard-Brent Factorer

Factors up to 128 integers below 2^62, one line of prime factors per
number, in non-decreasing order with multiplicity.

How it stays fast in pure Python:

- One `gcd` against the primorial of the primes below 1000 strips every
  small factor at once; the gcd itself names which primes to divide out.
- A leftover below 1009^2 is prime by construction, and perfect-square /
  perfect-cube checks dispose of prime powers without a search.
- Primality is decided by deterministic Miller-Rabin with base sets proven
  for the candidate's size (the seven-base set proven below 2^64 at the
  top), so strong pseudoprimes and Carmichael numbers are still split.
- Remaining composites fall to Pollard's rho with Brent cycle search and
  a batched gcd every 64 steps, from fixed seeds: fully deterministic.

Reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`)
and writes the matching `.out` in `$MAKEFUN_OUTPUT_DIR` (default
`/output`). Standard library only; run as `python3 -P -s main.py`.
