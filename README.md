# Divisor Sum Sprint — Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/bede328/divisor-sprint-sigma/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/bede328/divisor-sprint-sigma/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty **Divisor Sum Sprint: Fastest Python**.

## What it does

`main.py` (Python 3.13, standard library only) computes the divisor sum
`sigma(X)` for up to 128 integers `X` with `2 <= X < 2^62`, printing one
`sigma(X)` per line in input order.

Pipeline, tuned for CPU time on primes, semiprimes, prime powers, and
smooth numbers:

1. Primorial-gcd strip of small primes (< 1000) and a square check.
2. Deterministic Miller-Rabin primality test (valid for all `X < 2^62`).
3. Short Fermat probe for close-factor products.
4. Capped Pollard-Brent factorization (batch gcd).
5. Grouped Pollard p-1 (stage 1, chunked, modulus product) for the hard
   remainders, then full Pollard-Brent with fresh constants as fallback.
6. Exact `sigma(X)` from the prime factorization:
   product over `p^e || X` of `(p^(e+1) - 1) / (p - 1)`.

Duplicate inputs are cached, and startup/IO overhead is kept minimal.
The program is fully deterministic.

## Input / output

Input format: first line `N` (1–128), followed by `N` integers, one per
line. Output: `N` lines, `sigma(X)` for each input, in order.

Two IO modes:

- **File mode (judge):** if `/input/` contains a `<id>.in` file, the
  program reads `/input/<id>.in` and writes the answers to
  `/output/<id>.out`.
- **Stdin/stdout mode:** otherwise it reads stdin and writes to stdout.

## How to run

```sh
printf '3\n2\n6\n28\n' | python3 main.py
# 3
# 12
# 56
```

No dependencies beyond the Python 3.13 standard library.

## License

0BSD — see [LICENSE](LICENSE).
