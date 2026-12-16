# Divisor Sum Sprint: Fastest Python

![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shubings/makefun-divisor-sum-20261216/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/shubings/makefun-divisor-sum-20261216/reward.svg)

Competition: [the bounty page](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fast Python solver for the sum of all positive divisors sigma(X) of up to 128 integers below 2^62. It strips small prime factors, proves primality with a deterministic Miller-Rabin base set for 64-bit integers, and splits hard composites with Brent's Pollard rho (gcd batching, deterministic restarts), caching repeated inputs. Reads `/input/<id>.in`, writes `/output/<id>.out`.

## Run

```bash
python3 main.py

The grader runs `main.py` with the case in `/input/<id>.in` and reads `/output/<id>.out`; locally it falls back to stdin/stdout.
```
