# divisor-sum-sprint-20261217

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/jay8824188241-afk/divisor-sum-sprint-20261217/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/jay8824188241-afk/divisor-sum-sprint-20261217/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

**Divisor Sum Sprint** — exact sigma(X), the sum of all positive divisors, for up to 128 integers below 2^62, as fast as Python allows. Small factors are stripped in batches (the primes below 1000 are packed into chunk products under 2^62, so one gcd per chunk replaces a walk over every prime), leftover perfect squares are split by integer square root instead of Pollard's rho, primality is decided by the seven Miller-Rabin bases exact below 2^64 (strong pseudoprimes and Carmichael numbers included), and remaining composites get a short Fermat probe for close factor pairs followed by Pollard's rho in Brent's form with differences batched 256 steps between gcds and a fresh polynomial constant whenever a cycle closes without a factor. Sigma is assembled from prime exponents in exact integer arithmetic, so answers past 2^64 stay exact. The program reads `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`), one answer per line.

## Run it

```sh
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=d1n6bjq8&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
