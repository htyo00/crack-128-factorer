# Crack 128 Big Numbers

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/htyo00/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/htyo00/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast exact prime factorisation of up to 128 integers below 2^62 in Python 3.13: small factors below 1000 stripped by primorial-gcd chunks (one gcd per chunk of primes whose product fits in 62 bits, trial division only inside a chunk that hits), deterministic Miller-Rabin for 64-bit integers (five prime bases below 2,152,302,898,747, the seven-base set above it), a square check, and Pollard's rho with Brent's cycle search and gcd batched every 128 steps for what remains. Repeated inputs are cached. Reads `/input/<id>.in`, writes `/output/<id>.out`, factors in non-decreasing order. Built for https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb
