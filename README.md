# Crack 128 Big Numbers

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/htyo00/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/htyo00/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast exact prime factorisation of up to 128 integers below 2^62 in Python 3.13: small factors below 1000 stripped by one gcd against their primorial (factoring that gcd names the distinct small primes), square and cube checks, deterministic Miller-Rabin tiered by size (bases 2, 7, 61 below 2^32; five prime bases below 2,152,302,898,747; the seven-base set above it), and Pollard's rho with Brent's cycle search, gcd batched every 64 steps and the batch product reduced only every fourth step, for what remains. Repeated inputs are cached. Reads `/input/<id>.in`, writes `/output/<id>.out`, factors in non-decreasing order. Built for https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb
