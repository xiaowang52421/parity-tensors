"""Small diagonal by trial division, and the independent binary coding test."""
from itertools import product
from math import isqrt


def prime(n):
    return n >= 2 and all(n % p != 0 for p in range(2, isqrt(n) + 1))


assert __debug__
N, M = 268435456, 240
m, n, r = [241, 251, 257], [263, 269, 281], [1699, 1581, 1571]
assert all(len(set(row)) == 3 for row in (m, n, r))
assert all(prime(v) and 5 * M < 5 * v <= 6 * M for v in m + n)
assert all(10 * N < 30 * M**2 * v <= 11 * N for v in r)
diagonal = []
for i, j, k in product(range(3), repeat=3):
    p = N - m[i] * n[j] * r[k]
    assert prime(p) == (i == j == k)
    if i == j == k:
        diagonal.append(p)
assert diagonal == [160747739, 161687917, 154982549]
words = list(product(range(2), repeat=3))
for i, j, k in product(words, repeat=3):
    assert any(sum(col) in (1, 2) for col in zip(i, j, k)) == (not i == j == k)
print('checked 27 reflections and 512 word triples', diagonal)
