"""One-variable harmonic polylogarithms with indices 0,1 and a terminal 1."""

from flint import acb, arb


def value(word, z):
    if not word or word[-1] != 1 or any(n not in (0, 1) for n in word):
        raise ValueError("unsupported harmonic polylogarithm word")
    r = abs(z).abs_upper()
    if not r < 1:
        raise ValueError("outside harmonic polylogarithm disk")
    R = (1 + r) / 2
    # Positive Taylor coefficients and H_w(R) <= (1-R)^(-len(w)).
    N = 32
    while N <= 4096:
        tail = (r / R) ** (N + 1) / (1 - R) ** len(word)
        if tail < arb("1e-30"):
            break
        N *= 2
    else:
        raise ValueError("harmonic polylogarithm series budget")
    coefficients = [arb(1)] + [arb(0)] * N
    for letter in reversed(word):
        next_coefficients = [arb(0)]
        prefix = arb(0)
        for n in range(1, N + 1):
            prefix += coefficients[n - 1]
            next_coefficients.append((prefix if letter == 1 else coefficients[n]) / n)
        coefficients = next_coefficients
    result = acb(0)
    for c in reversed(coefficients):
        result = result * z + c
    return result + acb(arb(0, tail), arb(0, tail))
