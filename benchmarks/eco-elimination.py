"""Bounded rational projection of the reciprocal-factor components of Eco."""

import hashlib
import json
import math
import time
from flint import fmpz, nmod_poly

LIMIT = 2048


def primes():
    n = 1_000_000_007
    while True:
        if fmpz(n).is_prime():
            yield n
        n += 2


def components(s, p):
    # beta roots of z^d+2 z^(d-1)+...+s. Newton sums give the exterior
    # powers of C^2 without building a splitting field or a dense compound.
    d = s - 1
    dims = [math.comb(d, k) for k in range(d + 1)]
    H = max(dims)
    tr = [d]
    for i in range(1, 2 * H * d + 2):
        total = sum((j + 1) * tr[i - j] for j in range(1, min(d, i - 1) + 1))
        if i <= d:
            total += i * (i + 1)
        tr.append(-total % p)
    negative = (-(s - 1) * pow(s, -1, p)) % p
    inv = [0] + [pow(i, -1, p) for i in range(1, H + 1)]
    power_sums = [[] for _ in dims]
    mixed = [[] for _ in dims]
    for h in range(H + 1):
        e = [1]
        for k in range(1, d + 1):
            e.append(
                sum((-1) ** (j - 1) * e[k - j] * tr[2 * h * j] for j in range(1, k + 1))
                * inv[k]
                % p
            )
        for k, D in enumerate(dims):
            if h > D:
                continue
            sign = (-1) ** h
            power_sums[k].append(sign * e[k] % p)
            # a_1=1+sum_selected(beta-beta^-1).
            if h < D:
                mix = e[k] + sum(
                    (-1) ** (j - 1)
                    * e[k - j]
                    * (tr[2 * h * j + 1] - (tr[2 * h * j - 1] if h else negative))
                    for j in range(1, k + 1)
                )
                mixed[k].append(sign * mix % p)
    result = []
    for k, D in enumerate(dims):
        coeff = [1]
        for i in range(1, D + 1):
            coeff.append(
                -sum(coeff[i - j] * power_sums[k][j] for j in range(1, i + 1))
                * inv[i]
                % p
            )
        # Descending coefficients of s * numerator of trace(a_1/(T-t)).
        num = [
            s * sum(coeff[j] * mixed[k][i - j] for j in range(i + 1)) % p
            for i in range(D)
        ]
        result.append((coeff, num))
    return result


def invert_probe(M):
    # Try converting a rational-function coordinate into a polynomial chart.
    # Primitive pseudo-remainders expose coefficient growth before cofactors.
    a, b = M, [v * (len(M) - 1 - i) for i, v in enumerate(M[:-1])]
    steps = 0
    peak = 0

    def bounded_product(x, y):
        low = abs(x).bit_length() + abs(y).bit_length() - 1 if x and y else 0
        if low > LIMIT:
            raise OverflowError(low)
        if y and abs(x) > ((1 << LIMIT) - 1) // abs(y):
            raise OverflowError(LIMIT + 1)
        return x * y

    try:
        while len(b) > 1:
            while len(a) >= len(b):
                u, v = a[0], b[0]
                g = math.gcd(u, v)
                u //= g
                v //= g
                out = []
                for i, x in enumerate(a):
                    l = bounded_product(x, v)
                    r = bounded_product(b[i], u) if i < len(b) else 0
                    if ((l < 0 < r) or (r < 0 < l)) and abs(l) > (1 << LIMIT) - 1 - abs(
                        r
                    ):
                        raise OverflowError(LIMIT + 1)
                    out.append(l - r)
                while out and out[0] == 0:
                    out.pop(0)
                den = math.gcd(*out) if out else 1
                a = [z // den for z in out]
                peak = max(peak, max((abs(z).bit_length() for z in a), default=0))
            a, b = b, a
            steps += 1
        return dict(
            stage="derivative coprime; polynomial coordinate conversion not replayed",
            steps=steps,
            peakBits=peak,
        )
    except OverflowError as e:
        return dict(
            stage="primitive Euclidean conversion stopped before coefficient product",
            steps=steps,
            peakBits=peak,
            nextProductLowerBoundBits=e.args[0],
        )


def bounded_rational(v, m):
    bound = math.isqrt((m - 1) // 2)
    a, b, c, d = m, v, 0, 1
    while b > bound:
        q = a // b
        a, b, c, d = b, a - q * b, d, c - q * d
    if not d or abs(d) > bound or math.gcd(b, d) != 1 or math.gcd(d, m) != 1:
        return None
    return (b, d) if d > 0 else (-b, -d)


def modular_coordinate(M, N, s):
    # Recover the coordinate in Q[T]/M from N/(s*M'). Moduli are capped
    # before each CRT update; a finite-field inverse alone is a proposal.
    D = len(M) - 1
    values = [0] * D
    modulus = 1
    used = 0
    candidate = None
    for p in primes():
        f = nmod_poly(list(reversed(M)), p)
        g = nmod_poly(list(reversed(N)), p)
        if f.gcd(f.derivative()).degree() != 0:
            continue
        _, inverse, _ = (s * f.derivative()).xgcd(f)
        row = (g * inverse) % f
        coeff = [int(row[j]) for j in range(D)]
        if candidate and all(
            (v * b - a) % p == 0 for v, (a, b) in zip(coeff, candidate)
        ):
            common = 1
            for _, b in candidate:
                factor = b // math.gcd(b, common)
                if factor > ((1 << LIMIT) - 1) // common:
                    return dict(
                        stage="proposed coordinate; common denominator exceeds coefficient budget",
                        crtBits=modulus.bit_length(),
                    )
                common *= factor
            # At every algebraic-integer root t of M, |t|<=s^2.
            # Clearing the common denominator gives an algebraic integer.
            # If it vanishes mod enough good primes its quotient by their
            # product has all conjugates strictly smaller than one.
            root_bits = (s * s).bit_length()
            coord_bits = (
                common.bit_length()
                + max(abs(a).bit_length() for a, _ in candidate)
                + D.bit_length()
                + (D - 1) * root_bits
            )
            deriv_bits = D.bit_length() + (D - 1) * (2 * s * s).bit_length()
            n_bits = (
                common.bit_length()
                + max(abs(a).bit_length() for a in N)
                + D.bit_length()
                + (D - 1) * root_bits
            )
            required = max(s.bit_length() + coord_bits + deriv_bits, n_bits) + 1
            bits = 0
            prime_count = 0
            for q in primes():
                if common % q == 0:
                    continue
                mm = nmod_poly(list(reversed(M)), q)
                nn = nmod_poly(list(reversed(N)), q)
                xx = nmod_poly([a * pow(b, -1, q) % q for a, b in candidate], q)
                if (s * mm.derivative() * xx - nn) % mm:
                    break
                bits += q.bit_length() - 1
                prime_count += 1
                if bits > required:
                    return dict(
                        stage="middle-component x0 polynomial certified by a conjugate bound",
                        crtBits=modulus.bit_length(),
                        coordinateDenominatorBits=common.bit_length(),
                        proofPrimes=prime_count,
                        proofLowerBoundBits=bits,
                        requiredBits=required,
                    )
            candidate = None
        if modulus > ((1 << LIMIT) - 1) // p:
            break
        inv = pow(modulus, -1, p)
        for j in range(D):
            values[j] += modulus * (((coeff[j] - values[j] % p) * inv) % p)
        modulus *= p
        used += 1
        if used % 4 == 0:
            lifted = [bounded_rational(v, modulus) for v in values]
            candidate = lifted if all(lifted) else None
    missing = sum(bounded_rational(v, modulus) is None for v in values)
    return dict(
        stage="bounded coordinate lift exhausted",
        primes=used,
        crtBits=modulus.bit_length(),
        missing=missing,
        coefficientHeightLowerBoundBits=math.isqrt((modulus - 1) // 2).bit_length()
        if missing
        else None,
    )


def audit(case, s):
    start = time.monotonic()
    d = s - 1
    dims = [math.comb(d, k) for k in range(d + 1)]
    # Enestrom-Kakeya gives 1 < |beta| <= 2. Their product in absolute
    # value is s, so each subset product squared has modulus at most s^2.
    # a_1 is a sum of the s reciprocal-or-original roots of A, incl. 1.
    bound = max(D * s * (1 + 2 * d) * (1 + s * s) ** (D - 1) for D in dims)
    bound = max(bound, (1 + s * s) ** max(dims))
    assert bound.bit_length() + 32 < LIMIT
    accum = None
    modulus = 1
    count = 0
    separating = None
    for p in primes():
        rows = components(s, p)
        if separating is None:
            product = nmod_poly([1], p)
            for coeff, _ in rows:
                product *= nmod_poly(list(reversed(coeff)), p)
            if product.gcd(product.derivative()).degree() == 0:
                separating = p
        if accum is None:
            accum = [([0] * len(c), [0] * len(n)) for c, n in rows]
        im = pow(modulus, -1, p)
        for pair, prev in zip(rows, accum):
            for new, old in zip(pair, prev):
                for i, v in enumerate(new):
                    old[i] += modulus * (((v - old[i] % p) * im) % p)
        modulus *= p
        count += 1
        if modulus > 2 * bound:
            break
        if time.monotonic() - start > 115:
            raise TimeoutError("projection exceeded the 120-second case budget")
    assert separating
    exact = [
        [[v if v <= modulus // 2 else v - modulus for v in arr] for arr in pair]
        for pair in accum
    ]
    assert all(abs(v) <= bound for pair in exact for arr in pair for v in arr)
    middle = exact[d // 2]
    M, N = middle
    return dict(
        case=case,
        method="reciprocal factorization and rational projection by exterior power traces",
        componentDegrees=dims,
        separatingPrime=separating,
        points=sum(dims),
        primes=count,
        crtBits=modulus.bit_length(),
        heightBoundBits=bound.bit_length(),
        coefficientBits=max(
            abs(v).bit_length() for pair in exact for arr in pair for v in arr
        ),
        exactProjectionSha256=hashlib.sha256(
            json.dumps(exact, separators=(",", ":")).encode()
        ).hexdigest(),
        middleChart=invert_probe(M),
        modularCoordinate=modular_coordinate(M, N, s),
        elapsedMs=round(1000 * (time.monotonic() - start)),
    )


if __name__ == "__main__":
    for case, s in [("G21", 9), ("G36", 10), ("G37", 11)]:
        print(json.dumps(audit(case, s), separators=(",", ":")), flush=True)
