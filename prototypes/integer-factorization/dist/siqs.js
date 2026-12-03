// Self-initializing multiple-polynomial quadratic sieve for small/medium semiprimes.
import { gcd, inverse, mod, nthRoot, power, primesTo } from "./math.js";
export const cpuSieve = (roots, length) => {
    const score = new Uint32Array(length);
    for (let j = 0; j < roots.length; j += 4) {
        const p = roots[j], r = roots[j + 1], s = roots[j + 2], weight = roots[j + 3];
        for (let i = r; i < length; i += p)
            score[i] += weight;
        if (s !== r)
            for (let i = s; i < length; i += p)
                score[i] += weight;
    }
    return score;
};
function pos(x, p) {
    return ((x % p) + p) % p;
}
function invSmall(a, p) {
    let x = 1, y = 0, b = p;
    while (b) {
        const q = Math.floor(a / b);
        [a, b] = [b, a - q * b];
        [x, y] = [y, x - q * y];
    }
    return pos(x, p);
}
function rootMod(n, p) {
    n %= p;
    if (n === 0n || p === 2n)
        return n;
    if (power(n, (p - 1n) / 2n, p) !== 1n)
        return;
    if (p % 4n === 3n)
        return power(n, (p + 1n) / 4n, p);
    let q = p - 1n, s = 0;
    while (!(q & 1n)) {
        q /= 2n;
        s++;
    }
    let z = 2n;
    while (power(z, (p - 1n) / 2n, p) === 1n)
        z++;
    let c = power(z, q, p), t = power(n, q, p), x = power(n, (q + 1n) / 2n, p);
    while (t !== 1n) {
        let i = 0, w = t;
        while (w !== 1n) {
            w = (w * w) % p;
            i++;
        }
        const b = power(c, 1n << BigInt(s - i - 1), p);
        x = (x * b) % p;
        c = (b * b) % p;
        t = (t * c) % p;
        s = i;
    }
    return x;
}
function multiplier(n) {
    let best = 1n, bestScore = -Infinity;
    const small = primesTo(100);
    for (const k of [
        1n,
        3n,
        5n,
        7n,
        11n,
        13n,
        15n,
        17n,
        19n,
        21n,
        23n,
        29n,
        31n,
        33n,
        35n,
        37n,
        39n,
        41n,
        43n,
        47n,
    ]) {
        const kn = k * n;
        let score = (kn % 8n === 1n ? 2 : kn % 8n === 5n ? 1 : 0) * Math.log(2) -
            Math.log(Number(k)) / 2;
        for (const p of small.slice(1)) {
            const b = BigInt(p);
            if (kn % b === 0n)
                score += Math.log(p) / p;
            else if (power(kn, (b - 1n) / 2n, b) === 1n)
                score += (2 * Math.log(p)) / p;
        }
        if (score > bestScore) {
            best = k;
            bestScore = score;
        }
    }
    return best;
}
export async function siqs(n, stats, sieve = cpuSieve, maxPolynomials = 16000) {
    const digits = n.toString().length, k = multiplier(n), kn = k * n;
    const bound = digits <= 32 ? 210 : digits <= 41 ? 550 : digits <= 51 ? 1500 : 3500;
    const half = digits <= 41 ? 16384 : digits <= 51 ? 32768 : 65536, length = 2 * half;
    const base = [], squareRoots = [];
    for (const p of primesTo(bound * 32)) {
        if (n % BigInt(p) === 0n)
            return BigInt(p);
        const r = rootMod(kn, BigInt(p));
        if (r === undefined)
            continue;
        base.push(p);
        squareRoots.push(Number(r));
        if (base.length >= bound)
            break;
    }
    const bigBase = base.map(BigInt), weights = base.map((p) => Math.round(8 * Math.log2(p)));
    const factorBits = base.map((_, i) => 1n << BigInt(i + 1));
    const target = Number(nthRoot(2n * kn, 2)) / half;
    const pieces = Math.max(2, Math.round(Math.log(target) / Math.log(base[Math.floor(base.length * 0.4)])));
    const ideal = target ** (1 / pieces);
    const eligible = base
        .map((p, i) => p >= Math.max(3, ideal * 0.5) && p <= ideal * 1.8 && squareRoots[i] !== 0
        ? i
        : -1)
        .filter((i) => i >= 0);
    if (eligible.length < pieces)
        return;
    let seed = 0x27ad43b9;
    function random() {
        seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
        return seed / 4294967296;
    }
    const seen = new Set();
    const pending = new Map(), relations = [];
    const pivots = new Map();
    // In each relation x² equals outside² times the indexed factors modulo n.
    // Eliminate their exponent parities over GF(2), tracking the source rows.
    function submit(rel) {
        let row = 0n;
        for (const idx of rel.indices)
            row ^= idx < 0 ? 1n : factorBits[idx];
        let mask = 1n << BigInt(relations.length);
        relations.push(rel);
        stats.relations++;
        while (row) {
            const bit = row & -row, pivot = pivots.get(bit);
            if (!pivot) {
                pivots.set(bit, { row, mask });
                return;
            }
            row ^= pivot.row;
            mask ^= pivot.mask;
        }
        const counts = new Uint32Array(base.length);
        let lhs = 1n, rhs = 1n;
        for (let i = 0; mask; i++, mask >>= 1n)
            if (mask & 1n) {
                const item = relations[i];
                lhs = (lhs * item.x) % n;
                rhs = (rhs * item.outside) % n;
                for (const j of item.indices)
                    if (j >= 0)
                        counts[j]++;
            }
        for (let j = 0; j < counts.length; j++)
            if (counts[j])
                rhs = (rhs * power(bigBase[j], BigInt(counts[j] / 2), n)) % n;
        if (mod(lhs * lhs - rhs * rhs, n) !== 0n)
            throw Error("Invalid congruence of squares");
        for (const d of [gcd(lhs - rhs, n), gcd(lhs + rhs, n)])
            if (d > 1n && d < n)
                return d;
    }
    const lpBound = BigInt(base.at(-1) * 60);
    const threshold = 8 *
        (Math.log2(Number(nthRoot(2n * kn, 2)) * half) -
            Math.log2(Number(lpBound)) -
            5);
    const roots = new Uint32Array(base.length * 4);
    for (let tries = 0; stats.polynomials < maxPolynomials && tries < maxPolynomials * 8; tries++) {
        const selected = new Set();
        while (selected.size < pieces)
            selected.add(eligible[Math.floor(random() * eligible.length)]);
        const ids = [...selected].sort((a, b) => a - b), key = ids.join(",");
        if (seen.has(key))
            continue;
        seen.add(key);
        const a = ids.reduce((v, j) => v * bigBase[j], 1n);
        if (Number(a) < target * 0.45 || Number(a) > target * 2.2)
            continue;
        // CRT builds b with b² ≡ kn mod a. Each choice of signs gives another
        // polynomial g(X) = aX² + 2bX + (b²-kn)/a for the same leading a.
        const crt = ids.map((j) => {
            const p = bigBase[j], ai = a / p;
            return ai * ((BigInt(squareRoots[j]) * inverse(ai, p)) % p);
        });
        const inverses = base.map((p, j) => invSmall(Number(a % bigBase[j]), p));
        for (let signs = 0; signs < 2 ** (pieces - 1) && stats.polynomials < maxPolynomials; signs++) {
            const b = mod(crt.reduce((v, t, i) => v + ((signs >> i) & 1 ? -t : t), 0n), a), c = (b * b - kn) / a;
            for (let j = 0; j < base.length; j++) {
                const p = base[j], bp = Number(b % bigBase[j]), inv = inverses[j];
                let r, s;
                if (!inv) {
                    r = pos(-Number(c % bigBase[j]) * invSmall((2 * bp) % p, p) + half, p);
                    s = r;
                }
                else {
                    r = pos((squareRoots[j] - bp) * inv + half, p);
                    s = pos((-squareRoots[j] - bp) * inv + half, p);
                }
                roots.set([p, r, s, weights[j]], 4 * j);
            }
            const start = performance.now(), score = await sieve(roots, length);
            stats.sieveMs += performance.now() - start;
            stats.polynomials++;
            const index = new Int32Array(length), positions = [], factors = [];
            for (let i = 0; i < length; i++)
                if (score[i] >= threshold) {
                    positions.push(i);
                    index[i] = positions.length;
                    factors.push([]);
                }
            stats.candidates += positions.length;
            for (let j = 0; j < base.length; j++) {
                const p = base[j], r = roots[4 * j + 1], s = roots[4 * j + 2];
                for (let i = r; i < length; i += p)
                    if (index[i])
                        factors[index[i] - 1].push(j);
                if (r !== s)
                    for (let i = s; i < length; i += p)
                        if (index[i])
                            factors[index[i] - 1].push(j);
            }
            for (let h = 0; h < positions.length; h++) {
                const x = BigInt(positions[h] - half), u = a * x + b;
                let rem = (a * x + 2n * b) * x + c;
                if (rem === 0n)
                    continue;
                const indices = ids.slice();
                if (rem < 0n) {
                    rem = -rem;
                    indices.push(-1);
                }
                for (const j of factors[h]) {
                    const p = bigBase[j];
                    while (rem % p === 0n) {
                        rem /= p;
                        indices.push(j);
                    }
                }
                if (rem > lpBound)
                    continue;
                let rel = { x: mod(u, n), indices, outside: 1n };
                // Two equal remainders multiply to a square even if the remainder
                // is composite. No probable-prime decision enters this pairing.
                if (rem > 1n) {
                    const key = Number(rem), prev = pending.get(key);
                    if (!prev) {
                        pending.set(key, rel);
                        continue;
                    }
                    pending.delete(key);
                    rel = {
                        x: (prev.x * rel.x) % n,
                        indices: prev.indices.concat(indices),
                        outside: rem,
                    };
                }
                const d = submit(rel);
                if (d)
                    return d;
            }
        }
    }
}
