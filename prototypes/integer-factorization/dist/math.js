// Exact arithmetic for the browser pilot. No external runtime dependencies.
export function mod(a, n) {
    const r = a % n;
    return r < 0n ? r + n : r;
}
export function gcd(a, b) {
    while (b)
        [a, b] = [b, a % b];
    return a < 0n ? -a : a;
}
export function inverse(a, n) {
    let x = 1n, y = 0n, b = n;
    a = mod(a, n);
    while (b) {
        const q = a / b;
        [a, b] = [b, a - q * b];
        [x, y] = [y, x - q * y];
    }
    if (a !== 1n)
        throw Error("noninvertible residue");
    return mod(x, n);
}
export function power(a, e, n) {
    let r = 1n;
    for (a = mod(a, n); e; e >>= 1n) {
        if (e & 1n)
            r = (r * a) % n;
        a = (a * a) % n;
    }
    return r;
}
export function primesTo(bound) {
    const composite = new Uint8Array(bound + 1), primes = [];
    for (let p = 2; p <= bound; p++)
        if (!composite[p]) {
            primes.push(p);
            for (let j = p * p; j <= bound; j += p)
                composite[j] = 1;
        }
    return primes;
}
export function nthRoot(n, degree) {
    const k = BigInt(degree);
    let x = 1n << BigInt(Math.ceil(n.toString(2).length / degree));
    for (;;) {
        const y = ((k - 1n) * x + n / x ** (k - 1n)) / k;
        if (y >= x)
            return x;
        x = y;
    }
}
// Sufficient for choosing the next operation; this predicate alone is not a certificate.
export function probablePrime(n) {
    if (n < 2n)
        return false;
    const bases = [2n, 3n, 5n, 7n, 11n, 13n, 17n, 19n, 23n, 29n, 31n, 37n];
    for (const p of bases)
        if (n % p === 0n)
            return n === p;
    let d = n - 1n, s = 0;
    while (!(d & 1n)) {
        d >>= 1n;
        s++;
    }
    for (const a of bases) {
        let x = power(a, d, n);
        if (x === 1n || x === n - 1n)
            continue;
        let passed = false;
        for (let j = 1; j < s; j++) {
            x = (x * x) % n;
            if (x === n - 1n) {
                passed = true;
                break;
            }
        }
        if (!passed)
            return false;
    }
    return true;
}
export function perfectPowerFactor(n) {
    for (const k of primesTo(n.toString(2).length)) {
        const r = nthRoot(n, k);
        if (r ** BigInt(k) === n)
            return r;
    }
}
