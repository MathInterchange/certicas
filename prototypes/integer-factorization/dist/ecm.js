// Stage 1 ECM, Suyama parametrization and Montgomery ladder.
import { gcd, inverse, mod, primesTo } from "./math.js";
export function ecm(n, bound, curves) {
    const powers = primesTo(bound).map((p) => {
        let k = p;
        while (k * p <= bound)
            k *= p;
        return k;
    });
    for (let curve = 0; curve < curves; curve++) {
        // Distinct, deterministic Suyama curves for replay.
        const sigma = BigInt(6 + curve), u = mod(sigma * sigma - 5n, n), v = (4n * sigma) % n;
        const initial = [u ** 3n % n, v ** 3n % n], denominator = (16n * initial[0] * v) % n;
        const d = gcd(denominator, n);
        if (d > 1n && d < n)
            return d;
        if (d === n)
            continue;
        const a24 = mod((v - u) ** 3n * (3n * u + v) * inverse(denominator, n), n);
        function twice([x, z]) {
            const plus = (x + z) ** 2n % n, minus = (x - z) ** 2n % n, delta = plus - minus;
            return [
                (plus * minus) % n,
                mod(delta * (minus + ((a24 * delta) % n)), n),
            ];
        }
        function add([x, z], [y, w], diff) {
            const a = ((x - z) * (y + w)) % n, b = ((x + z) * (y - w)) % n;
            return [
                (diff[1] * ((a + b) ** 2n % n)) % n,
                (diff[0] * ((a - b) ** 2n % n)) % n,
            ];
        }
        let point = initial, batch = 1n;
        for (const [i, k] of powers.entries()) {
            let r = point, s = twice(point);
            for (const bit of k.toString(2).slice(1)) {
                if (bit === "0") {
                    s = add(r, s, point);
                    r = twice(r);
                }
                else {
                    r = add(r, s, point);
                    s = twice(s);
                }
            }
            point = r;
            batch = (batch * r[1]) % n;
            if (i % 32 === 31 || i === powers.length - 1) {
                const factor = gcd(batch, n);
                if (factor > 1n && factor < n)
                    return factor;
                if (factor === n)
                    break;
                batch = 1n;
            }
        }
    }
}
