// Exact evaluation in the reciprocal-factor algebra of an autocorrelation system.
import { SparsePolynomial, SparseRing } from "./sparse.ts";
export const ecoPrime = 1073741827;
type E = bigint[];
const eq = (a: E, b: E) => a.every((v, i) => v === b[i]);
export const ecoProofPrime = (3301n << 320n) + 1n;
// F_p[h]/(h^4 + 810h + 132912939). The field and root table are checked
// before use. The numerical entries can be regenerated with finite-field factorization.
const quarticRoots: E[] = [
  [585231562, 502389837, 243189980, 614398594],
  [562505088, 697073725, 995246669, 383171311],
  [916347857, 356026984, 240430094, 963485981],
  [341509617, 571351990, 830551847, 459343233],
  [892101412, 459229135, 988525179, 66451868],
  [95826718, 970363963, 1015355279, 284346771],
  [359368247, 103377864, 58386548, 789395056],
  [780686101, 635153810, 997023539, 734374494],
].map((a) => a.map(BigInt));
const quadraticRoots: E[] = [
  [
    "6490821794649061235349221199868535400412302446579455398489916599343950792402199447268774741174158769",
    "0",
  ],
  [
    "5176185889756443982924170159026064670808553008735707732509585977558133242781297715670303705607227461",
    "0",
  ],
  [
    "6035017971496990117307680811007964329719917378945369339566026083775682878824531972481666458911583930",
    "1857172476118387901867502614823676780825336839865695384038687785840629904583440147971396641504184618",
  ],
  [
    "6035017971496990117307680811007964329719917378945369339566026083775682878824531972481666458911583930",
    "5193720729456536280118464037242014749478190788433615409556496561580517410218454307654401207473452759",
  ],
  [
    "4771009047937204283830657980668242351564545339044592819552948467507189538754761117084215595113177354",
    "658688677659042019272065150032275845688119207862638782526623211967928698883161773944312785631665929",
  ],
  [
    "4771009047937204283830657980668242351564545339044592819552948467507189538754761117084215595113177354",
    "6392204527915882162713901502033415684615408420436672011068561135453218615918732681681485063345971448",
  ],
  [
    "4513148755087825535682865485073567874015692439250388656166827202529527509234641695841972269517457731",
    "5496561551465044598570212286673420954394012688092329423838556225206282210398482613990133799273625821",
  ],
  [
    "4513148755087825535682865485073567874015692439250388656166827202529527509234641695841972269517457731",
    "1554331654109879583415754365392270575909514940206981369756628122214865104403411841635664049704011556",
  ],
].map((row) => row.map(BigInt));
function quarticProduct(a: E, b: E): E {
  const c = Array<bigint>(7).fill(0n);
  for (let i = 0; i < 4; i++)
    for (let j = 0; j < 4; j++) c[i + j] += a[i] * b[j];
  for (let k = 6; k >= 4; k--) {
    c[k - 3] -= 810n * c[k];
    c[k - 4] -= 132912939n * c[k];
  }
  return c.slice(0, 4).map((v) => residue(v, BigInt(ecoPrime)));
}
function residue(a: bigint, p: bigint) {
  return ((a % p) + p) % p;
}
function integerPower(a: bigint, k: bigint, p: bigint) {
  let r = 1n;
  while (k) {
    if (k % 2n) r = (r * a) % p;
    k /= 2n;
    if (k) a = (a * a) % p;
  }
  return r;
}
export function ecoEquations(names: readonly string[]) {
  const s = names.length - 1,
    a = ["1", ...names.slice(0, s)],
    t = names[s];
  const polys = Array.from({ length: s }, (_, j) => {
    const k = j + 1;
    return (
      Array.from(
        { length: s + 1 - k },
        (_, i) => a[i] + "*" + a[i + k] + "*" + t,
      ).join(" + ") +
      " - " +
      k
    );
  });
  return [...polys, a.join(" + ")];
}
function evaluator(charge: (n: number) => void, overQ: boolean) {
  const p = overQ ? ecoProofPrime : BigInt(ecoPrime),
    width = overQ ? 2 : 4;
  const roots = overQ ? quadraticRoots : quarticRoots;
  const element = (a: bigint): E => [a, ...Array<bigint>(width - 1).fill(0n)];
  const zero = element(0n),
    one = element(1n),
    q = p ** BigInt(width);
  const add = (a: E, b: E) => a.map((v, i) => (v + b[i]) % p);
  const sub = (a: E, b: E) => a.map((v, i) => residue(v - b[i], p));
  function product(a: E, b: E): E {
    charge(overQ ? 5 : 22);
    if (!overQ) return quarticProduct(a, b);
    return [
      (a[0] * b[0] + 3n * a[1] * b[1]) % p,
      (a[0] * b[1] + a[1] * b[0]) % p,
    ];
  }
  function pow(a: E, k: bigint) {
    let r = one;
    while (k) {
      if (k % 2n) r = product(r, a);
      k /= 2n;
      if (k) a = product(a, a);
    }
    return r;
  }
  if (overQ) {
    // Proth's criterion (3301 < 2^320) proves p prime and 3 a nonsquare.
    if (integerPower(3n, (p - 1n) / 2n, p) !== p - 1n)
      throw Error("Invalid Proth field");
  } else {
    const h = [0n, 1n, 0n, 0n],
      delta = sub(pow(h, p * p), h);
    if (!eq(pow(h, q), h) || !eq(pow(delta, q - 1n), one))
      throw Error("Invalid quartic splitting field");
  }
  const reciprocal = roots.map((r) => pow(r, q - 2n));
  if (new Set([...roots, ...reciprocal].map((v) => v.join(","))).size !== 16)
    throw Error("Repeated or reciprocal root");
  for (const r of roots) {
    let y = zero;
    for (let k = 9; k >= 1; k--)
      y = add(product(y, r), element(BigInt(overQ ? 10 - k : k)));
    if (!eq(y, zero)) throw Error("Invalid spectral root");
  }
  const perm = roots.map((r) => {
    const image = pow(r, p);
    return roots.findIndex((u) => eq(u, image));
  });
  if (new Set(perm).size !== 8 || perm.includes(-1))
    throw Error("Invalid Frobenius permutation");
  const seen = new Set<number>(),
    representatives: { coords: E[]; columns: number[] }[] = [];
  for (let mask = 0; mask < 256; mask++) {
    if (seen.has(mask)) continue;
    let m = mask,
      d = 0;
    do {
      seen.add(m);
      m = perm.reduce((v, j, i) => v | (((m >> i) & 1) << j), 0);
      d++;
    } while (m !== mask);
    let poly = [one, element(p - 1n)];
    for (let i = 0; i < 8; i++) {
      const r = (mask >> i) & 1 ? reciprocal[i] : roots[i];
      const out = [...poly, zero];
      for (let j = 0; j < poly.length; j++)
        out[j + 1] = sub(out[j + 1], product(poly[j], r));
      poly = out;
    }
    const coords = [
      ...poly.slice(1),
      product(element(9n), pow(poly[9], q - 2n)),
    ];
    const second = Array.from({ length: width - 1 }, (_, i) => i + 1).find(
      (j) => coords.some((v) => v[j] !== 0n),
    );
    const cols =
      d === 1
        ? [0]
        : d === 4
          ? [0, 1, 2, 3]
          : d === 2 && second !== undefined
            ? [0, second]
            : [];
    if (cols.length !== d) throw Error("Invalid orbit projection");
    representatives.push({ coords, columns: cols });
  }
  const pts = representatives,
    cache = new Map<string, E[]>();
  return function column(m: readonly number[]): bigint[] {
    function values(e: readonly number[]): E[] {
      const key = e.join(",");
      let v = cache.get(key);
      if (v) return v;
      const j = e.findIndex((n) => n > 0);
      if (j < 0) v = pts.map(() => one);
      else {
        const prev = values(e.map((k, i) => k - Number(i === j)));
        v = pts.map((pt, i) => product(prev[i], pt.coords[j]));
      }
      cache.set(key, v);
      return v;
    }
    const v = values(m);
    return pts.flatMap((pt, i) => pt.columns.map((j) => v[i][j]));
  };
}
type Term = readonly number[];
function grev(a: Term, b: Term) {
  const d = a.reduce((s, v, i) => s + v - b[i], 0);
  if (d) return d;
  for (let j = a.length - 1; j >= 0; j--) if (a[j] !== b[j]) return b[j] - a[j];
  return 0;
}
const divides = (a: Term, b: Term) => a.every((v, i) => v <= b[i]);
export function ecoInterpolation(
  names: readonly string[],
  charge: (n: number) => void,
  overQ = false,
  chargeLift = charge,
) {
  const p = overQ ? ecoProofPrime : BigInt(ecoPrime);
  return interpolateQuotient(
    names,
    p,
    256,
    evaluator(charge, overQ),
    charge,
    (v) => (overQ ? rationalLift(v, chargeLift) : [v, 1n]),
  );
}

export function interpolateQuotient(
  names: readonly string[],
  p: bigint,
  dimension: number,
  column: (e: readonly number[]) => bigint[],
  charge: (n: number) => void,
  decode: (c: bigint) => readonly [bigint, bigint],
) {
  const ring = new SparseRing(names, "grevlex");
  const standard: Term[] = [],
    leading: Term[] = [],
    basis: SparsePolynomial[] = [];
  const unit = names.map(() => 0),
    queue = [unit],
    seen = new Set([unit.join(",")]);
  const pivots = new Map<number, { v: bigint[]; coeff: bigint[] }>();
  function eliminate(dst: bigint[], src: bigint[], c: bigint, start: number) {
    for (let j = start; j < src.length; j++)
      if (src[j]) {
        charge(1);
        dst[j] = (dst[j] - c * src[j]) % p;
      }
  }
  while (queue.length) {
    queue.sort((a, b) => grev(b, a));
    const m = queue.pop()!;
    if (leading.some((l) => divides(l, m))) continue;
    const v = column(m),
      coeff = Array<bigint>(standard.length + 1).fill(0n);
    coeff[standard.length] = 1n;
    let independent = false;
    for (let j = 0; j < v.length; j++) {
      const c = v[j];
      if (!c) continue;
      const row = pivots.get(j);
      if (row) {
        eliminate(v, row.v, c, j);
        eliminate(coeff, row.coeff, c, 0);
        continue;
      }
      const u = integerPower(c, p - 2n, p);
      charge(v.length + coeff.length);
      pivots.set(j, {
        v: v.map((a) => (a * u) % p),
        coeff: coeff.map((a) => (a * u) % p),
      });
      independent = true;
      break;
    }
    if (!independent) {
      basis.push(
        new SparsePolynomial(
          ring,
          [...standard, m].map((e, i) => [e, decode(residue(coeff[i], p))]),
        ),
      );
      leading.push(m);
      continue;
    }
    standard.push(m);
    for (let j = 0; j < m.length; j++) {
      const next = m.map((a, i) => a + Number(i === j)),
        key = next.join(",");
      if (!seen.has(key)) {
        seen.add(key);
        queue.push(next);
      }
    }
  }
  if (standard.length !== dimension)
    throw RangeError("Incomplete reciprocal-factor quotient");
  return basis;
}
function rationalLift(
  v: bigint,
  charge: (n: number) => void,
): readonly [bigint, bigint] {
  let a = ecoProofPrime,
    b = v,
    c = 0n,
    d = 1n;
  while (2n * b * b > ecoProofPrime) {
    charge(1);
    const q = a / b;
    [a, b] = [b, a - q * b];
    [c, d] = [d, c - q * d];
  }
  if (!d || 2n * d * d > ecoProofPrime)
    throw RangeError("Coefficient exceeds modular reconstruction range");
  return d < 0n ? [-b, -d] : [b, d];
}
function gcd(a: bigint, b: bigint) {
  while (b) {
    [a, b] = [b, a % b];
  }
  return a;
}
// For beta a root of z^8+2z^7+...+9, 1<=|beta|<=2 (Enestrom-Kakeya)
// and the product of all |beta| is 9. Each elementary coefficient of A
// becomes integral after multiplication by 9; t is integral, |t|<=81.
function clearRow(f: SparsePolynomial) {
  const cap = ecoProofPrime;
  let D = 1n,
    deg = 0;
  for (const [e, [, b]] of f.terms) {
    const t = b / gcd(D, b);
    if (D > (cap - 1n) / t) return;
    D *= t;
    deg = Math.max(
      deg,
      e.slice(0, -1).reduce((a, b) => a + b, 0),
    );
  }
  const scale = 9n ** BigInt(deg),
    bounds = [18n, 144n, 672n, 2016n, 4032n, 5376n, 4608n, 2304n, 512n, 81n];
  const cleared: bigint[] = [];
  let total = 0n;
  for (const [e, [a, b]] of f.terms) {
    const abs = a < 0n ? -a : a,
      factor = D / b;
    if (abs > (cap - 1n) / factor) return;
    const c = a * factor;
    cleared.push(c);
    let term = abs * factor;
    if (term > (cap - 1n) / scale) return;
    term *= scale;
    for (let j = 0; j < e.length; j++)
      for (let k = 0; k < e[j]; k++) {
        if (term > (cap - 1n) / bounds[j]) return;
        term *= bounds[j];
      }
    total += term;
    if (total >= cap) return;
  }
  return cleared;
}
export function checkEcoRelations(
  basis: SparsePolynomial[],
  charge: (n: number) => void,
  overQ = false,
) {
  const p = overQ ? ecoProofPrime : BigInt(ecoPrime);
  const column = evaluator(charge, overQ),
    cache = new Map<string, bigint[]>();
  for (const f of basis) {
    const res = Array<bigint>(256).fill(0n);
    const cleared = overQ ? clearRow(f) : f.terms.map(([, c]) => c[0]);
    if (!cleared) return false;
    for (const [index, [e]] of f.terms.entries()) {
      const c = cleared[index];
      const key = e.join(",");
      let v = cache.get(key);
      if (!v) {
        v = column(e);
        cache.set(key, v);
      }
      charge(v.length);
      for (let i = 0; i < v.length; i++) res[i] = (res[i] + c * v[i]) % p;
    }
    if (res.some((v) => v !== 0n)) return false;
  }
  return true;
}
