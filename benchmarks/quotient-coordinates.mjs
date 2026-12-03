// Use coordinates in the component's standard monomial basis. Early
// interpolation columns can then be unit vectors in many components.
export function quotientCoordinates(basis, dimension, p, charge) {
  const n = basis[0].ring.variables.length;
  const rules = basis
    .map((f) => ({ h: f.terms[0][0], terms: f.terms.slice(1) }))
    .sort((a, b) => a.terms.length - b.terms.length);
  const divides = (h, m) => h.every((v, i) => v <= m[i]);
  const unit = Array(n).fill(0),
    standard = [unit],
    index = new Map([[unit.join(","), 0]]);
  for (const e of standard)
    for (let j = 0; j < n; j++) {
      const m = e.map((v, i) => v + Number(i === j)),
        key = m.join(",");
      if (index.has(key) || rules.some((r) => divides(r.h, m))) continue;
      if (standard.length >= dimension)
        throw RangeError("Excess component dimension");
      index.set(key, standard.length);
      standard.push(m);
    }
  if (standard.length !== dimension)
    throw RangeError("Incomplete component dimension");
  const cache = new Map();
  function normal(m) {
    const key = m.join(",");
    if (cache.has(key)) return cache.get(key);
    const out = new Map(),
      j = index.get(key);
    if (j !== undefined) out.set(j, 1n);
    else {
      const r = rules.find((rule) => divides(rule.h, m));
      for (const [e, [c]] of r.terms) {
        const src = normal(e.map((v, i) => v + m[i] - r.h[i]));
        charge(src.size);
        for (const [k, v] of src) {
          const next = ((out.get(k) ?? 0n) - v * c) % p;
          if (next) out.set(k, next);
          else out.delete(k);
        }
      }
    }
    cache.set(key, out);
    return out;
  }
  return {
    basis,
    standard,
    normal,
    dimension,
    column: (m) => {
      const v = Array(dimension).fill(0n);
      for (const [i, c] of normal(m)) v[i] = c;
      return v;
    },
  };
}

// Factor multiplication by a unit once. A pivot stores just the new vector
// and its elimination multipliers. Back-substitution reconstructs a preimage.
export function inverseMultiplication(quotient, axis, p, charge, stats) {
  function add(row, other, scale) {
    charge(other.size);
    for (const [j, c] of other) {
      const v = ((row.get(j) ?? 0n) + scale * c) % p;
      if (v) row.set(j, v);
      else row.delete(j);
    }
  }
  function inverse(c) {
    let u = 1n;
    for (let k = p - 2n; k; k >>= 1n) {
      if (k & 1n) {
        charge(1);
        u = (u * c) % p;
      }
      charge(1);
      c = (c * c) % p;
    }
    return u;
  }
  const pivots = new Map(),
    order = [];
  const source = quotient.standard
    .map((m, i) => {
      const e = [...m];
      e[axis]++;
      return { i, v: quotient.normal(e) };
    })
    .sort((a, b) => a.v.size - b.v.size);
  function reduce(v) {
    const steps = [];
    while (v.size) {
      const h = Math.min(...v.keys()),
        c = v.get(h),
        pivot = pivots.get(h);
      if (!pivot) break;
      steps.push([pivot, c]);
      add(v, pivot.v, -c);
    }
    return steps;
  }
  stats.inverseRank = 0;
  for (const { i, v: raw } of source) {
    const v = new Map(raw),
      steps = reduce(v);
    if (!v.size)
      throw Error("Scale is a zero divisor in the computed quotient");
    const h = Math.min(...v.keys()),
      u = inverse(v.get(h));
    charge(v.size);
    for (const [j, c] of v) v.set(j, (u * c) % p);
    const pivot = { i, j: order.length, u, steps, v };
    pivots.set(h, pivot);
    order.push(pivot);
    stats.inverseRank++;
  }
  return (vector) => {
    const v = new Map(vector),
      coordinates = new Map();
    for (const [pivot, c] of reduce(v)) coordinates.set(pivot.j, c);
    if (v.size) throw Error("Vector outside the multiplication image");
    const output = new Map();
    for (let j = order.length - 1; j >= 0; j--) {
      const c = coordinates.get(j);
      if (!c) continue;
      const pivot = order[j];
      charge(1 + pivot.steps.length);
      const scalar = (c * pivot.u) % p;
      output.set(pivot.i, scalar);
      for (const [earlier, k] of pivot.steps)
        coordinates.set(
          earlier.j,
          ((coordinates.get(earlier.j) ?? 0n) - scalar * k) % p,
        );
    }
    return output;
  };
}
