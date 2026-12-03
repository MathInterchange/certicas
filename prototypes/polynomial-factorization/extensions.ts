import { QQ, Scalar, rationalSquareRoot, type Encoded } from "./rings.ts";
import { format } from "./polynomial.ts";

// Write a + b*g = u + v*h with h = 2*g + L, h² = L² - 4*C.
// (s+t*h)² then has coordinates s²+D*t² and 2*s*t.
function rationalRoot(x: Scalar) {
  const root = rationalSquareRoot(x.value);
  return root && QQ.element(format(root));
}

export function quadraticFieldSquareRoot(value: Scalar): Scalar | undefined {
  const K = value.parent;
  const ext = K.extension;
  if (ext?.base !== QQ) throw TypeError("Expected a quadratic number field");
  const h = K.element([0, 2]).add(ext.linear);
  const D = ext.linear.mul(ext.linear).sub(ext.constant.mul(4));
  const v = QQ.element(format(value.b)).div(2);
  const u = QQ.element(format(value.a)).sub(v.mul(ext.linear));
  if (v.equals(0)) {
    const root = rationalRoot(u);
    if (root) return K.element(root);
    const scaled = rationalRoot(u.div(D));
    return scaled && h.mul(scaled);
  }
  const normRoot = rationalRoot(u.mul(u).sub(D.mul(v).mul(v)));
  if (!normRoot) return;
  for (const sign of [1, -1]) {
    const s = rationalRoot(u.add(normRoot.mul(sign)).div(2));
    if (s && !s.equals(0)) {
      const root = h.mul(v.div(s.mul(2))).add(s);
      if (!root.mul(root).equals(value))
        throw Error("Square root verification failed");
      return root;
    }
  }
}

type FieldFactor = {
  coefficients: Encoded[];
  multiplicity: number;
  irreducibility: { status: string; method?: string; discriminant?: Encoded };
};
export function numberFieldFactors(monic: Scalar[]): FieldFactor[] {
  if (monic.length === 5 && monic[1].equals(0) && monic[3].equals(0)) {
    // A quadratic split has linear coefficients b and -b. Its x coefficient
    // is b(d-c), so b=0 or the constant terms coincide. A single linear
    // factor also yields its reflected root, including a double root at zero.
    const [q, , p, , one] = monic,
      zero = one.sub(one);
    const discriminant = quadraticFieldSquareRoot(p.mul(p).sub(q.mul(4)));
    let pair: Scalar[][] | undefined;
    if (discriminant) {
      pair = [
        [p.add(discriminant).div(2), zero, one],
        [p.sub(discriminant).div(2), zero, one],
      ];
    } else {
      const constant = quadraticFieldSquareRoot(q);
      if (constant)
        for (const c of [constant, constant.neg()]) {
          const b = quadraticFieldSquareRoot(c.mul(2).sub(p));
          if (b) {
            pair = [
              [c, b, one],
              [c, b.neg(), one],
            ];
            break;
          }
        }
    }
    if (!pair)
      return [
        {
          coefficients: monic.map((v) => v.toJSON()),
          multiplicity: 1,
          irreducibility: {
            status: "proven",
            method: "exhaustive quadratic factors of an even quartic",
          },
        },
      ];
    const factors = new Map<string, FieldFactor>();
    for (const quadratic of pair)
      for (const term of numberFieldFactors(quadratic)) {
        const key = JSON.stringify(term.coefficients);
        const prev = factors.get(key);
        if (prev) prev.multiplicity += term.multiplicity;
        else factors.set(key, term);
      }
    return [...factors.values()];
  }
  if (monic.length === 3) {
    const [c, b] = monic;
    const discriminant = b.mul(b).sub(c.mul(4));
    const square = quadraticFieldSquareRoot(discriminant);
    if (!square)
      return [
        {
          coefficients: monic.map((v) => v.toJSON()),
          multiplicity: 1,
          irreducibility: {
            status: "proven",
            method: "nonsquare discriminant in quadratic field",
            discriminant: discriminant.toJSON(),
          },
        },
      ];
    const linear = (constant: Scalar, multiplicity: number) => ({
      coefficients: [constant.toJSON(), "1"],
      multiplicity,
      irreducibility: { status: "proven", method: "linear" },
    });
    if (square.equals(0)) return [linear(b.div(2), 2)];
    return [linear(b.add(square).div(2), 1), linear(b.sub(square).div(2), 1)];
  }
  if (monic.length === 1) return [];
  return [
    {
      coefficients: monic.map((v) => v.toJSON()),
      multiplicity: 1,
      irreducibility:
        monic.length === 2
          ? { status: "proven", method: "linear" }
          : { status: "unchecked" },
    },
  ];
}
