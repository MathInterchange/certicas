import { inverse, mod, nthRoot } from "../integer-factorization/math.ts";
import {
  zero,
  format,
  maxDegree,
  parseCoefficient,
  plus,
  rational,
  times,
  type Rational,
} from "./polynomial.ts";

type Literal = bigint | number | string;

type Coordinates = readonly [Literal, Literal];
export type Coefficient = Literal | Coordinates | Scalar;
export type Encoded = string | readonly [string, string];

interface Extension {
  readonly base: CoefficientRing;
  readonly symbol: string;
  readonly constant: Scalar;
  readonly linear: Scalar;
}

export function rationalSquareRoot([n, d]: Rational): Rational | undefined {
  if (n < 0n) return;
  if (n === 0n) return zero;
  const a = nthRoot(n, 2),
    b = nthRoot(d, 2);
  if (a * a === n && b * b === d) return [a, b];
}

class CoefficientRing {
  readonly name: string;
  readonly characteristic: bigint;
  readonly isField: boolean;

  readonly extension?: Extension;
  constructor(
    name: string,
    isField: boolean,
    characteristic = 0n,
    extension?: Extension,
  ) {
    this.extension = extension;
    this.name = name;
    this.isField = isField;
    this.characteristic = characteristic;
    Object.freeze(this);
  }

  normalize([n, d]: Rational): Rational {
    if (this.characteristic) {
      const p = this.characteristic;
      if (d === 1n) return [mod(n, p), 1n];
      if (d % p === 0n)
        throw RangeError("Denominator vanishes in " + this.name);
      return [mod(n * inverse(mod(d, p), p), p), 1n];
    }
    if (!this.isField && d !== 1n)
      throw RangeError("Expected an integer in ZZ");
    return [n, d];
  }

  element(value: Coefficient): Scalar {
    if (value instanceof Scalar) {
      if (value.parent === this.extension?.base)
        return new Scalar(this, value.value);
      if (value.parent !== this)
        throw TypeError("Different coefficient parents");
      return value;
    }
    if (Array.isArray(value)) {
      if (!this.extension || value.length !== 2)
        throw TypeError("Expected two coordinates in a quadratic extension");
      return new Scalar(
        this,
        parseCoefficient(value[0]),
        parseCoefficient(value[1]),
      );
    }
    return new Scalar(this, parseCoefficient(value));
  }
}

export class Scalar {
  readonly parent: CoefficientRing;
  readonly a: Rational;
  readonly b: Rational;

  constructor(parent: CoefficientRing, a: Rational, b: Rational = zero) {
    this.parent = parent;
    this.a = Object.freeze(parent.normalize(a));
    this.b = Object.freeze(parent.normalize(b));
    if (this.b[0] && !parent.extension)
      throw TypeError("Coordinate outside the base field");
    Object.freeze(this);
  }
  get value(): Rational {
    if (this.b[0]) throw RangeError("Element outside the base field");
    return this.a;
  }
  add(other: Coefficient) {
    const v = this.parent.element(other);
    return new Scalar(this.parent, plus(this.a, v.a), plus(this.b, v.b));
  }
  neg() {
    return new Scalar(
      this.parent,
      [-this.a[0], this.a[1]],
      [-this.b[0], this.b[1]],
    );
  }
  sub(other: Coefficient) {
    return this.add(this.parent.element(other).neg());
  }
  mul(other: Coefficient) {
    const v = this.parent.element(other);
    const ac = times(this.a, v.a);
    if (!this.b[0] && !v.b[0]) return new Scalar(this.parent, ac);
    const { constant, linear } = this.parent.extension!;
    const bd = times(this.b, v.b);
    const minusBD: Rational = [-bd[0], bd[1]];
    return new Scalar(
      this.parent,
      plus(ac, times(minusBD, constant.value)),
      plus(
        plus(times(this.a, v.b), times(this.b, v.a)),
        times(minusBD, linear.value),
      ),
    );
  }
  div(other: Coefficient): Scalar {
    const v = this.parent.element(other);
    if (v.b[0]) {
      // If g² + Lg + C = 0, the conjugate of g is -L-g.
      const conjugate = new Scalar(this.parent, v.a)
        .sub(new Scalar(this.parent, v.b).mul(this.parent.extension!.linear))
        .sub(new Scalar(this.parent, zero, v.b));
      return this.mul(conjugate).div(v.mul(conjugate));
    }
    const inv = rational(v.a[1], v.a[0]);
    return new Scalar(this.parent, times(this.a, inv), times(this.b, inv));
  }
  equals(other: Coefficient) {
    const v = this.parent.element(other);
    return (
      this.a[0] === v.a[0] &&
      this.a[1] === v.a[1] &&
      this.b[0] === v.b[0] &&
      this.b[1] === v.b[1]
    );
  }
  toString() {
    if (!this.b[0]) return format(this.a);
    return (
      format(this.a) +
      " + (" +
      format(this.b) +
      ")*" +
      this.parent.extension!.symbol
    );
  }
  toJSON(): Encoded {
    return this.b[0] ? [format(this.a), format(this.b)] : format(this.a);
  }
}

export const ZZ = new CoefficientRing("ZZ", false);
export const QQ = new CoefficientRing("QQ", true);
const fields = new Map<number, CoefficientRing>();

export function GF(prime: number): CoefficientRing {
  if (!Number.isInteger(prime) || prime < 2 || prime > 251)
    throw RangeError("GF expects a prime from 2 to 251");
  for (let i = 2; i * i <= prime; i++) {
    if (prime % i === 0) throw RangeError("GF requires a prime characteristic");
  }
  if (!fields.has(prime))
    fields.set(
      prime,
      new CoefficientRing("GF(" + prime + ")", true, BigInt(prime)),
    );
  return fields.get(prime)!;
}

export class PolynomialRing {
  readonly baseRing: CoefficientRing;
  readonly variable: string;
  readonly gen: PolynomialElement;

  constructor(baseRing: CoefficientRing, variable: string) {
    if (!(baseRing instanceof CoefficientRing))
      throw TypeError("Expected a coefficient ring");
    if (
      typeof variable !== "string" ||
      !/^[a-zA-Z][a-zA-Z0-9_]*$/.test(variable)
    )
      throw TypeError("Expected a variable name");
    this.baseRing = baseRing;
    this.variable = variable;
    this.gen = new PolynomialElement(this, [0, 1]);
    Object.freeze(this);
  }

  fromCoefficients(values: readonly Coefficient[]) {
    return new PolynomialElement(this, values);
  }
  constant(c: Coefficient) {
    return this.fromCoefficients([c]);
  }
  description() {
    const field = this.baseRing.extension;
    return {
      ring: this.toString(),
      ...(field
        ? {
            coefficientField: {
              base: field.base.name,
              generator: field.symbol,
              modulus: [field.constant.toJSON(), field.linear.toJSON(), "1"],
            },
          }
        : {}),
    };
  }
  toString() {
    return this.baseRing.name + "[" + this.variable + "]";
  }
}

type Operand = PolynomialElement | Coefficient;
export class PolynomialElement {
  readonly parent: PolynomialRing;
  #values: Scalar[];

  constructor(parent: PolynomialRing, values: readonly Coefficient[]) {
    if (
      !Array.isArray(values) ||
      !values.length ||
      values.length > maxDegree + 1
    ) {
      throw RangeError("Expected 1 to 65 coefficients in ascending degree");
    }
    this.parent = parent;
    this.#values = values.map((c) => parent.baseRing.element(c));
    while (this.#values.length > 1 && this.#values.at(-1)!.equals(0))
      this.#values.pop();
    Object.freeze(this);
  }

  get coefficients(): Encoded[] {
    return this.#values.map((c) => c.toJSON());
  }
  toJSON() {
    return { ...this.parent.description(), coefficients: this.coefficients };
  }
  #operand(b: Operand): PolynomialElement {
    if (!(b instanceof PolynomialElement)) return this.parent.constant(b);
    if (b.parent !== this.parent)
      throw TypeError("Different polynomial parents");
    return b;
  }

  add(b: Operand) {
    const v = this.#operand(b).#values;
    const zero = this.parent.baseRing.element(0);
    return this.parent.fromCoefficients(
      Array.from({ length: Math.max(this.#values.length, v.length) }, (_, i) =>
        (this.#values[i] ?? zero).add(v[i] ?? zero),
      ),
    );
  }
  sub(b: Operand) {
    return this.add(this.#operand(b).mul(-1));
  }
  mul(b: Operand) {
    const v = this.#operand(b).#values;
    const size = this.#values.length + v.length - 1;
    if (size > maxDegree + 1)
      throw RangeError("Intermediate degree exceeds 64");
    const result: Scalar[] = Array(size).fill(this.parent.baseRing.element(0));
    for (const [i, a] of this.#values.entries()) {
      for (const [j, c] of v.entries())
        result[i + j] = result[i + j].add(a.mul(c));
    }
    return this.parent.fromCoefficients(result);
  }
  pow(n: number) {
    if (!Number.isInteger(n) || n < 0 || n > maxDegree)
      throw RangeError("Expected exponent 0..64");
    let base: PolynomialElement = this,
      acc = this.parent.constant(1);
    while (n) {
      if (n % 2) acc = acc.mul(base);
      n = Math.floor(n / 2);
      if (n) base = base.mul(base);
    }
    return acc;
  }
  equals(b: Operand) {
    const other = this.#operand(b).#values;
    return (
      this.#values.length === other.length &&
      this.#values.every((c, i) => c.equals(other[i]))
    );
  }
}

const parents = new WeakMap<CoefficientRing, Map<string, PolynomialRing>>();
export function polynomialRing(
  base: CoefficientRing,
  name: string,
): readonly [PolynomialRing, PolynomialElement] {
  if (!parents.has(base)) parents.set(base, new Map());
  const rings = parents.get(base)!;
  if (!rings.has(name)) rings.set(name, new PolynomialRing(base, name));
  const ring = rings.get(name)!;
  return [ring, ring.gen];
}

export function parent<T>(value: { readonly parent: T }): T {
  return value.parent;
}

const extensions = new WeakMap<CoefficientRing, Map<string, CoefficientRing>>();

export function quadraticExtension(
  modulus: PolynomialElement,
  symbol: string,
): readonly [CoefficientRing, Scalar] {
  const base = modulus.parent.baseRing;
  if (!base.isField || base.extension)
    throw TypeError("Expected a polynomial over QQ or a prime field");
  if (typeof symbol !== "string" || !/^[a-zA-Z][a-zA-Z0-9_]*$/.test(symbol))
    throw TypeError("Expected a generator name");
  const poly = modulus.coefficients.map((c) => base.element(c));
  if (poly.length !== 3)
    throw RangeError("Expected a quadratic defining polynomial");
  const c = poly[0].div(poly[2]),
    b = poly[1].div(poly[2]);
  const key = JSON.stringify([symbol, c, b]);
  if (!extensions.has(base)) extensions.set(base, new Map());
  const cache = extensions.get(base)!;
  let field = cache.get(key);
  if (!field) {
    if (base === QQ) {
      if (rationalSquareRoot(b.mul(b).sub(c.mul(4)).value))
        throw RangeError("Reducible quadratic");
    } else {
      for (let x = 0n; x < base.characteristic; x++) {
        if (b.add(x).mul(x).add(c).equals(0))
          throw RangeError("Reducible quadratic");
      }
    }
    field = new CoefficientRing(
      base.name + "(" + symbol + ")",
      true,
      base.characteristic,
      Object.freeze({ base, symbol, constant: c, linear: b }),
    );
    cache.set(key, field);
  }
  return [field, field.element([0, 1])];
}
