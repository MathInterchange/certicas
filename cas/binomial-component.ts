// A definite difference of real Lauricella moments gives one continuous
// primitive even when the path crosses a removable zero of a powered base.
import type { Formula } from "./logarithmic.ts";
import { pushCoordinate } from "./trig-substitution.ts";
type F = Formula;
const add = (a: F, b: F): F => ["Add", a, b],
  sub = (a: F, b: F): F => ["Subtract", a, b],
  mul = (a: F, b: F): F => ["Multiply", a, b],
  div = (a: F, b: F): F => ["Divide", a, b],
  pow = (a: F, b: F): F => ["Power", a, b],
  zero = (a: F): F => ["Equal", a, 0],
  choose = (condition: F, yes: F, no: F): F => [
    "Which",
    condition,
    yes,
    "True",
    no,
  ],
  fn = (args: string[], body: F): F => ["Function", body, ...args],
  call = (f: F, ...args: F[]): F => ["Apply", f, ...args],
  bind = (name: string, value: F, body: F) => call(fn([name], body), value);
type Orders = {
  a: F;
  b: F;
  c: F;
  d: F;
  e: F;
  f: F;
  n: F;
  m: F;
  p: F;
  q: F;
  r: F;
  g?: F;
};
export function joinedBinomialMoment(
  input: F,
  anchor: F,
  parameters: readonly string[],
  orders: Orders,
) {
  const { a, b, c, d, e, f, n, m, p, q, r, g } = orders;
  const occupied = new Set([...parameters, anchor, "x"]);
  const local = (stem: string) => {
    let name = "chart" + stem;
    while (occupied.has(name)) name += "A";
    occupied.add(name);
    return name;
  };
  const [
    sign,
    start,
    end,
    nu,
    A,
    B,
    C,
    D,
    lo,
    hi,
    first,
    second,
    lower,
    upper,
    mid,
    k,
    h,
    offset,
    segment,
    total,
    half,
  ] =
    "Sign Start End Order A B C D Lo Hi First Second Lower Upper Mid Index H Offset Segment Total Half"
      .split(" ")
      .map(local);
  const y = (x: F) => pow(["Abs", x], nu);
  const clampRoot = (a: F, b: F) =>
    choose(zero(b), lo, ["Min", hi, ["Max", lo, div(["Negate", a], b)]]);
  const atMid = (a: F, b: F) => add(a, mul(b, mid));
  const normalized = (b: F, base: F) =>
    choose(zero(b), 0, div(mul(["Negate", b], h), base));
  const centerA = atMid(A, B),
    centerC = atMid(C, D);
  const deltaMoment = mul(
    h,
    mul(
      pow(mid, sub(k, 1)),
      mul(
        pow(centerA, p),
        mul(pow(centerC, q), [
          "LauricellaFD",
          1,
          ["List", sub(1, k), ["Negate", p], ["Negate", q]],
          2,
          [
            "List",
            div(["Negate", h], mid),
            normalized(B, centerA),
            normalized(D, centerC),
          ],
        ]),
      ),
    ),
  );
  // Endpoints may be zero. The chart center is strictly inside a positive
  // length segment. Euler endpoint values are the convergent one-sided limits.
  const segmentFn = fn(
    [k, lower, upper],
    choose(
      ["Equal", lower, upper],
      0,
      bind(
        mid,
        div(add(lower, upper), 2),
        bind(
          offset,
          fn([h], deltaMoment),
          sub(call(offset, sub(upper, mid)), call(offset, sub(lower, mid))),
        ),
      ),
    ),
  );
  const left: F = ["Min", first, second],
    right: F = ["Max", first, second];
  const sumFn = fn(
    [k],
    add(
      call(segment, k, lo, left),
      add(call(segment, k, left, right), call(segment, k, right, hi)),
    ),
  );
  const signedWeight = g === undefined ? 1 : pow(mul(g, sign), m);
  const terms = add(
    mul(e, call(total, div(add(1, m), nu))),
    mul(mul(f, pow(sign, r)), call(total, div(add(add(1, m), r), nu))),
  );
  let piece = mul(
    div(mul(sign, signedWeight), nu),
    mul(choose(["Greater", y(start), y(end)], -1, 1), terms),
  );
  const bindings: [string, F][] = [
    [nu, choose(zero(n), 1, n)],
    [A, choose(zero(n), add(a, b), a)],
    [B, choose(zero(n), 0, mul(b, pow(sign, n)))],
    [C, choose(zero(n), add(c, d), c)],
    [D, choose(zero(n), 0, mul(d, pow(sign, n)))],
    [lo, ["Min", y(start), y(end)]],
    [hi, ["Max", y(start), y(end)]],
    [first, clampRoot(A, B)],
    [second, clampRoot(C, D)],
    [segment, segmentFn],
    [total, sumFn],
  ];
  for (const [name, value] of bindings.reverse())
    piece = bind(name, value, piece);
  // Project the oriented segment onto each half-line. Skip empty segments
  // before evaluating negative-base powers or a zero endpoint to a negative exponent.
  const halfFn = fn(
    [sign, start, end],
    choose(["Equal", start, end], 0, piece),
  );
  const value = bind(
    half,
    halfFn,
    add(
      call(half, -1, ["Min", anchor, 0], ["Min", "x", 0]),
      call(half, 1, ["Max", anchor, 0], ["Max", "x", 0]),
    ),
  );
  const point = local("Point"),
    margin = local("Margin");
  const condition: F = [
    "Exists",
    ["Greater", margin, 0],
    [
      "ForAll",
      [
        "Element",
        point,
        [
          "Interval",
          sub(["Min", anchor, "x"], margin),
          add(["Max", anchor, "x"], margin),
        ],
      ],
      ["RealDefined", pushCoordinate(input, point)],
    ],
  ];
  return {
    value,
    condition,
    cuts: [
      "zero",
      "real roots of the two affine factors in the radial coordinate",
    ],
  };
}

// The two radial binomials have at most two positive roots per half-line.
// Their roots, zero, and one representative of every intervening interval
// suffice to decide connectivity. All anchor candidates depend only on parameters.
export function canonicalBinomialMoment(
  input: F,
  parameters: readonly string[],
  orders: Orders,
) {
  const { a, b, c, d, p, q, n, m, g, e, f, r } = orders;
  let prefix = "euler";
  while (parameters.some((v) => v.startsWith(prefix))) prefix += "A";
  const name = (key: string) => prefix + key;
  const H = name("Anchor"),
    test = name("Test"),
    point = name("Point"),
    anchorOf = name("AnchorOf");
  const signs = [-1, 1];
  const roots: F[] = [];
  const bindings: [string, F][] = [];
  for (const sign of signs)
    for (const [offset, slope] of [
      [a, b],
      [c, d],
    ]) {
      const coeff = mul(slope, pow(sign, n)),
        rad = div(["Negate", offset], coeff);
      // A negative half-line with no real radial coordinate has no real cells.
      const root = choose(
        [
          "And",
          ["NotEqual", n, 0],
          ["Element", pow(sign, n), "Reals"],
          ["NotEqual", coeff, 0],
        ],
        choose(["Greater", rad, 0], mul(sign, pow(rad, div(1, n))), 0),
        0,
      );
      const id = name("Cut" + roots.length);
      bindings.push([id, root]);
      roots.push(id);
    }
  const cuts: F[] = [
    ["Min", roots[0], roots[1]],
    ["Max", roots[0], roots[1]],
    0,
    ["Min", roots[2], roots[3]],
    ["Max", roots[2], roots[3]],
  ];
  const samples: F[] = [
    sub(cuts[0], 1),
    ...cuts.slice(1).map((v, i) => div(add(v, cuts[i]), 2)),
    add(cuts[4], 1),
  ];
  const inside = fn(
    [H, point],
    [
      "Or",
      ["Less", point, ["Min", H, "x"]],
      ["Greater", point, ["Max", H, "x"]],
      ["RealDefined", pushCoordinate(input, point)],
    ],
  );
  const joined = fn(
    [H],
    [
      "And",
      ["RealDefined", pushCoordinate(input, H)],
      // A negative-order base is a pole at its own exact root, independently
      // of the rounding incurred by raising its root back to the power n.
      ...roots.map((cut, i): F => [
        "Or",
        ["Equal", cut, 0],
        ["GreaterEqual", i % 2 === 0 ? p : q, 0],
        ["Less", cut, ["Min", H, "x"]],
        ["Greater", cut, ["Max", H, "x"]],
      ]),
      ...[...cuts, ...samples].map((v) => call(test, H, v)),
    ],
  );
  // Duplicate roots produce zero-width cells. Prefer open-cell representatives.
  const candidates: F[] = [
    1,
    -1,
    samples[0],
    samples[5],
    ...samples.slice(1, 5),
  ];
  let pick: F = "Undefined";
  for (const v of candidates.reverse())
    pick = choose(call(anchorOf, v), v, pick);
  let real = bind(
    test,
    inside,
    bind(
      anchorOf,
      joined,
      bind(H, pick, joinedBinomialMoment(input, H, parameters, orders).value),
    ),
  );
  for (const [key, val] of bindings.reverse()) real = bind(key, val, real);
  const t = pow("x", n),
    h = sub(t, 1),
    baseA = add(a, b),
    baseC = add(c, d);
  const sector: F = [
    "And",
    ["Greater", a, 0],
    ["Greater", c, 0],
    ["GreaterEqual", b, 0],
    ["GreaterEqual", d, 0],
    ...(g === undefined ? [] : [["Greater", g, 0] as F]),
    ["NotEqual", n, 0],
    ["Greater", ["Re", "x"], ["Abs", mul(n, ["Im", "x"])]],
  ];
  const moment = (k: F): F =>
    mul(h, [
      "LauricellaFD",
      1,
      ["List", sub(1, k), ["Negate", p], ["Negate", q]],
      2,
      [
        "List",
        ["Negate", h],
        div(mul(["Negate", b], h), baseA),
        div(mul(["Negate", d], h), baseC),
      ],
    ]);
  const first = div(add(m, 1), n),
    second = div(add(add(m, r), 1), n);
  const analytic = div(
    mul(
      mul(g === undefined ? 1 : pow(g, m), mul(pow(baseA, p), pow(baseC, q))),
      add(mul(e, moment(first)), mul(f, moment(second))),
    ),
    n,
  );
  const realInterior = joinedBinomialMoment(
    input,
    "x",
    parameters,
    orders,
  ).condition;
  const domain: F = [
    "Or",
    sector,
    ["And", ["Element", "x", "Reals"], realInterior],
  ];
  return { value: choose(sector, analytic, real), sector, domain, orders };
}
