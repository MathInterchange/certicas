// Local primitives from series division P = Q C on a fixed analytic chart.
import { type Formula as F } from "./logarithmic.ts";
import { chartMatch } from "./regular-charts.ts";
import { certificate } from "./chain-products.ts";
const x = "x";
const add = (a: F, b: F): F => ["Add", a, b];
const mul = (a: F, b: F): F => ["Multiply", a, b];
const div = (a: F, b: F): F => ["Divide", a, b];
const pow = (a: F, b: F): F => ["Power", a, b];
const unary = (s: string, a: F): F => [s, a];
const lin = (a: F, b: F): F => add(a, mul(b, x));
const log = (v: F) => unary("Ln", v);
const sqrt = (v: F) => unary("Sqrt", v);
const half = div(1, 2);
const A = "$A",
  B = "$B",
  a = "$a",
  b = "$b",
  c = "$c",
  d = "$d",
  e = "$e",
  f = "$f",
  g = "$g",
  n = "$n",
  m = "$m",
  q = "$q",
  r = "$r";
const u = lin(a, b),
  v = lin(c, d),
  L = log(mul(c, pow(x, n)));
const invDen = pow(mul(x, add(mul(a, pow(x, m)), mul(b, pow(L, q)))), -1);
const ratio = (k: number): F =>
  div(mul(e, k === 1 ? u : pow(u, k)), k === 1 ? v : pow(v, k));
const elementaryDivisors: F[] = [
  div(1, mul(add(a, mul(b, unary("Exp", v))), x)),
  div(sqrt(v), pow(add(a, mul(b, unary("Exp", x))), 3)),
  div(pow(x, 2), sqrt(add(unary("Exp", x), x))),
  div(1, mul(lin(mul(a, g), mul(b, g)), pow(add(A, mul(B, log(ratio(1)))), 2))),
  div(1, mul(lin(f, g), pow(add(A, mul(B, log(ratio(2)))), 2))),
  div(1, mul(add(mul(d, x), mul(e, pow(x, 2))), log(mul(c, pow(u, n))))),
  div(
    1,
    mul(
      pow(add(f, mul(g, pow(x, 2))), 2),
      log(mul(c, pow(add(d, mul(e, pow(x, 2))), "$p"))),
    ),
  ),
  div(unary("Arccot", unary("Coth", u)), lin(e, f)),
  div(["ExpIntegralE", n, u], lin(c, d)),
];
const angle = unary(
  "Arccot",
  div(sqrt(["Subtract", 1, mul(c, x)]), sqrt(add(1, mul(c, x)))),
);
const angleInput = div(pow(add(a, mul(b, angle)), n), [
  "Subtract",
  1,
  mul(pow(c, 2), pow(x, 2)),
]);
export function quotientSeries(input: F, params: readonly string[]) {
  if (typeof input !== "object") return;
  let numerator: F,
    denominator: F,
    endpoint: F = x;
  let anchors: F = ["List", half];
  const guards: F[] = [];
  let detail: string;
  if (
    input[0] === "Divide" &&
    elementaryDivisors.some((template) => chartMatch(template, input, params))
  ) {
    [, numerator, denominator] = input;
    detail =
      "Use series division at a regular point of the specified logarithmic, exponential or algebraic sheet.";
  } else if (input[0] === "Divide" && chartMatch(angleInput, input, params)) {
    const p = chartMatch(angleInput, input, params)!;
    // Pull out the angle itself, independently of its affine weight.
    endpoint = unary(
      "Arccot",
      div(sqrt(["Subtract", 1, mul(p.c, x)]), sqrt(add(1, mul(p.c, x)))),
    );
    guards.push(
      ["Less", ["Abs", mul(p.c, x)], 1],
      ["NotEqual", p.c, 0],
      ["Greater", add(p.a, mul(p.b, endpoint)), 0],
    );
    numerator = mul(div(2, p.c), pow(lin(p.a, p.b), p.n));
    denominator = unary("Sin", mul(2, x));
    anchors = ["List", div("Pi", 4)];
    detail =
      "On the real half-angle chart cx=−cos(2t), dx/(1−c²x²)=2dt/(c sin(2t)).";
  } else if (chartMatch(unary("Csc", unary("Coth", u)), input, params)) {
    numerator = 1;
    denominator = unary("Sin", input[1]);
    detail =
      "Bound the sine of the hyperbolic cotangent away from zero on each Taylor disk before inverting it.";
  } else if (
    input[0] === "Multiply" &&
    [pow(L, r), add(mul(d, pow(x, m)), mul(e, pow(L, r)))].some((t) =>
      chartMatch(mul(t, invDen), input, params),
    )
  ) {
    numerator = input[1];
    denominator = (input[2] as readonly F[])[1];
    anchors = [
      "List",
      add(half, div("ImaginaryUnit", 4)),
      ["Subtract", half, div("ImaginaryUnit", 4)],
    ];
    detail =
      "Expand the full quotient. Comparing the logarithmic derivative of its binomial denominator leaves a nonzero residual for generic parameters. The conjugate anchor average fixes a real constant on real sheets.";
  } else return;
  const value: F = [
    "QuotientTaylorSeries",
    numerator,
    denominator,
    anchors,
    endpoint,
  ];
  guards.push([
    "RegularQuotientSegments",
    numerator,
    denominator,
    anchors,
    endpoint,
  ]);
  return {
    ...certificate(
      value,
      guards,
      "integrate an analytic quotient by coefficient division",
      detail +
        " On every admitted disk c₀=p₀/q₀ and cⱼ=(pⱼ−Σ qₖcⱼ₋ₖ)/q₀. The primitive increment has coefficient cⱼ/(j+1) at degree j+1. Successive increments continue the same primitive along each fixed anchor segment; differentiating recovers the submitted quotient.",
      {
        recurrence: "Q C = P",
        anchors,
        endpoint,
        representation: "convergent series",
      },
    ),
    complexVariable: endpoint === x,
  };
}
