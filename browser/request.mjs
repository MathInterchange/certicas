import { Unsupported } from "../prototypes/guided-integration/expressions.ts";
import { publicCommands, publicRelations } from "./public-operations.mjs";
const argumentsByHead = new Map();
for (const [arity, heads] of [
  [
    1,
    "Real Negate Square Abs Sin Cos Tan Cot Sec Csc Sinh Cosh Tanh Coth Sech Csch Arcsin Arccos Arctan Arccot Arcsec Arccsc Arcsinh Arccosh Arctanh Arccoth Arcsech Arccsch Exp Ln Sqrt Erf Erfc Erfi FresnelC FresnelS ExpIntegralEi LogarithmicIntegral SinIntegral CosIntegral SinhIntegral CoshIntegral LambertW Re Im Expand Simplify IsPrime FactorInteger f g",
  ],
  [
    2,
    "Subtract Divide Rational Power Polygamma EllipticE EllipticF RootSum Function ExpIntegralE Gamma HurwitzZeta PolyLog FormalDerivativeAt Equal NotEqual Less Greater LessEqual GreaterEqual Element HolomorphicExpression PartialFraction GroebnerBasis Solve Limit KroneckerDelta Dirac",
  ],
  [3, "HypergeometricPFQ LaplaceTransform InverseLaplaceTransform ZTransform InverseZTransform"],
  [4, "Series"],
])
  for (const head of heads.split(" ")) argumentsByHead.set(head, arity);
const record = (x) => x !== null && typeof x === "object" && !Array.isArray(x);

function keys(object, names) {
  if (!record(object) || Object.keys(object).some((k) => !names.includes(k)))
    throw TypeError("Unexpected request fields");
}
function expression(f, names, predicate = false) {
  if (
    Number.isSafeInteger(f) ||
    (record(f) &&
      Object.keys(f).length === 1 &&
      typeof f.num === "string" &&
      /^-?[0-9]{1,2048}$/.test(f.num))
  )
    return;
  if (
    typeof f === "string" &&
    (names.includes(f) ||
      [
        "Pi",
        "ExponentialE",
        "ImaginaryUnit",
        "PositiveInfinity",
        "NegativeInfinity",
        ...(predicate ? ["Reals", "Integers", "True", "False"] : []),
      ].includes(f))
  )
    return;
  if (
    !Array.isArray(f) ||
    typeof f[0] !== "string" ||
    !/^[A-Za-z][A-Za-z0-9]*$/.test(f[0])
  )
    throw TypeError(
      "Expected MathJSON with exact integer literals and declared symbols",
    );
  const arity = f.length - 1;
  const n = argumentsByHead.get(f[0]);
  if (
    n !== undefined
      ? arity !== n
      : f[0] === "List"
        ? false
        : ["Multiply", "Add", "And", "Or"].includes(f[0])
          ? arity < 2
          : !predicate || arity < 1
  )
    throw TypeError("Unsupported MathJSON head or arity: " + f[0]);
  if (f[0] === "Function") {
    const binder = f[2];
    if (
      typeof binder !== "string" ||
      !/^[A-Za-z][A-Za-z0-9_]*$/.test(binder) ||
      ["Pi", "ExponentialE", "ImaginaryUnit", "True", "False"].includes(binder)
    )
      throw TypeError("Expected a variable as the function binder");
    return expression(f[1], [...names, binder], predicate);
  }
  for (const arg of f.slice(1)) expression(arg, names, predicate);
}

export function validate(request) {
  keys(request, ["context", "operation", "input", "relation", "variable"]);
  const { context, input, operation, variable, relation } = request;
  keys(context, ["domains", "premises", "settings"]);
  const { domains, settings, premises: declared } = context;
  if (!record(domains) || !Array.isArray(declared) || !record(settings))
    throw TypeError("Supply domains, premises and settings");
  if (Object.keys(settings).length)
    throw new Unsupported("This adapter supports default settings only");
  const names = Object.keys(domains);
  if (
    !names.every(
      (v) =>
        /^[a-zA-Z][a-zA-Z0-9_]*$/.test(v) &&
        ![
          "Pi",
          "ExponentialE",
          "ImaginaryUnit",
          "True",
          "False",
          "Reals",
          "Integers",
          "PositiveInfinity",
          "NegativeInfinity",
        ].includes(v) &&
        ["R", "Z", "C"].includes(domains[v]),
    )
  )
    throw TypeError("Expected named real, integer or complex variables");
  if (
    operation === "integrate"
      ? variable !== "x" ||
        domains.x !== "R" ||
        relation !== "derivative_equals_input"
      : operation === "differentiate"
        ? typeof variable !== "string" ||
          domains[variable] !== "R" ||
          relation !== "defined_and_equal"
        : operation !== "compute" ||
          variable !== undefined ||
          !publicRelations.includes(relation) ||
          (relation !== "defined_and_equal" &&
            !(Array.isArray(input) && Object.hasOwn(publicCommands, input[0])))
  )
    throw new Unsupported("Unsupported operation, variable or relation");
  expression(input, names);
  for (const p of declared) expression(p, names, true);
}
