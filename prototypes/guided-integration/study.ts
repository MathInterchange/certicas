import { checkEqual, checkPrimitive } from "./check.ts";
import {
  derivative,
  read,
  signs,
  subst,
  Unsupported,
  type Expr,
  type Variable,
} from "./expressions.ts";
import { compileRules, type Pattern } from "./matcher.ts";
import { suggestRewrite } from "./rewrite.ts";
import { parse } from "./notation.ts";

const v = { slot: "variable" },
  n = { slot: "power" },
  a = { slot: "constant" };
const cos2: Pattern = ["Power", ["Cos", v], 2];
const oddSine: Pattern = ["Power", ["Sin", v], n];
const recognize = compileRules(
  [
    {
      id: "substitute.cosine",
      pattern: ["Divide", oddSine, ["Add", a, cos2]],
      guard: (b) =>
        Number.isInteger(b.get("power")) &&
        Number(b.get("power")) % 2 === 1 &&
        typeof b.get("constant") === "number" &&
        typeof b.get("variable") === "string" &&
        b.get("variable") !== "C",
    },
    {
      id: "by_parts.product",
      pattern: ["Multiply", v, ["Exp", v], { rest: "factors" }],
      guard: (b) =>
        typeof b.get("variable") === "string" && b.get("variable") !== "C",
    },
    {
      id: "rewrite.quotient",
      pattern: ["Divide", { slot: "top" }, { slot: "bottom" }],
    },
  ],
  "scalar-ac",
);
const hints: Record<string, readonly string[]> = {
  "substitute.cosine": [
    "Can you keep one sine factor for the differential?",
    "Express the remaining even power of sine using cosine.",
    "Try t = cos(x). What is dt/dx?",
  ],
  "by_parts.product": [
    "Which factor gets simpler when differentiated?",
    "Recall the derivative of a product.",
    "Try differentiating the polynomial factor and integrating the exponential.",
  ],
  "rewrite.quotient": [
    "Compare numerator and denominator degrees.",
    "Can you extract a polynomial part?",
    "Check your rewrite by bringing it to a common denominator.",
  ],
  "recognize.primitive": [
    "Which derivative rules fit this expression?",
    "Try linearity or the chain rule.",
    "Differentiate your candidate and compare it with the current integrand.",
  ],
};
export const exercises = Object.freeze({
  trig: parse("sin(x)^3/(1+cos(x)^2)", "x"),
  parts: parse("x*exp(x)", "x"),
});

type Move =
  | { kind: "substitute"; value: Expr; differential: Expr; transformed: Expr }
  | { kind: "by_parts"; u: Expr; vPrime: Expr; uPrime: Expr; v: Expr }
  | { kind: "rewrite" | "primitive"; value: Expr };
type Frame =
  | { kind: "substitute"; value: Expr }
  | { kind: "by_parts"; boundary: Expr };
type Assessment = ReturnType<typeof checkEqual>;
type State = Readonly<{
  variable: Variable;
  integrand: Expr;
  revision: number;
  answer?: Expr;
}>;
const proven = (): Assessment => ({
  status: "proven",
  reason: "exact_identity",
});

export function start(integrand: Expr) {
  const original = read(integrand, "x");
  signs(original);
  const problem = Object.freeze({
    goal: "primitive",
    variable: "x",
    domain: "realLine",
    constants: Object.freeze(["C"]),
    integrand: original,
  } as const);
  let state: State = Object.freeze({
    variable: "x",
    integrand: original,
    revision: 0,
  });
  const frames: Frame[] = [];
  function methods() {
    const { matches, complete } = recognize(state.integrand);
    return {
      suggestions: matches.map((m) => m.id),
      candidates: matches.map((m) => ({
        kind: m.id,
        params: Object.fromEntries(m.bindings),
      })),
      complete,
    };
  }
  function hint(level: number) {
    if (!Number.isInteger(level) || level < 1 || level > 3)
      throw RangeError("Hint level must be 1, 2 or 3");
    const method = methods().suggestions[0] ?? "recognize.primitive";
    return {
      kind: method + ".hint." + level,
      params: { variable: state.variable },
      fallback: hints[method][level - 1].replace(
        "cos(x)",
        "cos(" + state.variable + ")",
      ),
    };
  }
  function certify(candidate: unknown) {
    return checkPrimitive(original, candidate, "x");
  }

  function submit(from: State, move: Move) {
    const checks: { claim: string; assessment: Assessment }[] = [];
    function result(assessment: Assessment) {
      return { state, checks, assessment };
    }
    function check(claim: string, assessment: Assessment) {
      checks.push({ claim, assessment });
      return assessment.status === "proven";
    }
    if (from !== state || state.answer !== undefined)
      return result({
        status: "unchecked",
        reason: "Stale or completed study state",
      });
    const v = from.variable;
    const next = (input: Expr) => read(input, v);
    let variable = v,
      after = from.integrand,
      answer: Expr | undefined,
      frame: Frame | undefined;
    try {
      switch (move.kind) {
        case "substitute": {
          if (v !== "x")
            throw new Unsupported("A fresh substitution variable is required");
          const g = next(move.value),
            differential = next(move.differential);
          signs(g);
          const transformed = read(move.transformed, "t");
          // This first slice checks global primitives. The new integrand must be smooth over R.
          signs(transformed);
          if (
            !check(
              "differential",
              checkEqual(derivative(g, "x"), differential, "x"),
            )
          )
            return result(checks.at(-1)!.assessment);
          const pullback: Expr = [
            "Multiply",
            subst(transformed, "t", g),
            differential,
          ];
          if (!check("pullback", checkEqual(from.integrand, pullback, "x")))
            return result(checks.at(-1)!.assessment);
          after = transformed;
          variable = "t";
          frame = { kind: "substitute", value: g };
          break;
        }
        case "by_parts": {
          const u = next(move.u),
            vp = next(move.vPrime),
            du = next(move.uPrime),
            primitive = next(move.v);
          if (
            !check(
              "product",
              checkEqual(from.integrand, ["Multiply", u, vp], v),
            ) ||
            !check("u_derivative", checkPrimitive(du, u, v)) ||
            !check("v_derivative", checkPrimitive(vp, primitive, v))
          )
            return result(checks.at(-1)!.assessment);
          frame = { kind: "by_parts", boundary: ["Multiply", u, primitive] };
          after = next(["Multiply", du, primitive]);
          break;
        }
        case "rewrite": {
          after = next(move.value);
          if (!check("defined_and_equal", checkEqual(from.integrand, after, v)))
            return result(checks.at(-1)!.assessment);
          break;
        }
        case "primitive": {
          let candidate = next(move.value);
          if (
            !check(
              "subgoal_primitive",
              checkPrimitive(from.integrand, candidate, v),
            )
          )
            return result(checks.at(-1)!.assessment);
          for (let i = frames.length - 1; i >= 0; i--) {
            const f = frames[i];
            if (f.kind === "substitute") {
              candidate = read(subst(candidate, "t", f.value), "x");
              variable = "x";
            } else
              candidate = read(["Subtract", f.boundary, candidate], variable);
          }
          if (!check("original_primitive", certify(candidate)))
            return result(checks.at(-1)!.assessment);
          answer = candidate;
          after = original;
          break;
        }
        default:
          throw new Unsupported("Unknown teaching move");
      }
      if (frame) frames.push(frame);
      state = Object.freeze({
        integrand: after,
        variable,
        revision: state.revision + 1,
        answer,
      });
      return result(proven());
    } catch (e) {
      if (!(e instanceof Unsupported)) throw e;
      return result({ status: "unchecked", reason: e.message });
    }
  }
  return {
    problem,
    current: () => state,
    methods,
    hint,
    suggestRewrite: () => suggestRewrite(state.integrand),
    submit,
    certify,
  };
}
