import { checkEqual } from "./check.ts";
import {
  derivative,
  read,
  signs,
  Unsupported,
  type Expr,
  type Op,
} from "./expressions.ts";

type Assessment = ReturnType<typeof checkEqual>;
export type DifferentiationRule =
  | "variable"
  | "constant"
  | "sum"
  | "difference"
  | "product"
  | "quotient"
  | "power"
  | "negation"
  | "sine-chain"
  | "cosine-chain"
  | "exponential-chain"
  | "arctangent-chain";
export type DifferentiationStep = {
  expression: Expr;
  variable: string;
  rule: DifferentiationRule;
  result: Expr;
  children: DifferentiationStep[];
};

const differentiationRules: Record<Op, DifferentiationRule> = {
  Add: "sum",
  Subtract: "difference",
  Multiply: "product",
  Divide: "quotient",
  Power: "power",
  Negate: "negation",
  Sin: "sine-chain",
  Cos: "cosine-chain",
  Exp: "exponential-chain",
  Arctan: "arctangent-chain",
};

const unchecked = (reason: string): Assessment => ({
  status: "unchecked",
  reason,
});

// These reductions are applied only after checking smoothness of the original map.
function reduce(op: Op, a: Expr, b?: Expr): Expr {
  if (typeof a === "number" && typeof b === "number") {
    const result =
      op === "Add"
        ? a + b
        : op === "Subtract"
          ? a - b
          : op === "Multiply"
            ? a * b
            : op === "Power"
              ? a ** b
              : NaN;
    if (Number.isSafeInteger(result)) return result;
  }
  if (op === "Negate") {
    if (typeof a === "number") return -a;
    if (typeof a === "object" && a[0] === "Negate") return a[1];
  }
  if (op === "Add" && a === 0) return b!;
  if ((op === "Add" || op === "Subtract") && b === 0) return a;
  if (op === "Subtract" && a === 0) return reduce("Negate", b!);
  if (op === "Multiply") {
    if (a === 0 || b === 0) return 0;
    if (a === 1) return b!;
    if (b === 1) return a;
  }
  if (op === "Divide" && a === 0) return 0;
  if ((op === "Power" || op === "Divide") && b === 1) return a;
  return b === undefined ? [op, a] : [op, a, b];
}
function compact(f: Expr): Expr {
  if (typeof f !== "object") return f;
  const [op, a, b] = f;
  return reduce(op, compact(a), b === undefined ? undefined : compact(b));
}

function determinant(rows: readonly (readonly Expr[])[]): Expr {
  if (rows.length === 1) return rows[0][0];
  return rows[0].reduce<Expr>((sum, entry, j) => {
    if (entry === 0) return sum;
    const minor = rows
      .slice(1)
      .map((row) => row.filter((_, column) => column !== j));
    const term = reduce("Multiply", entry, determinant(minor));
    return reduce(j % 2 ? "Subtract" : "Add", sum, term);
  }, 0);
}

// Coordinates are ordered independent real variables. C is a fixed real parameter.
export function realMap(names: readonly string[], components: readonly Expr[]) {
  if (
    !Array.isArray(names) ||
    names.length === 0 ||
    !Array.from(names).every(
      (s) =>
        typeof s === "string" && /^[A-Za-z][A-Za-z0-9_]*$/.test(s) && s !== "C",
    ) ||
    new Set(names).size !== names.length
  )
    throw new RangeError("Expected distinct coordinate names (C is reserved)");
  if (!Array.isArray(components) || components.length === 0)
    throw new RangeError("Expected at least one output component");
  const coordinates = Object.freeze([...names]);
  const outputs = Object.freeze(
    Array.from(components, (f) => {
      const original = read(f, coordinates);
      signs(original);
      return original;
    }),
  );

  function diff(f: Expr, axis: string) {
    if (!coordinates.includes(axis))
      throw new RangeError("Unknown coordinate: " + axis);
    return read(compact(derivative(f, axis)), coordinates);
  }
  function partial(row: number, axis: string) {
    if (!Number.isInteger(row) || row < 0 || row >= outputs.length)
      throw new RangeError("Invalid output index");
    return diff(outputs[row], axis);
  }
  function partialSteps(row: number, axis: string): DifferentiationStep {
    const result = partial(row, axis);
    function trace(expression: Expr): DifferentiationStep {
      if (typeof expression !== "object")
        return {
          expression,
          variable: axis,
          rule: expression === axis ? "variable" : "constant",
          result: expression === axis ? 1 : 0,
          children: [],
        };
      const [op, a, b] = expression;
      const children = [trace(a)];
      if (op === "Add" || op === "Subtract" || op === "Multiply" || op === "Divide")
        children.push(trace(b));
      return {
        expression,
        variable: axis,
        rule: differentiationRules[op],
        result: compact(derivative(expression, axis)),
        children,
      };
    }
    return { ...trace(outputs[row]), result };
  }
  function checkPartialSteps(row: number, axis: string, proposal: unknown) {
    // Validate the requested output and domain before inspecting a proposal.
    partial(row, axis);
    type Outcome = {
      assessment:
        | Assessment
        | { status: "refuted" | "unchecked"; reason: string };
      path: number[];
    };
    function check(
      expression: Expr,
      candidate: unknown,
      path: number[],
    ): Outcome {
      const fail = (
        status: "refuted" | "unchecked",
        reason: string,
      ): Outcome => ({
        assessment: { status, reason },
        path,
      });
      if (
        typeof candidate !== "object" ||
        candidate === null ||
        Array.isArray(candidate)
      )
        return fail("unchecked", "Expected a differentiation step");
      if (
        !("expression" in candidate) ||
        !("variable" in candidate) ||
        !("rule" in candidate) ||
        !("result" in candidate) ||
        !("children" in candidate) ||
        !Array.isArray(candidate.children)
      )
        return fail("unchecked", "Incomplete differentiation step");
      let claimedExpression: Expr;
      let claimedResult: Expr;
      try {
        claimedExpression = read(candidate.expression, coordinates);
        claimedResult = read(candidate.result, coordinates);
      } catch (e) {
        if (!(e instanceof Unsupported)) throw e;
        return fail("unchecked", e.message);
      }
      if (JSON.stringify(claimedExpression) !== JSON.stringify(expression))
        return fail("refuted", "Step does not match the requested expression");
      if (candidate.variable !== axis)
        return fail("refuted", "Step uses the wrong differentiation variable");
      const op = typeof expression === "object" ? expression[0] : undefined;
      const rule = op
        ? differentiationRules[op]
        : expression === axis
          ? "variable"
          : "constant";
      if (candidate.rule !== rule)
        return fail("refuted", "Step uses the wrong differentiation rule");
      const operands: Expr[] =
        typeof expression === "object" ? [expression[1]] : [];
      if (
        typeof expression === "object" &&
        (op === "Add" || op === "Subtract" || op === "Multiply" || op === "Divide")
      )
        operands.push(expression[2]);
      if (candidate.children.length !== operands.length)
        return fail("refuted", "Step has the wrong number of prerequisites");
      const childResults: Expr[] = [];
      for (const [index, operand] of operands.entries()) {
        const child = candidate.children[index];
        const checked = check(operand, child, [...path, index]);
        if (checked.assessment.status !== "proven") return checked;
        // A proven child has already been checked for this field and its syntax.
        if (
          typeof child !== "object" ||
          child === null ||
          !("result" in child)
        )
          return fail("unchecked", "Incomplete differentiation prerequisite");
        childResults.push(read(child.result, coordinates));
      }
      let expected: Expr;
      if (typeof expression !== "object") {
        expected = expression === axis ? 1 : 0;
      } else {
        const [head, a, b] = expression;
        const [da, db] = childResults;
        // Check the local rule from the submitted child results, without
        // invoking the derivative generator for this step.
        switch (head) {
          case "Add":
          case "Subtract":
            expected = [head, da, db];
            break;
          case "Multiply":
            expected = ["Add", ["Multiply", da, b], ["Multiply", a, db]];
            break;
          case "Divide":
            expected = [
              "Divide",
              ["Subtract", ["Multiply", da, b], ["Multiply", a, db]],
              ["Power", b, 2],
            ];
            break;
          case "Power":
            expected =
              b === 1
                ? da
                : ["Multiply", b, ["Multiply", ["Power", a, Number(b) - 1], da]];
            break;
          case "Negate":
            expected = ["Negate", da];
            break;
          case "Sin":
            expected = ["Multiply", ["Cos", a], da];
            break;
          case "Cos":
            expected = ["Negate", ["Multiply", ["Sin", a], da]];
            break;
          case "Exp":
            expected = ["Multiply", expression, da];
            break;
          case "Arctan":
            expected = ["Divide", da, ["Add", 1, ["Power", a, 2]]];
            break;
        }
      }
      return { assessment: checkEqual(claimedResult, expected, coordinates), path };
    }
    return check(outputs[row], proposal, []);
  }
  function jacobian() {
    return outputs.map((_, i) => coordinates.map((axis) => partial(i, axis)));
  }
  function directionalDerivative(
    point: readonly number[],
    direction: readonly number[],
  ) {
    if (
      !Array.isArray(point) ||
      !Array.isArray(direction) ||
      point.length !== coordinates.length ||
      direction.length !== coordinates.length ||
      !Array.from(point).every(Number.isSafeInteger) ||
      !Array.from(direction).every(Number.isSafeInteger)
    )
      throw new RangeError(
        "Expected one safe integer point and direction entry per coordinate",
      );
    const values = new Map(coordinates.map((name, i) => [name, point[i]]));
    function atPoint(expression: Expr): Expr {
      if (typeof expression === "string")
        return values.get(expression) ?? expression;
      if (typeof expression === "number") return expression;
      return [expression[0], ...expression.slice(1).map(atPoint)];
    }
    return jacobian().map((row) =>
      read(
        compact(
          row.reduce<Expr>(
            (sum, entry, i) => [
              "Add",
              sum,
              ["Multiply", atPoint(entry), direction[i]],
            ],
            0,
          ),
        ),
        coordinates,
      ),
    );
  }
  function gradient() {
    if (outputs.length !== 1)
      throw new RangeError("A gradient requires a scalar output");
    return coordinates.map((axis) => partial(0, axis));
  }
  function hessian() {
    return gradient().map((first) =>
      coordinates.map((axis) => diff(first, axis)),
    );
  }
  function jacobianDeterminant() {
    if (coordinates.length !== outputs.length)
      throw new RangeError("A Jacobian determinant requires a square matrix");
    if (coordinates.length > 4)
      throw new Unsupported("Determinant expansion is limited to order four");
    return read(determinant(jacobian()), coordinates);
  }
  function checkPartial(
    row: number,
    axis: string,
    proposed: unknown,
  ): Assessment {
    try {
      return checkEqual(
        partial(row, axis),
        read(proposed, coordinates),
        coordinates,
      );
    } catch (e) {
      if (!(e instanceof Unsupported)) throw e;
      return unchecked(e.message);
    }
  }
  function checkJacobian(proposed: unknown) {
    const entries: {
      row: number;
      coordinate: string;
      assessment: Assessment;
    }[] = [];
    if (
      !Array.isArray(proposed) ||
      proposed.length !== outputs.length ||
      !Array.from(proposed).every(
        (row) => Array.isArray(row) && row.length === coordinates.length,
      )
    )
      return {
        assessment: unchecked(
          "Expected one row per output and one column per coordinate",
        ),
        entries,
      };
    for (const [row] of outputs.entries())
      for (const [column, coordinate] of coordinates.entries())
        entries.push({
          row,
          coordinate,
          assessment: checkPartial(row, coordinate, proposed[row][column]),
        });
    const assessment = entries.find((e) => e.assessment.status === "refuted")
      ?.assessment ??
      entries.find((e) => e.assessment.status === "unchecked")?.assessment ?? {
        status: "proven" as const,
        reason: "all_partial_derivatives_verified",
      };
    return { assessment, entries };
  }
  return {
    coordinates,
    outputs,
    partial,
    partialSteps,
    checkPartialSteps,
    gradient,
    jacobian,
    directionalDerivative,
    hessian,
    jacobianDeterminant,
    checkPartial,
    checkJacobian,
  };
}
