export type MathJSON =
  number | string | { num: string } | readonly [string, ...MathJSON[]];
export interface Context {
  domains: Readonly<Record<string, "R" | "Z" | "C">>;
  premises: readonly MathJSON[];
  settings: Record<string, never>;
}
/** Relations a `compute` request may ask the kernel to check. */
export type ComputeRelation =
  | "defined_and_equal"
  | "taylor_expansion"
  | "has_unilateral_laplace_transform"
  | "has_unilateral_z_transform"
  | "complete_solution_set"
  | "reduced_groebner_basis_of_ideal";
export type Request = { context: Context; input: MathJSON } & (
  | { operation: "compute"; relation: ComputeRelation }
  | {
      operation: "differentiate";
      variable: string;
      relation: "defined_and_equal";
    }
  | {
      operation: "integrate";
      variable: "x";
      relation: "derivative_equals_input";
    }
);
export type Trace = Awaited<
  ReturnType<typeof import("../cas/trace.ts").makeTrace>
>;
export interface Budget {
  timeMs?: number;
  memoryBytes?: number;
}
export type FailureCode =
  | "invalid_request"
  | "unsupported"
  | "time_budget"
  | "memory_budget"
  | "kernel_limit"
  | "busy"
  | "internal";
export type Reply =
  | { result: MathJSON; trace: Trace; error?: never }
  | {
      error: { code: FailureCode; message: string };
      result?: never;
      trace?: never;
    };
export function evaluate(
  request: Request | string,
  budget?: Budget,
): Promise<Reply>;
export { encloseSpecial, encloseRootSum } from "../cas/special-interval.ts";
