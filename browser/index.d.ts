export type MathJSON =
  number | string | { num: string } | readonly [string, ...MathJSON[]];
export interface Context {
  domains: Readonly<Record<string, "R" | "Z">>;
  premises: readonly MathJSON[];
  settings: Record<string, never>;
}
export type Request = { context: Context; input: MathJSON } & (
  | { operation: "compute"; relation: "defined_and_equal" }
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
