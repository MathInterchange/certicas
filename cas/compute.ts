import { specialMoment } from "./special-moments.ts";
import { cosineTransform } from "./cosine-transform.ts";
import { definiteClassical } from "./definite-classical.ts";
import { standardLimit } from "./standard-limit.ts";
import { definiteMoment } from "./definite-moments.ts";
import { euclideanGCD } from "./euclidean-polynomial.ts";
import type { Formula } from "./logarithmic.ts";

/** Exact proposal and checker for recognized MathJSON operations. */
export function checkedOperation(command: Formula) {
  return (
    standardLimit(command) ??
    cosineTransform(command) ??
    specialMoment(command) ??
    definiteMoment(command) ??
    definiteClassical(command) ??
    euclideanGCD(command)
  );
}
