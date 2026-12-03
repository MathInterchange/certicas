export const pin = "128388b28fb59e8f6669bf308efd1071d92e310a";
export const families = {
  A_ffi: 5,
  A_interfaces: 16,
  B: 34,
  C: 13,
  D: 23,
  E: 114,
  F: 639,
  G: 37,
  H: 641,
  I: 14,
  J: 4,
};
export const modes = ["compute-engine", "kernel", "kernel-with-fallback"];

// This decision applies to the frozen statement in every backend.
export function underdeterminedByStatement(row) {
  return row.pin === pin && row.family === "F" && row.index === 608 &&
    row.fixture?.original === "cos(a+b*x)*Derivative(-2)(f)(x)";
}
