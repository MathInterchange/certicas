// Display the complete submitted expression alongside its lossless source.
const symbols = {
  Pi: "\\pi",
  PositiveInfinity: "\\infty",
  NegativeInfinity: "-\\infty",
};
function name(s) {
  return String(s).replace(/[^A-Za-z0-9 .,+-]/g, " ");
}
export function coverageDisplay(value) {
  if (typeof value === "string") return symbols[value] ?? name(value);
  if (typeof value === "number") return String(value);
  if (value?.num !== undefined) return name(value.num);
  if (!Array.isArray(value)) {
    if (value?.kind === "inverse_laplace")
      return coverageDisplay([
        "InverseLaplaceTransform",
        value.input,
        value.frequency,
        value.timeVariable,
      ]);
    if (value?.kind === "solve_pde") return coverageDisplay(value.equation);
    if (value?.kind === "compiled_jacobian_sample")
      return "J\\in\\mathbb{R}^{" + value.shape.join("\\times ") + "}";
    if (value?.kind === "brusselator_jacobian")
      return value.output === "callable"
        ? "J_{f}"
        : "\\sum_{k=1}^{1000}\\operatorname{tr} J_f(X_k)";
    return "\\text{" + name(value?.kind ?? "structured result") + "}";
  }
  const [head, ...args] = value;
  const parts = args.map(coverageDisplay);
  const [first, second] = parts;
  if (head === "InverseLaplaceTransform" && parts.length === 3)
    return (
      "\\mathcal{L}^{-1}_{" +
      second +
      "\\to " +
      parts[2] +
      "}\\left[" +
      first +
      "\\right]"
    );
  if (head === "Integrate" || head === "Sum") {
    const bounds = args[1];
    if (bounds?.[0] === "Tuple" && bounds.length === 4) {
      const [v, lo, hi] = bounds.slice(1).map(coverageDisplay);
      return head === "Integrate"
        ? "\\int_{" + lo + "}^{" + hi + "}" + first + "\\,\\mathrm{d}" + v
        : "\\sum_{" + v + "=" + lo + "}^{" + hi + "}" + first;
    }
  }
  if (head === "Union") return parts.join("\\cup ");
  if (head === "Interval" && args.length === 2) {
    const isOpen = (v) => Array.isArray(v) && v[0] === "Open" && v.length === 2;
    const endpoint = (v) => coverageDisplay(isOpen(v) ? v[1] : v);
    return (
      (isOpen(args[0]) ? "(" : "[") +
      args.map(endpoint).join(",") +
      (isOpen(args[1]) ? ")" : "]")
    );
  }
  if (head === "Power") return "\\left(" + first + "\\right)^{" + second + "}";
  if (["Divide", "Rational"].includes(head))
    return "\\frac{" + first + "}{" + second + "}";
  if (head === "Negate") return "-\\left(" + first + "\\right)";
  const signs = {
    Add: "+",
    Subtract: "-",
    Multiply: "\\,",
    Equal: "=",
    Greater: ">",
    Less: "<",
  };
  if (Object.hasOwn(signs, head))
    return "\\left(" + parts.join(signs[head]) + "\\right)";
  return (
    "\\operatorname{" + name(head) + "}\\left(" + parts.join(",") + "\\right)"
  );
}
