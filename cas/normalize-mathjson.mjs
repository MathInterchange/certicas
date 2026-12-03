export function translate(f) {
  if (!Array.isArray(f)) return f;
  const [h, ...v] = f,
    args = v.map(translate);
  if (h === "Power" && v.length === 2 && v[0] === "ExponentialE")
    return ["Exp", args[1]];
  if (h === "Square" && v.length === 1) return ["Power", args[0], 2];
  if (
    h === "Rational" &&
    v.length === 2 &&
    v.every(Number.isSafeInteger) &&
    v[1] !== 0
  )
    return ["Divide", ...args];
  if ((h === "Add" || h === "Multiply") && args.length >= 2)
    return args.reduce((a, b) => [h, a, b]);
  return [h, ...args];
}
