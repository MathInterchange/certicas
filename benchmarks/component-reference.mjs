// Transport the submitted expression literally to the offline interpreter.
const heads = new Set(
  "Which Apply Function List Equal NotEqual Greater GreaterEqual Less And Or Element RealDefined Min Max Re Im Abs Add Subtract Negate Multiply Divide Power LauricellaFD".split(
    " ",
  ),
);
export function printComponent(f) {
  if (
    f?.[0] !== "Which" ||
    f[1]?.[0] !== "And" ||
    !JSON.stringify(f).includes('"LauricellaFD"')
  )
    return;
  function write(v) {
    if (Number.isSafeInteger(v)) return String(v);
    if (typeof v === "string" && /^[A-Za-z][A-Za-z0-9_]*$/.test(v)) return v;
    if (!Array.isArray(v) || !heads.has(v[0])) return;
    const args = v.slice(1).map(write);
    if (args.some((v) => v === undefined)) return;
    return v[0] + "(" + args.join(",") + ")";
  }
  const text = write(f);
  return text && "ComponentExpression(" + text + ")";
}
