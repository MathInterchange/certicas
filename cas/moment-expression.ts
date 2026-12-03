import type { Formula } from "./logarithmic.ts";
import { latex } from "./mathjson.ts";
function display(f: Formula): string {
  if (typeof f !== "object") return latex(f);
  if (f[0] === "AppellF1" && f.length === 7)
    return "F_1\\!\\left(" + f.slice(1).map(display).join(",") + "\\right)";
  if (f[0] === "LauricellaFD" && f.length === 5)
    return (
      "F_D^{(3)}\\!\\left(" + f.slice(1).map(display).join(",") + "\\right)"
    );
  if (f[0] === "List") return "(" + f.slice(1).map(display).join(",") + ")";
  if (f[0] === "Function")
    return (
      "\\left(" +
      f.slice(2).map(display).join(",") +
      "\\mapsto " +
      display(f[1]) +
      "\\right)"
    );
  if (f[0] === "Apply")
    return (
      display(f[1]) +
      "\\!\\left(" +
      f.slice(2).map(display).join(",") +
      "\\right)"
    );
  if (f[0] === "Interval") return "[" + f.slice(1).map(display).join(",") + "]";
  if (f[0] === "Min" || f[0] === "Max")
    return (
      "\\" +
      f[0].toLowerCase() +
      "\\left(" +
      f.slice(1).map(display).join(",") +
      "\\right)"
    );
  if (f[0] === "Exists" || f[0] === "ForAll")
    return (
      (f[0] === "Exists" ? "\\exists " : "\\forall ") +
      display(f[1]) +
      "\\; " +
      display(f[2])
    );
  if (f[0] === "Coefficient")
    return (
      "\\left[" +
      display(f[2]) +
      "^{" +
      display(f[3]) +
      "}\\right]" +
      display(f[1])
    );
  if (f[0] === "Not" && f.length === 2)
    return "\\neg\\left(" + display(f[1]) + "\\right)";
  if (f[0] === "Element" && f.length === 3)
    return (
      display(f[1]) +
      "\\in" +
      (f[2] === "Integers"
        ? "\\mathbb{Z}"
        : f[2] === "Reals"
          ? "\\mathbb{R}"
          : display(f[2]))
    );
  const relation: { [key: string]: string } = {
    Greater: ">",
    Less: "<",
    NotEqual: "\\ne ",
  };
  if (f[0] in relation && f.length === 3)
    return display(f[1]) + relation[f[0]] + display(f[2]);
  // Keep nested F1 arguments visible even in a fraction or a case distinction.
  function replace(v: Formula): Formula {
    if (typeof v !== "object") return v;
    return (v[0] === "AppellF1" && v.length === 7) ||
      [
        "LauricellaFD",
        "Function",
        "Apply",
        "Interval",
        "Min",
        "Max",
        "Coefficient",
        "Exists",
        "ForAll",
      ].includes(v[0])
      ? display(v)
      : [v[0], ...v.slice(1).map(replace)];
  }
  return latex(replace(f));
}
export function momentExpression(f: Formula) {
  return {
    latex: display(f),
    source: { syntax: "MathJSON", text: JSON.stringify(f) },
  };
}
