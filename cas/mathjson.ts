import { Unsupported } from "../prototypes/guided-integration/expressions.ts";
import type { Formula } from "./logarithmic.ts";
import type { Json } from "./trace.ts";

export function latex(a: Formula): string {
  if (a === "Pi") return "\\pi";
  if (typeof a !== "object") return String(a);
  if (a[0] === "List" && a.length === 1) return "\\left(\\right)";
  if (!Array.isArray(a) || typeof a[0] !== "string" || a.length < 2)
    throw new Unsupported("Unsupported MathJSON display form");
  if (
    a[0] === "Apply" &&
    a.length === 3 &&
    typeof a[1] === "object" &&
    a[1][0] === "Function" &&
    a[1].length === 3
  )
    return (
      "\\left." +
      latex(a[1][1]) +
      "\\right|_{" +
      latex(a[1][2]) +
      "=" +
      latex(a[2]) +
      "}"
    );
  if (
    ["EllipticF", "EllipticE", "Polygamma", "HypergeometricPFQ"].includes(
      a[0],
    ) ||
    (a[0] === "LaurentPoleSum" && a.length === 4)
  )
    return (
      "\\operatorname{" +
      a[0] +
      "}\\left(" +
      a.slice(1).map(latex).join(",") +
      "\\right)"
    );
  if (a[0] === "LauricellaParameterDerivative" && a.length === 4)
    return (
      "\\operatorname{D}_{b}F_D\\left(" +
      a.slice(1).map(latex).join(",") +
      "\\right)"
    );
  if (a[0] === "LerchPhi" && a.length === 4)
    return "\\Phi\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (a[0] === "ConfluentEulerMoment" && a.length === 5)
    return (
      "\\operatorname{CE}\\left(" + a.slice(1).map(latex).join(",") + "\\right)"
    );
  if (a[0] === "BinomialKummerMoment" && a.length === 10)
    return (
      "\\operatorname{BK}\\left(" + a.slice(1).map(latex).join(",") + "\\right)"
    );
  if (a[0] === "LauricellaFD" && a.length === 5 && Array.isArray(a[2]))
    return (
      "F_D^{(" +
      String(a[2].length - 1) +
      ")}\\left(" +
      a.slice(1).map(latex).join(",") +
      "\\right)"
    );
  if (["HurwitzZeta", "ExpIntegralE"].includes(a[0]) && a.length === 3)
    return (
      "\\operatorname{" +
      a[0] +
      "}\\left(" +
      a.slice(1).map(latex).join(",") +
      "\\right)"
    );
  if (a[0] === "LowerGamma" && a.length === 3)
    return "\\gamma\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (a[0] === "Gamma" && a.length === 3)
    return "\\Gamma\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (a[0] === "TaylorTransport" && a.length === 8)
    return (
      "\\mathcal{T}_{h\\to x}\\!\\left[P=" +
      latex(a[4]) +
      ",\\;R=" +
      latex(a[5]) +
      ",\\;V(x)=" +
      latex(a[6]) +
      "\\right]"
    );
  if (a[0] === "RegularWaveChart" && a.length === 5)
    return (
      "\\operatorname{RegularWaveChart}\\left(" +
      a.slice(1).map(latex).join(",") +
      "\\right)"
    );
  if (a[0] === "List")
    return "\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (a[0] === "Which" && a.length === 5 && a[3] === "True")
    return (
      "\\begin{cases}" +
      latex(a[2]) +
      "&" +
      latex(a[1]) +
      "\\\\ " +
      latex(a[4]) +
      "&\\text{otherwise}\\end{cases}"
    );
  if (
    ["AlgebraicLogSum", "ComplexLogSum", "RealPoleLogSum"].includes(a[0]) &&
    a.length === 4 &&
    Array.isArray(a[1]) &&
    Array.isArray(a[2])
  ) {
    const polynomial = (entries: readonly Formula[]) =>
      entries
        .slice(1)
        .map((c, i) =>
          c === 0
            ? ""
            : latex(c) + (i ? "r" + (i === 1 ? "" : "^{" + i + "}") : ""),
        )
        .filter(Boolean)
        .join("+")
        .replaceAll("+-", "-") || "0";
    if (a[0] === "RealPoleLogSum") {
      const arg = latex(a[3]) + "-r";
      return (
        "\\sum_{" +
        polynomial(a[1]) +
        "=0}(" +
        polynomial(a[2]) +
        ")\\begin{cases}\\tfrac12\\operatorname{Log}((" +
        arg +
        ")^2)&r\\in\\mathbb R\\\\ \\operatorname{Log}(" +
        arg +
        ")&r\\notin\\mathbb R\\end{cases}"
      );
    }
    return (
      "\\sum_{r\\in\\mathbb C:\\," +
      polynomial(a[1]) +
      (a[0] === "AlgebraicLogSum"
        ? "=0}\\operatorname{Re}\\!\\left[ ("
        : "=0}\\left[ (") +
      polynomial(a[2]) +
      ")\\operatorname{Log}(" +
      latex(a[3]) +
      "-r)\\right]"
    );
  }
  const [op, l, r] = a,
    left = latex(l);
  if (
    op === "Sum" &&
    a.length === 3 &&
    Array.isArray(r) &&
    r.length === 4 &&
    r[0] === "Limits"
  ) {
    return (
      "\\sum_{" +
      latex(r[1]) +
      "=" +
      latex(r[2]) +
      "}^{" +
      latex(r[3]) +
      "}\\left(" +
      left +
      "\\right)"
    );
  }
  if (op === "Binomial" && a.length === 3)
    return "\\binom{" + left + "}{" + latex(r) + "}";
  if (op === "Integrate" && a.length === 3)
    return "\\int " + left + "\\,\\mathrm{d}" + latex(r);
  if (op === "Factorial" && a.length === 2)
    return "\\left(" + left + "\\right)!";
  if (op === "BesselJ" && a.length === 3)
    return "J_{" + left + "}\\!\\left(" + latex(r) + "\\right)";
  if (op === "Hypergeometric2F1" && a.length === 5)
    return "{}_2F_1\\!\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (op === "Im" && a.length === 2) return "\\Im\\left(" + left + "\\right)";
  if (op === "Re" && a.length === 2) return "\\Re\\left(" + left + "\\right)";
  if (op === "Hypergeometric1F2" && a.length === 5)
    return "{}_1F_2\\!\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (op === "Hypergeometric1F1" && a.length === 4)
    return "{}_1F_1\\!\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (op === "AppellF1" && a.length === 7)
    return "F_1\\!\\left(" + a.slice(1).map(latex).join(",") + "\\right)";
  if (op === "Element" && a.length === 3)
    return left + "\\in " + (r === "Integers" ? "\\mathbb{Z}" : latex(r));
  if (op === "Not" && a.length === 2) return "\\neg\\left(" + left + "\\right)";
  if ((op === "And" || op === "Or") && a.length >= 3)
    return (
      "\\left(" +
      a
        .slice(1)
        .map(latex)
        .join(op === "And" ? "\\;\\land\\;" : "\\;\\lor\\;") +
      "\\right)"
    );
  const relation: Record<string, string> = {
    Equal: "=",
    NotEqual: "\\ne ",
    Greater: ">",
    Less: "<",
    GreaterEqual: "\\geq ",
    LessEqual: "\\leq ",
  };
  if (a.length === 3 && Object.hasOwn(relation, op))
    return left + relation[op] + latex(r);
  if (
    [
      "FresnelC",
      "FresnelS",
      "Erf",
      "Erfi",
      "SinIntegral",
      "CosIntegral",
      "SinhIntegral",
      "CoshIntegral",
    ].includes(op)
  )
    return "\\operatorname{" + op + "}\\left(" + left + "\\right)";
  if (op === "LogarithmicIntegral")
    return "\\operatorname{li}\\left(" + left + "\\right)";
  if (op === "ExpIntegralEi")
    return "\\operatorname{Ei}\\left(" + left + "\\right)";
  if (op === "Sqrt") return "\\sqrt{" + left + "}";
  if (op === "Abs") return "\\left|" + left + "\\right|";
  if (op === "Negate") return "-\\left(" + left + "\\right)";
  if (op === "Divide") return "\\frac{" + left + "}{" + latex(r) + "}";
  if (op === "Power") return "\\left(" + left + "\\right)^{" + latex(r) + "}";
  const sign = { Add: "+", Subtract: "-", Multiply: "\\," }[
    op as "Add" | "Subtract" | "Multiply"
  ];
  if (sign) return "\\left(" + left + sign + latex(r) + "\\right)";
  return "\\" + op.toLowerCase() + "\\left(" + left + "\\right)";
}

export function mathExpression(f: Formula) {
  return {
    latex: latex(f),
    source: { syntax: "MathJSON", text: JSON.stringify(f) },
  };
}

export function realContext(
  names: string[],
  integers: readonly string[] = [],
  complex: readonly string[] = [],
) {
  const variables = names.map<Json>((name) => ({
    name,
    membership: {
      kind: "OMA",
      applicant: { kind: "OMS", cd: "set1", name: "in" },
      arguments: [
        { kind: "OMV", name },
        {
          kind: "OMS",
          cd: "setname1",
          name: integers.includes(name)
            ? "Z"
            : complex.includes(name)
              ? "C"
              : "R",
        },
      ] satisfies [Json, Json],
    },
  }));
  const base = "http://www.openmath.org/cd";
  const dictionaries = [
    {
      base,
      cd: "set1",
      sha256:
        "6d4995d2e7f1f24e062f52f600f33cceabe24e3055927e668dbea6a5dd0c5ea2",
    },
    {
      base,
      cd: "setname1",
      sha256:
        "746cc460c6aec8601d72dbfe16b99451dcd24f165b2d9ec4f77b4f391bd54abd",
    },
  ];

  return { variables, dictionaries };
}
