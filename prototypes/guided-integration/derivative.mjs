import { realMap } from "./differentiation.ts";
import { parse, print } from "./notation.ts";

const [expression, variable = "x", ...extra] = process.argv.slice(2);
if (!expression || extra.length) {
  console.error('Usage: node derivative.mjs "expression" [variable]');
  process.exitCode = 1;
} else {
  try {
    const map = realMap([variable], [parse(expression, variable)]);
    function show(step) {
      for (const child of step.children) show(child);
      console.log(
        `d/d${step.variable} ${print(step.expression)} = ${print(step.result)} [${step.rule}]`,
      );
    }
    show(map.partialSteps(0, variable));
  } catch (error) {
    console.error(error instanceof Error ? error.message : String(error));
    process.exitCode = 1;
  }
}
