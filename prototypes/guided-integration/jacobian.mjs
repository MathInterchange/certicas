import { createInterface } from "node:readline/promises";
import { stdin, stdout } from "node:process";
import { realMap } from "./differentiation.ts";
import { parse, print } from "./notation.ts";

const axes = ["r", "theta"];
const polar = realMap(
  axes,
  ["r*cos(theta)", "r*sin(theta)"].map((s) => parse(s, axes)),
);
const demo = process.argv.includes("--demo");
const rl = demo ? undefined : createInterface({ input: stdin, output: stdout });
const answers = ["cos(theta)", "-r*sin(theta)", "sin(theta)", "r*cos(theta)"];
console.log("Polar map on R²: F(r,theta) = (r*cos(theta), r*sin(theta)).");
console.log(
  "Build the Jacobian in coordinate order (r, theta). Enter ? for a hint.",
);
const proposed = [];
try {
  for (const [i, component] of polar.outputs.entries()) {
    const row = [];
    for (const axis of axes) {
      const question = "d(" + print(component) + ")/d" + axis + " = ";
      for (;;) {
        const input = demo ? answers.shift() : await rl.question(question);
        if (demo) console.log(question + input);
        if (input.trim() === "?") {
          console.log(
            "Hold " +
              axes.find((name) => name !== axis) +
              " fixed and differentiate the product.",
          );
          continue;
        }
        try {
          const entry = parse(input, axes);
          const result = polar.checkPartial(i, axis, entry);
          console.log(JSON.stringify(result));
          if (result.status === "proven") {
            row.push(entry);
            break;
          }
        } catch (err) {
          console.log(err.message);
        }
        if (demo) throw Error("The worked answer failed verification");
      }
    }
    proposed.push(row);
  }
  console.log(
    "Jacobian:",
    proposed.map((row) => row.map(print)),
  );
  console.log("Matrix check:", polar.checkJacobian(proposed).assessment.status);
} finally {
  rl?.close();
}
