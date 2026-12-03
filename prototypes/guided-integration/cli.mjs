import { createInterface } from "node:readline";
import { parse, print } from "./notation.ts";
import { exercises, start } from "./study.ts";

const [exercise = "trig", mode] = process.argv.slice(2);
if (!Object.hasOwn(exercises, exercise) || (mode && mode !== "--demo")) {
  console.error("Usage: node cli.mjs [trig|parts] [--demo]");
  process.exit(1);
}
const session = start(exercises[exercise]);
const demos = {
  trig: [
    "hint 1",
    "substitute cos(x); sin(x); (t^2-1)/(1+t^2)",
    "substitute cos(x); -sin(x); (t^2-1)/(1+t^2)",
    "rewrite 1-2/(1+t^2)",
    "primitive t-2*atan(t)+C",
  ],
  parts: ["hint 1", "parts x; exp(x); 1; exp(x)", "primitive exp(x)"],
};
const help =
  "Commands: hint 1..3 | methods | suggest | substitute g; dg/dx; new integrand in t | parts u; v'; u'; v | rewrite expression | primitive subgoal answer | answer original answer | quit";
function showGoal() {
  const s = session.current();
  if (s.answer !== undefined)
    console.log("Checked primitive:", print(s.answer));
  else console.log("Find a primitive in", s.variable, "of", print(s.integrand));
}
function submit(line) {
  const [cmd, ...rest] = line.trim().split(/\s+/),
    text = rest.join(" ");
  if (!cmd) return;
  if (cmd === "help") {
    console.log(help);
    return;
  }
  if (cmd === "methods") {
    console.log(
      session.methods().suggestions.join(", ") || "recognize.primitive",
    );
    return;
  }
  if (cmd === "suggest") {
    const { proposal, complete } = session.suggestRewrite();
    console.log(
      proposal
        ? proposal.rule +
            " at [" +
            proposal.path +
            "]: " +
            print(proposal.after)
        : complete
          ? "No rewrite found"
          : "Search budget exhausted",
    );
    return;
  }
  if (cmd === "hint") {
    console.log(session.hint(Number(text || 1)).fallback);
    return;
  }
  const state = session.current(),
    p = (s) => parse(s, state.variable);
  if (cmd === "answer") {
    console.log(
      "Original problem:",
      JSON.stringify(session.certify(parse(text, "x"))),
    );
    return;
  }
  let move;
  const parts = text.split(";");
  if (cmd === "substitute" && parts.length === 3) {
    move = {
      kind: cmd,
      value: p(parts[0]),
      differential: p(parts[1]),
      transformed: parse(parts[2], "t"),
    };
  } else if (cmd === "parts" && parts.length === 4) {
    const [u, vPrime, uPrime, v] = parts.map(p);
    move = { kind: "by_parts", u, vPrime, uPrime, v };
  } else if (cmd === "rewrite" || cmd === "primitive")
    move = { kind: cmd, value: p(text) };
  else throw Error(help);
  const r = session.submit(state, move);
  for (const { claim, assessment } of r.checks)
    console.log(claim, JSON.stringify(assessment));
  if (
    !r.checks.length ||
    r.checks.at(-1).assessment.status !== r.assessment.status
  )
    console.log(JSON.stringify(r.assessment));
  showGoal();
}
showGoal();
if (mode === "--demo") {
  for (const line of demos[exercise]) {
    console.log(">", line);
    submit(line);
  }
  if (session.current().answer === undefined) throw Error("Incomplete example");
} else {
  console.log(help);
  const rl = createInterface({ input: process.stdin, output: process.stdout });
  try {
    for await (const line of rl) {
      if (line.trim() === "quit") break;
      try {
        submit(line);
      } catch (e) {
        console.log(e.message);
      }
    }
  } finally {
    rl.close();
  }
}
