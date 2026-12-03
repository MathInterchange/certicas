import { exercises, start } from "./build/guided-integration/study.js";
import { parse, print } from "./build/guided-integration/notation.js";

const el = (id) => document.getElementById(id);
const exercise = el("exercise"),
  method = el("method"),
  fields = el("fields");
const labels = {
  substitute: [
    ["value", "t as a function of x"],
    ["differential", "dt/dx"],
    ["transformed", "New integrand in t"],
  ],
  by_parts: [
    ["u", "u"],
    ["vPrime", "v′"],
    ["uPrime", "u′"],
    ["v", "v"],
  ],
  rewrite: [["value", "Equivalent integrand"]],
  primitive: [["value", "Primitive in the current variable"]],
  answer: [["value", "Your primitive in x"]],
};
let study, level;
function drawFields() {
  fields.replaceChildren();
  for (const [name, text] of labels[method.value]) {
    const label = document.createElement("label"),
      input = document.createElement("input");
    label.htmlFor = input.id = name;
    label.textContent = text;
    input.required = true;
    input.autocomplete = "off";
    input.spellcheck = false;
    fields.append(label, input);
  }
}
function showGoal() {
  const s = study.current(),
    done = s.answer !== undefined;
  el("goal-label").textContent = done
    ? "Checked primitive"
    : "Current integral";
  el("goal").textContent = done
    ? print(s.answer)
    : "∫ " + print(s.integrand) + " d" + s.variable;
  el("hint").disabled = el("suggest").disabled = done;
  for (const opt of method.options)
    opt.disabled = done
      ? opt.value !== "answer"
      : opt.value === "substitute" && s.variable !== "x";
  if (done) method.value = "answer";
  else if (method.selectedOptions[0]?.disabled) method.value = "rewrite";
  drawFields();
  level = 0;
  el("cue").textContent = "";
}
function begin() {
  study = start(exercises[exercise.value]);
  method.value = exercise.value === "parts" ? "by_parts" : "substitute";
  el("feedback").textContent = "";
  showGoal();
}
function describe(a) {
  if (a.point)
    return (
      "Refuted at " +
      JSON.stringify(a.point) +
      ". Expected range [" +
      a.before.join(", ") +
      "], proposed range [" +
      a.after.join(", ") +
      "]."
    );
  if (a.status === "proven") return "Proven by exact calculation.";
  return "Unchecked. " + a.reason;
}
exercise.onchange = begin;
method.onchange = drawFields;
el("hint").onclick = () => {
  level = Math.min(3, level + 1);
  el("cue").textContent = study.hint(level).fallback;
};
el("suggest").onclick = () => {
  const { proposal, complete } = study.suggestRewrite();
  el("cue").textContent = proposal
    ? "Try " + print(proposal.after)
    : complete
      ? "No local rewrite found."
      : "Pattern search budget exhausted.";
};
el("move").onsubmit = (e) => {
  e.preventDefault();
  try {
    const s = study.current(),
      kind = method.value;
    if (kind === "answer") {
      el("feedback").textContent = describe(
        study.certify(parse(el("value").value, "x")),
      );
      return;
    }
    const move = { kind };
    for (const [name] of labels[kind])
      move[name] = parse(
        el(name).value,
        name === "transformed" ? "t" : s.variable,
      );
    const r = study.submit(s, move);
    if (r.assessment.status === "proven") showGoal();
    const lines = r.checks.map(
      (c) => c.claim.replaceAll("_", " ") + ": " + describe(c.assessment),
    );
    if (
      !lines.length ||
      r.checks.at(-1).assessment.status !== r.assessment.status
    )
      lines.push(describe(r.assessment));
    el("feedback").textContent = lines.join("\n");
  } catch (error) {
    el("feedback").textContent = error.message;
  }
};
begin();
