import { validate } from "./request.mjs";
export { encloseSpecial, encloseRootSum } from "../cas/special-interval.ts";
const failure = (code, message) => ({ error: { code, message } });
const maxInput = 64 * 1024;
const maximumTime = 30_000,
  maximumMemory = 64 * 1024 * 1024;
let active = 0;

// Accept inert JSON trees. Bound depth, serialized size and work before
// transferring to a dedicated execution heap. Inspect own data properties so
// ordinary getters and custom toJSON methods never run.
function encode(root, limit, deadline) {
  if (typeof root === "string") {
    if (root.length * 2 > limit)
      throw RangeError("Input exceeds the transfer budget");
    root = JSON.parse(root);
  }
  let bytes = 0,
    nodes = 0;
  const ancestors = new Set();
  function visit(v, depth) {
    if (++nodes > 8192 || depth > 64 || bytes > limit)
      throw RangeError("Input exceeds the tree budget");
    if (performance.now() >= deadline) throw Error("deadline");
    if (v === null || typeof v === "boolean" || Number.isFinite(v)) {
      bytes += 24;
      return v;
    }
    if (typeof v === "string") {
      bytes += 2 * v.length + 2;
      if (bytes > limit) throw RangeError("Input exceeds the transfer budget");
      return v;
    }
    if (!v || typeof v !== "object" || ancestors.has(v))
      throw TypeError("Expected an acyclic JSON request");
    ancestors.add(v);
    const array = Array.isArray(v);
    if (!array && ![null, Object.prototype].includes(Object.getPrototypeOf(v)))
      throw TypeError("Expected plain JSON");
    if (array && v.length > 8192)
      throw RangeError("Array exceeds the tree budget");
    const copy = array ? [] : Object.create(null);
    let count = 0;
    for (const k in v) {
      if (!Object.hasOwn(v, k)) continue;
      if (
        k === "__proto__" ||
        k === "constructor" ||
        k === "prototype" ||
        k === "toJSON" ||
        (array && String(count) !== k)
      )
        throw TypeError("Invalid JSON property");
      bytes += 2 * k.length + 4;
      const d = Object.getOwnPropertyDescriptor(v, k);
      if (!d || !("value" in d))
        throw TypeError("Expected JSON data properties");
      copy[k] = visit(d.value, depth + 1);
      count++;
    }
    if (array && count !== v.length)
      throw TypeError("Expected a dense JSON array");
    ancestors.delete(v);
    return copy;
  }
  const data = visit(root, 0);
  validate(data);
  const text = JSON.stringify(data);
  if (text.length * 2 > limit)
    throw RangeError("Input exceeds the transfer budget");
  return text;
}

export async function evaluate(request, options = {}) {
  let worker,
    timer,
    acquired = false;
  try {
    if (
      options === null ||
      typeof options !== "object" ||
      Array.isArray(options) ||
      Object.keys(options).some((k) => k !== "timeMs" && k !== "memoryBytes")
    )
      return failure("invalid_request", "Expected a budget object");
    const { timeMs = 5000, memoryBytes = 32 * 1024 * 1024 } = options;
    if (
      !Number.isSafeInteger(timeMs) ||
      timeMs < 1 ||
      timeMs > maximumTime ||
      !Number.isSafeInteger(memoryBytes) ||
      memoryBytes < 1 ||
      memoryBytes > maximumMemory
    )
      return failure(
        "invalid_request",
        "Time and memory budgets must be positive integers within the supported limits",
      );
    if (memoryBytes < 1024 * 1024)
      return failure(
        "memory_budget",
        "The execution heap requires at least one MiB",
      );
    if (active >= 4)
      return failure("busy", "All four execution slots are occupied");
    const deadline = performance.now() + timeMs;
    const json = encode(request, Math.min(maxInput, memoryBytes / 8), deadline);
    if (performance.now() >= deadline)
      return failure(
        "time_budget",
        "Request preparation exceeded its elapsed-time budget",
      );
    active++;
    acquired = true;
    const web = typeof Worker !== "undefined";
    const WorkerType = web
      ? Worker
      : (await import("node:worker_threads")).Worker;
    worker = new WorkerType(
      new URL("./isolated.js", import.meta.url),
      web ? { type: "module" } : { execArgv: [] },
    );
    return await new Promise((resolve) => {
      const late = () =>
        failure("time_budget", "The request exceeded its elapsed-time budget");
      const finish = (r) => resolve(performance.now() >= deadline ? late() : r);
      timer = setTimeout(
        () => resolve(late()),
        Math.max(0, deadline - performance.now()),
      );
      if (web) {
        worker.onmessage = (e) => finish(e.data);
        worker.onerror = (e) => finish(failure("internal", e.message));
        worker.onmessageerror = () =>
          finish(failure("internal", "Invalid worker reply"));
      } else {
        worker.once("message", finish);
        worker.once("error", (e) => finish(failure("internal", e.message)));
        worker.once("exit", () =>
          finish(failure("internal", "Worker exited before replying")),
        );
      }
      worker.postMessage({ json, timeMs, memoryBytes });
    });
  } catch (e) {
    return failure(
      e?.message === "deadline"
        ? "time_budget"
        : e instanceof RangeError
          ? "memory_budget"
          : "invalid_request",
      String(e?.message ?? e).slice(0, 512),
    );
  } finally {
    clearTimeout(timer);
    try {
      await worker?.terminate();
    } catch {
    } finally {
      if (acquired) active--;
    }
  }
}
