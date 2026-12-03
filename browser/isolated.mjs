import variant from "@jitl/quickjs-singlefile-browser-release-sync";
import { newQuickJSWASMModuleFromVariant } from "quickjs-emscripten-core";
import source from "embedded-kernel";

const failure = (code, message) => ({ error: { code, message } });
async function calculate({ json, timeMs, memoryBytes }) {
  const end = performance.now() + timeMs;
  const module = await newQuickJSWASMModuleFromVariant(variant);
  const rt = module.newRuntime();
  try {
    rt.setMemoryLimit(memoryBytes);
    rt.setMaxStackSize(512 * 1024);
    rt.setInterruptHandler(() => performance.now() >= end);
    const vm = rt.newContext();
    try {
      vm.unwrapResult(
        vm.evalCode(source, "checked-kernel.js", { type: "global" }),
      ).dispose();
      vm.newString(json).consume((h) =>
        vm.setProp(vm.global, "requestJSON", h),
      );
      const promise = vm.unwrapResult(
        vm.evalCode("CheckedGuest.run(requestJSON)", "evaluate.js", {
          type: "global",
        }),
      );
      try {
        const jobs = rt.executePendingJobs();
        if (jobs.error) vm.unwrapResult(jobs);
        const state = vm.getPromiseState(promise);
        if (state.type === "rejected")
          throw Object.assign(
            Error("Guest rejected"),
            state.error.consume((h) => vm.dump(h)),
          );
        if (state.type !== "fulfilled")
          return failure("internal", "The checker did not finish");
        return state.value.consume((h) => {
          const length = vm
            .getProp(h, "length")
            .consume((n) => vm.getNumber(n));
          if (length * 2 > Math.min(memoryBytes / 8, 1024 * 1024))
            return failure(
              "memory_budget",
              "Result exceeds the transfer budget",
            );
          return JSON.parse(vm.getString(h));
        });
      } finally {
        promise.dispose();
      }
    } finally {
      vm.dispose();
    }
  } finally {
    rt.dispose();
  }
}
async function handle(envelope, send) {
  try {
    send(await calculate(envelope));
  } catch (e) {
    const text = String(e?.message ?? e).slice(0, 512);
    send(
      failure(
        /out of memory|allocation|malloc|memory access/i.test(text)
          ? "memory_budget"
          : /interrupted/i.test(text)
            ? "time_budget"
            : "internal",
        text,
      ),
    );
  }
}
if (typeof self !== "undefined")
  self.onmessage = (e) => handle(e.data, (v) => self.postMessage(v));
else {
  const { parentPort } = await import("node:worker_threads");
  parentPort.on("message", (m) => handle(m, (v) => parentPort.postMessage(v)));
}
