import { evaluate } from "./index.mjs";
self.addEventListener("message", async ({ data }) => {
  const reply = await evaluate(data?.request, data?.budget);
  self.postMessage({ id: data?.id, ...reply });
});
