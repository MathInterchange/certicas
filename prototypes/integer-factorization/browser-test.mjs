import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { chromium } from "playwright";
import { verifyFactors } from "./verify.mjs";
const cases = JSON.parse(
  await readFile(new URL("./cases.json", import.meta.url)),
);
const args = process.argv.slice(2);
const headed = args.includes("--headed");
const [mode, ...ids] = args.filter((arg) => arg !== "--headed");
const benchmarkIds = ["C10", "C11", "C12", "C13"];
if (!["cpu", "auto", "software"].includes(mode) || !ids.length ||
    !ids.every((id) => benchmarkIds.includes(id))) {
  throw Error("Usage: node browser-test.mjs cpu|auto|software [--headed] C10 [C11 C12 C13 ...]");
}
const server = createServer(async (req, res) => {
  if (req.url === "/") {
    res.end("<!doctype html><title>Local factor test</title>");
    return;
  }
  if (!/^\/(?:dist\/\w+\.js|browser-worker\.mjs|webgpu\.mjs)$/.test(req.url)) {
    res.writeHead(404).end();
    return;
  }
  res.setHeader("Content-Type", "text/javascript");
  res.end(await readFile(new URL("." + req.url, import.meta.url)));
});
await new Promise((r) => server.listen(0, "127.0.0.1", r));
let browser;
try {
  browser = await chromium.launch({
    headless: !headed,
    executablePath: process.env.CHROMIUM || undefined,
    args:
      mode === "software"
        ? [
            "--enable-unsafe-webgpu",
            "--use-angle=vulkan",
            "--use-vulkan=swiftshader",
            "--enable-features=Vulkan",
            "--enable-unsafe-swiftshader",
          ]
        : [],
  });
  const page = await browser.newPage();
  await page.goto("http://127.0.0.1:" + server.address().port);
  for (const id of ids) {
    const n = cases.find((c) => c.id === id).source;
    const value = await page.evaluate(
      (data) =>
        new Promise((resolve, reject) => {
          const w = new Worker("/browser-worker.mjs", { type: "module" });
          w.onmessage = (e) => {
            resolve(e.data);
            w.terminate();
          };
          w.onerror = (e) => {
            reject(Error(e.message));
            w.terminate();
          };
          w.postMessage(data);
        }),
      { gpu: mode !== "cpu", software: mode === "software", n },
    );
    if (value.error) throw Error(id + ": " + value.error);
    if (value.available) {
      const { factor, cofactor } = value.result;
      verifyFactors(BigInt(n), [[factor, 1], [cofactor, 1]]);
      if (mode !== "cpu" && !value.checked) throw Error(id + ": sieve comparison missing");
      value.certified = true;
    }
    console.log(
      JSON.stringify(
        { id, n, browser: browser.version(), mode, headed, ...value },
        (_, v) => (typeof v === "bigint" ? String(v) : v),
      ),
    );
  }
} finally {
  await browser?.close();
  server.close();
}
