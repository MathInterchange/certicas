import { chromium } from "playwright-core";
import { createServer } from "node:http";
import { once } from "node:events";
import { readFile } from "node:fs/promises";
import { gzipSync } from "node:zlib";
import { cpus } from "node:os";
import assert from "node:assert/strict";

const files = new Map();
for (const name of ["index.js", "worker.js", "isolated.js"])
  files.set(
    "/" + name,
    await readFile(new URL("../dist/" + name, import.meta.url)),
  );
const server = createServer(({ url }, res) => {
  if (url === "/") {
    res.writeHead(200, {
      "content-type": "text/html",
      "cache-control": "no-store",
    });
    res.end("<!doctype html><title>Kernel benchmark</title>");
  } else if (files.has(url)) {
    res.writeHead(200, {
      "content-type": "text/javascript",
      "cache-control": "no-store",
    });
    res.end(files.get(url));
  } else {
    res.writeHead(404);
    res.end();
  }
});
server.listen(0, "127.0.0.1");
await once(server, "listening");
const url = "http://127.0.0.1:" + server.address().port;
let browser;
try {
  browser = await chromium.launch({
    executablePath: process.env.CHROMIUM || undefined,
  });
  const timings = [];
  for (let i = 0; i < 7; i++) {
    const context = await browser.newContext();
    try {
      const page = await context.newPage();
      await page.goto(url);
      const sample = await page.evaluate(async () => {
        const start = performance.now();
        const api = await import("/index.js");
        const load = performance.now() - start;
        const request = {
          context: { domains: { x: "R" }, premises: [], settings: {} },
          operation: "compute",
          input: ["Expand", ["Power", "x", 2]],
          relation: "defined_and_equal",
        };
        const main = await api.evaluate(request);
        const mainFirstAnswer = performance.now() - start;
        const t = performance.now(),
          worker = new Worker("/worker.js", { type: "module" });
        try {
          const message = await new Promise((resolve, reject) => {
            worker.onmessage = (e) => resolve(e.data);
            worker.onerror = (e) => reject(Error(e.message));
            worker.postMessage({ id: 42, request });
          });
          return {
            load,
            mainFirstAnswer,
            workerFirstAnswer: performance.now() - t,
            main,
            message,
          };
        } finally {
          worker.terminate();
        }
      });
      assert.equal(sample.main.trace.summary.status, "valid");
      assert.deepEqual(sample.message, { id: 42, ...sample.main });
      timings.push([
        sample.load,
        sample.mainFirstAnswer,
        sample.workerFirstAnswer,
      ]);
    } finally {
      await context.close();
    }
  }
  console.log(
    JSON.stringify(
      {
        chromium: browser.version(),
        cpu: cpus()[0].model,
        assets: Object.fromEntries(
          [...files].map(([name, b]) => [
            name,
            { bytes: b.length, gzipBytes: gzipSync(b, { level: 9 }).length },
          ]),
        ),
        columns: [
          "moduleImport",
          "mainFirstAnswerIncludingImport",
          "workerFirstAnswer",
        ],
        ms: timings,
        medianMs: [0, 1, 2].map(
          (j) => timings.map((row) => row[j]).sort((a, b) => a - b)[3],
        ),
      },
      null,
      2,
    ),
  );
} finally {
  await browser?.close();
  server.close();
}
