import { build } from "esbuild";
import { readFile, writeFile } from "node:fs/promises";
const options = {
  bundle: true,
  minify: true,
  platform: "browser",
  target: "es2022",
  legalComments: "none",
};
const guest = await build({
  ...options,
  entryPoints: ["browser/guest.mjs"],
  format: "iife",
  globalName: "CheckedGuest",
  write: false,
});
await build({
  ...options,
  entryPoints: [
    "browser/index.mjs",
    "browser/worker.mjs",
    "browser/isolated.mjs",
  ],
  outdir: "dist",
  format: "esm",
  external: ["node:worker_threads"],
  plugins: [
    {
      name: "trusted-kernel",
      setup(b) {
        b.onResolve({ filter: /^embedded-kernel$/ }, () => ({
          path: "kernel",
          namespace: "kernel",
        }));
        b.onLoad({ filter: /.*/, namespace: "kernel" }, () => ({
          contents: guest.outputFiles[0].text,
          loader: "text",
        }));
      },
    },
  ],
});
const notices = await Promise.all(
  [
    "@jitl/quickjs-singlefile-browser-release-sync",
    "quickjs-emscripten-core",
    "@noble/hashes",
  ].map((n) => readFile("node_modules/" + n + "/LICENSE", "utf8")),
);
await writeFile(
  "dist/THIRD-PARTY-NOTICES.txt",
  [...new Set(notices)].join("\n"),
);
