# Testing on another machine

## Build and check the corpus

Use Node.js 24. From `prototypes/integer-factorization`, run

```sh
npm ci
npm run build
git diff --exit-code -- dist
npm test
npx playwright install chromium
node browser-test.mjs cpu C10
node browser-test.mjs auto C10
```

The Git check compares the rebuilt JavaScript with the committed files. The Node.js test factors all 13 test inputs and checks exact multiplication and recursive primality certificates. The browser commands test one 30-digit semiprime on the CPU and then request a WebGPU adapter. If Chromium returns no adapter and a graphical session is available, try `node browser-test.mjs auto --headed C10`. To use a local Chromium installation, set `CHROMIUM` to its executable path.

## Compare CPU and WebGPU

Check the adapter identity in `info` and consult Chromium’s GPU report if necessary. With a confirmed hardware adapter, run each command three times, alternating the modes. Use the same Chromium executable and add `--headed` to both commands if a window was needed.

```sh
node browser-test.mjs cpu C10 C11 C12 C13
node browser-test.mjs auto C10 C11 C12 C13
```

Each JSONL record comes from a fresh Worker. The `ms` field measures the search for both factors, including the first CPU/WebGPU score comparison in GPU mode. Timing starts after Worker and GPU pipeline initialization and ends before independent verification. The fields `first.cpuMs` and `first.gpuMs` cover just the first sieve. To test the shader explicitly on a software adapter, run `node browser-test.mjs software C10`.

## Prompt for a test agent

> Check out the Git revision supplied by the requester and follow this guide. Record the SHA, OS, CPU, GPU, driver (if available), and Node.js and Chromium versions. Retain the raw JSONL output. Confirm that all 13 Node.js cases pass.
>
> On a hardware GPU, report the median CPU and WebGPU times and their ratio (CPU divided by WebGPU) for C10 through C13. Give the value of `certified` and the count of matching first-polynomial scores in `checked`. With SwiftShader, limit the GPU run to C10 and report correctness. If the adapter is unavailable or unidentified, say so. Include the command and error for any failure.
