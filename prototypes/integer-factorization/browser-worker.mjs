import { factorNatural, split } from "./dist/factor.js";
import { cpuSieve } from "./dist/siqs.js";
import { gpuSieve } from "./webgpu.mjs";
self.onmessage = async ({ data }) => {
  let backend, device;
  const info = {};
  try {
    if (data.gpu) {
      const adapter = await navigator.gpu?.requestAdapter(
        data.software ? { forceFallbackAdapter: true } : {},
      );
      if (!adapter) {
        self.postMessage({ available: false });
        return;
      }
      const details = adapter.info;
      for (const k of [
        "vendor",
        "architecture",
        "device",
        "description",
        "isFallbackAdapter",
      ])
        info[k] = details?.[k];
      device = await adapter.requestDevice();
      backend = await gpuSieve(device);
    }
    const first = {};
    let checked = 0;
    const sieve = backend
      ? async (roots, length) => {
          if (!checked) {
            const cpuStart = performance.now(),
              reference = await cpuSieve(roots, length);
            first.cpuMs = performance.now() - cpuStart;
            const gpuStart = performance.now(),
              scores = await backend.sieve(roots, length);
            first.gpuMs = performance.now() - gpuStart;
            if (
              scores.length !== reference.length ||
              scores.some((v, i) => v !== reference[i])
            )
              throw Error("GPU/CPU score mismatch");
            checked = scores.length;
            return scores;
          }
          return backend.sieve(roots, length);
        }
      : cpuSieve;
    const start = performance.now(),
      result = data.full
        ? await factorNatural(BigInt(data.n), sieve)
        : await split(BigInt(data.n), sieve);
    self.postMessage({
      available: true,
      info,
      ms: performance.now() - start,
      checked,
      first,
      result,
    });
  } catch (err) {
    self.postMessage({ error: String(err), info });
  } finally {
    backend?.destroy();
    device?.destroy();
  }
};
