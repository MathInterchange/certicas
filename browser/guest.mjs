// The guest receives JSON data and the trusted kernel is its only program.
import { sha256 } from "@noble/hashes/sha2.js";
import { validate } from "./request.mjs";
import { evaluate } from "./kernel.mjs";

globalThis.TextEncoder = class {
  encode(s) {
    const bytes = [];
    for (const ch of s) {
      let c = ch.codePointAt(0);
      if (c >= 0xd800 && c <= 0xdfff) c = 0xfffd;
      if (c < 128) bytes.push(c);
      else if (c < 2048) bytes.push(192 | (c >> 6), 128 | (c & 63));
      else if (c < 65536)
        bytes.push(224 | (c >> 12), 128 | ((c >> 6) & 63), 128 | (c & 63));
      else
        bytes.push(
          240 | (c >> 18),
          128 | ((c >> 12) & 63),
          128 | ((c >> 6) & 63),
          128 | (c & 63),
        );
    }
    return Uint8Array.from(bytes);
  }
};
// All values cloned by this adapter and its expression constructors are JSON.
globalThis.structuredClone = (v) => JSON.parse(JSON.stringify(v));
globalThis.crypto = {
  subtle: {
    digest: (name, bytes) => {
      if (name !== "SHA-256") throw TypeError("Unsupported digest");
      return sha256(bytes).buffer;
    },
  },
};
globalThis.performance = { now: () => Date.now() };

export async function run(json) {
  try {
    const request = JSON.parse(json);
    validate(request);
    const reply = await evaluate(request);
    return JSON.stringify(reply);
  } catch (e) {
    const text = String(e?.message ?? "Evaluation failed");
    const code = /out of memory/i.test(text)
      ? "memory_budget"
      : /interrupted/i.test(text)
        ? "time_budget"
        : /budget|stack overflow/i.test(text)
          ? "kernel_limit"
          : e instanceof TypeError || e instanceof SyntaxError
            ? "invalid_request"
            : "unsupported";
    return JSON.stringify({ error: { code, message: text.slice(0, 512) } });
  }
}
