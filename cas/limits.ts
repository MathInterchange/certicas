import { finiteLimit } from "./local-limits.ts";
import { infiniteLimit } from "./infinite-limits.ts";
import { translate } from "./normalize-mathjson.mjs";
import type { Formula } from "./logarithmic.ts";
const node = (
  v: unknown,
  h: string,
  n: number,
): v is readonly [string, ...Formula[]] =>
  Array.isArray(v) && v[0] === h && v.length === n + 1;
export function checkedLimit(source: Record<string, unknown>) {
  if (
    Object.keys(source).some(
      (k) => !["command", "domains", "premises"].includes(k),
    ) ||
    (source.premises !== undefined && JSON.stringify(source.premises) !== "[]")
  )
    return;
  const cmd = translate(source.command);
  if (!node(cmd, "Limit", 2) || !node(cmd[1], "Function", 2)) return;
  const [, f, x] = cmd[1],
    center = cmd[2];
  if (typeof x !== "string" || !/^[a-z][a-z0-9]*$/.test(x)) return;
  const domains = source.domains;
  if (
    domains !== undefined &&
    (!domains ||
      typeof domains !== "object" ||
      Array.isArray(domains) ||
      Object.entries(domains).some(
        ([k, v]) =>
          k !== x ||
          (v !== "real" && !(center === "PositiveInfinity" && v === "integer")),
      ))
  )
    return;
  if (center === "PositiveInfinity")
    return infiniteLimit(
      f,
      x,
      (domains as Record<string, string> | undefined)?.[x] ?? "real",
    );
  if (typeof center === "number" && Number.isSafeInteger(center))
    return finiteLimit(f, x, center);
}
