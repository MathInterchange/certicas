import {
  factor,
  GF,
  polynomialRing,
  quadraticExtension,
  QQ,
  ZZ,
} from "./factor.ts";

function baseField(domain) {
  if (domain === "QQ") return QQ;
  if (domain === "ZZ") return ZZ;
  const prime = /^GF\((\d+)\)$/.exec(domain);
  if (prime) return GF(Number(prime[1]));
  throw Error("Expected QQ, ZZ, GF(p), or a quadratic field description");
}

function domainFromArgument(arg) {
  if (!arg.startsWith("{")) return baseField(arg);
  const { base, modulus, generator } = JSON.parse(arg);
  const [R] = polynomialRing(baseField(base), "u");
  return quadraticExtension(R.fromCoefficients(modulus), generator)[0];
}

try {
  const [domain, variable, input] = process.argv.slice(2);
  if (process.argv.length !== 5)
    throw Error('Usage: node cli.mjs QQ t \'["-1/2",0,"1/2"]\'');
  const [R] = polynomialRing(domainFromArgument(domain), variable);
  console.log(
    JSON.stringify(factor(R.fromCoefficients(JSON.parse(input))), null, 2),
  );
} catch (error) {
  console.error(error.message);
  process.exitCode = 1;
}
