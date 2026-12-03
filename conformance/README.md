# Offline OSR conformance

From the repository root, pass an existing checkout of OpenSymbolicRules/Conformance to the runner. Only its committed objects at `70349efee31237dc38f923e357616ccd33c489e1` are read. The worktree can point elsewhere. To run a subset, append suite names.

```sh
node conformance/replay.mjs /path/to/Conformance
```

The runner checks the shared report digest, records SHA-256 digests of the input bytes and compiles each profile from its catalog in declared rule order. The engine receives the input expression and step budget. The runner compares the returned expression, sequence of rule IDs and normal-form flag with the fixture after evaluation. See [the recorded run](results.jsonl).

The algebra, trigonometry and logic profiles try the root before children. Calculus and integration apply a rule to the root of the calculus term. Their bound variable must match consistently, independent parameters must remain free of that variable and closed arithmetic guards must be decided exactly. Recursive integral replacements are excluded, including integrals used as OpenMath applicants. A zero step budget still tests whether a rule could apply.

These tests exercise the pinned catalog and its OpenMath subset. An empty trace can be the expected outcome. The totals measure reference behavior. Mathematical assessment of an actual student's request additionally requires the original context, definedness, checked substitutions, guard discharge and a bound receipt. The workload scoreboard counts those assessments separately.

The pinned integration catalog's `integration.power` entry restricts its
power interpretation to integer exponents and requires $m\ne-1$. Its
`proved` record alone cannot certify a claim for arbitrary real exponents.
The native integration API checks an explicitly declared integer exponent
with a separate branch for $m=-1$. Its trace identifies the native checker.

## Coordination with OpenSymbolicRules

The OSR publication owner supplies the catalog revision, report digest, domain and representative cases. The TypeScript consumer returns the actual OpenMath input, result, ordered rule IDs and normal-form flag. Format and publication discrepancies go to that owner. Questions about a theorem or counterexample go to the OSR proof session. When adopting another report, compare records by rule ID and domain, including status, theorem, certification and mapping assurance. Track added and removed IDs separately.

The first shared check uses `integration.power` from Verification commit `766357d`. Run `node conformance/power-guards.mjs /path/to/Verification` to print four offline traces. In the real default profile the guard m ≠ −1 is decided for m=3 and m=−2. Symbolic m leaves it open and m=−1 makes it false. Both return an empty trace in this profile. The three published cases match the reference expression, trace and normal-form flag. The fourth is a local negative control. This report-specific check supplements the five suites pinned for routine conformance. [Published rule catalog](https://github.com/OpenSymbolicRules/Verification/blob/766357d78b45984ebf028f08a2d2b83eef11f1ec/reports/572c4db97649ecb7d4f69b37fd34d09bd4dc428fba68b5f01b54cf18932fe7a2/integration.osr.json)
