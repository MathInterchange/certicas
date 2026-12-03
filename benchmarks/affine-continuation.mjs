// Rebuild the recorded affine prefix with its original whole-row schedule.
// Keep its rows and the homogeneous pivot guide when switching reducers.
import { gradedBorder } from "../cas/graded-basis.ts";

export function continueAffine(polys, p, cap, checkpointDegree, stats) {
  const guide = { rows: new Map(), lastDegree: 0 };
  const options = { wholePolynomial: true, byMeanWidth: true };
  gradedBorder(polys, p, false, cap, stats.guide, guide, undefined, {
    ...options,
    completeIntersection: true,
  });
  stats.lift = {};
  return gradedBorder(
    polys,
    p,
    true,
    cap - stats.guide.operations,
    stats.lift,
    undefined,
    guide,
    { ...options, memoizeFromDegree: checkpointDegree + 1 },
  );
}
