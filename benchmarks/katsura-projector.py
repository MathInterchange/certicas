"""Find and independently multiply back the inverse of det(M) in the even quotient."""
import json
import sys
from fractions import Fraction
from functools import lru_cache


def solve(data):
    def terms(row):
        return [(tuple(e), Fraction(int(a), int(b))) for e, a, b in row]

    basis = sorted(map(terms, data["basis"]), key=len)
    standard = list(map(tuple, data["standard"]))
    index = {e: i for i, e in enumerate(standard)}
    n = len(index)
    operations = 0
    peak = 0

    def checked(q):
        nonlocal operations, peak
        operations += 1
        if operations > data["budget"]:
            raise ArithmeticError("rational arithmetic budget exhausted")
        bits = max(q.numerator.bit_length(), q.denominator.bit_length())
        if bits > 2048:
            raise ArithmeticError("rational coefficient exceeds 2048 bits")
        peak = max(peak, bits)
        return q

    def add(out, src, c):
        for j, a in src.items():
            value = checked(out.get(j, 0) + checked(c * a))
            if value:
                out[j] = value
            else:
                out.pop(j, None)

    @lru_cache(None)
    def normal(e):
        if e in index:
            return {index[e]: 1}
        for (h, lc), *tail in basis:
            shift = tuple(x - y for x, y in zip(e, h))
            if min(shift) >= 0:
                assert lc == 1
                row = {}
                for m, c in tail:
                    add(row, normal(tuple(x + y for x, y in zip(m, shift))), -c)
                return row
        raise ValueError("incomplete quotient staircase")

    def multiply(left, right):
        row = {}
        for m, c in left:
            for e, a in right:
                add(row, normal(tuple(x + y for x, y in zip(m, e))), checked(c * a))
        return row

    determinant = terms(data["determinant"])
    try:
        unit = ((tuple(0 for _ in standard[0]), 1),)
        d = [(standard[j], q) for j, q in multiply(determinant, unit).items()]
        columns = [multiply(d, [(m, 1)]) for m in standard]
        matrix = [[col.get(i, 0) for col in columns] + [int(i == index[unit[0][0]])]
                  for i in range(n)]
        for j in range(n):
            pivot = next(i for i in range(j, n) if matrix[i][j])
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            u = checked(1 / Fraction(matrix[j][j]))
            matrix[j][j:] = [checked(c * u) for c in matrix[j][j:]]
            for i, row in enumerate(matrix):
                if i == j or not row[j]:
                    continue
                scale = row[j]
                row[j:] = [checked(a - checked(scale * b))
                           for a, b in zip(row[j:], matrix[j][j:])]
        h = [(m, row[-1]) for m, row in zip(standard, matrix) if row[-1]]
        # Multiply the original determinant, independently of the solve matrix.
        if multiply(determinant, h) != {index[unit[0][0]]: 1}:
            raise AssertionError("incorrect CRT separator")
        return {"inverse": [[m, str(c)] for m, c in h], "dimension": n,
                "identity": "NF(h det(M)) = 1", "operations": operations, "peakBits": peak}
    except ArithmeticError as error:
        return {"stop": str(error), "operations": operations, "peakBits": peak}


if __name__ == "__main__":
    print(json.dumps(solve(json.load(sys.stdin))))
