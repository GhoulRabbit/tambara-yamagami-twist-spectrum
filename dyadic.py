"""Exact dyadic checks for fixed lists of powers of one twist.

No dependencies or file inputs. The direct small-group check in check.py
uses a different representation. Here we work in Z[z]/(z^4+1) with z a
primitive eighth root, and enumerate linking invariants by length.
"""
from functools import cache
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

ZERO = 8  # phase codes 0,...,7 stand for powers of z


def phases(j, kind):
    # Diagonal sum for a single block, at indices 0 through j-1.
    # For k >= 2 the classical cyclic sum modulo 2^k has the phase
    # of 1+i^(-u) at even k, and the phase of z^(-u) at odd k.
    if kind == "H":
        return bytes(j)
    if kind == "F":
        return bytes((4*(k-1)) % 8 for k in range(j, 0, -1))
    assert kind % 2 == 1
    return bytes([(-kind) % 8 if k % 2 else (7 if kind % 4 == 1 else 1)
                  for k in range(j, 1, -1)] + [ZERO])


def combine(a, b):
    if len(a) < len(b):
        a, b = b, a
    return bytes(ZERO if x == ZERO or y == ZERO else (x+y) % 8
                 for x, y in zip(a, b)) + a[len(b):]


@cache
def local(j, multiplicity):
    if multiplicity == 0:
        return {b""}
    ans = {combine(x, phases(j, u)) for x in local(j, multiplicity-1)
           for u in (1, 3, 5, 7)}
    if multiplicity >= 2:
        ans.update(combine(x, phases(j, kind)) for x in local(j, multiplicity-2)
                   for kind in ("H", "F"))
    return ans


def partitions(r, j=1):
    if r == 0:
        yield ()
    for a in range(j, r+1):
        for rest in partitions(r-a, a):
            yield (a,)+rest


def invariants(lengths):
    states = {b""}
    for j in sorted(set(lengths)):
        states = {combine(a, b) for a, b in product(states, local(j, lengths.count(j)))}
    return states


@cache
def integral(power, phase):
    # (sqrt 2)^power * z^phase, using sqrt 2 = z - z^3.
    coeff = [0, 0, 0, 0]
    if phase != ZERO:
        for shift, sign in ([(0, 1)] if power % 2 == 0 else [(1, 1), (3, -1)]):
            q, t = divmod(phase + shift, 4)
            coeff[t] += (-1)**q * sign * 2**(power//2)
    return tuple(coeff)


def traces(lengths, state, sign, indices):
    r = sum(lengths)
    counts = [sum(min(j, s) for j in lengths) for s in range(r+5)]

    def Q(s, conjugate=False):
        phase = state[s] if s < len(state) else 0
        if conjugate and phase != ZERO:
            phase = -phase % 8
        return integral(r+counts[s+1], phase)

    def moment(t):
        # Twice the trace. The trace at index 0 is the first moment.
        a = list(3*x for x in Q(t))
        a[0] += 2**(r+counts[t])
        if t == 0:
            return tuple(a)
        if t == 1:
            b = integral(r, 0 if sign == 1 else 4)
        elif t == 2:
            b = Q(0, conjugate=True)
        elif t == 3:
            b = tuple((-1)**len(lengths)*x for x in Q(1))
        else:
            b = Q(t-2)
        return tuple(x+4*y for x, y in zip(a, b))
    return tuple(moment(t) for t in indices)


def selected(r):
    if r == 1:
        return [1]
    L, h = max(2, r//5), r//2
    chosen = list(range(1, L+1))
    for first in (L+1, L+2):
        path = list(range(first, h+2, 2))
        chosen.extend(path[1::2])
    N = h+1-L
    assert len(chosen) == L+2*(N//4)+(N % 4 == 3)
    return sorted(chosen)


def exhaustive(r):
    tests = selected(r)
    seen = set()
    number = 0
    for parts in partitions(r):
        number += 1
        for state in invariants(parts):
            for sign in (-1, 1):
                key = traces(parts, state, sign, tests)
                assert key not in seen, (r, parts, list(state), sign)
                seen.add(key)
    print("r = %2d   groups = %3d   signed classes = %6d   indices" %
          (r, number, len(seen)), *tests)
    return len(seen)


def block_input(blocks):
    parts, state = [], b""
    for j, kind in blocks:
        parts.extend([j]*(2 if kind in ("H", "F") else 1))
        state = combine(state, phases(j, kind))
    return tuple(sorted(parts)), state


def witnesses(r):
    limit = r//2
    tests = selected(r)
    checked = 0

    def check(a, b, support, other_sign=1):
        nonlocal checked
        A, B = block_input(a), block_input(b)
        assert sum(A[0]) == sum(B[0]) == r
        assert A != B or other_sign != 1
        # All higher power-of-two moments are already constant.
        indices = range(r+4)
        x, y = traces(*A, 1, indices), traces(*B, other_sign, indices)
        actual = {i for i in indices if x[i] != y[i]}
        assert actual == support and actual.intersection(tests), (r, support, actual)
        checked += 1

    base = [(1, 1)]*r
    check(base, base, {1}, -1)
    if r >= 2:
        j, u = (2, -1) if r % 2 == 0 else (3, 5)
        common = [(1, "H")]*((r-j)//2)
        check(common+[(j, 1)], common+[(j, u)], {0, 2})
    for t in range(1, limit):
        common = [(1, 1)]*(r-2*t-2)
        check(common+[(t, 1), (t+2, -1)], common+[(t, -1), (t+2, 1)], {t, t+2})
    for t in range(2, r//5+1):
        common = [(t-1, 1), (t, 1), (t+1, 1)] + [(1, 1)]*(r-5*t)
        check(common+[(t-1, 1), (t+1, -1)], common+[(t, 1), (t, -1)], {t})
    return checked


if __name__ == "__main__":
    print("Signed isometry classes tested:", sum(exhaustive(r) for r in range(1, 21)))
    print("Lower-bound examples tested:", sum(witnesses(r) for r in range(1, 41)))
    print("Every selected list separates the classes and all stated supports agree.")

