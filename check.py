"""Independent finite checks for Tambara--Yamagami twist reconstruction.

No external dependencies. Reductions of roots of unity are taken in an
explicit finite prime field for each order. All square roots of group
orders are fixed by the classical positive Gauss sum convention. This
supplement tests formulas and collisions. The proofs use no enumeration.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def factor(n):
    p, parts = 2, {}
    while p*p <= n:
        while n % p == 0:
            parts[p] = parts.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        parts[n] = 1
    return parts


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def reduction(n):
    # A prime and a root of exact order 8n.
    c = 8*n
    p = 1+c*(10**7//c+1)
    while not prime(p):
        p += c
    a = 2
    while True:
        w = pow(a, (p-1)//c, p)
        if all(pow(w, c//l, p) != 1 for l in factor(c)):
            break
        a += 1
    assert pow(w, c, p) == 1
    sr = 1
    for l, r in factor(n).items():
        if l == 2:
            root = pow(w, n, p) + pow(w, -n, p)
        else:
            z = pow(w, c//l, p)
            root = sum(pow(z, a*a, p) for a in range(l))
            if l % 4 == 3:
                root *= pow(w, -2*n, p)
        assert root*root % p == l
        sr = sr*pow(root, r, p) % p
    assert sr*sr % p == n
    return p, w, sr


@cache
def primary(l, r):
    # A block is (order of a cyclic factor, rank, coefficient or symbol).
    blocks = []
    for j in range(1, r+1):
        q = l**j
        if l == 2:
            units = range(1, min(q, 8), 2)
            if 2*j <= r:
                blocks.extend([(q, 2, 'H'), (q, 2, 'F')])
        else:
            u = next(i for i in range(2, l) if pow(i, (l-1)//2, l) == l-1)
            units = [1, u]
        blocks.extend((q, 1, u) for u in units)

    def visit(size, index):
        if size == 1:
            yield ()
            return
        for t in range(index, len(blocks)):
            q, b, u = blocks[t]
            if q**b <= size:
                for tail in visit(size//q**b, t):
                    yield (blocks[t],)+tail
    return tuple(visit(l**r, 0))


def check_order(n):
    P, w, s = reduction(n)
    c = 8*n
    pr = factor(n)
    a = pr.get(2, 0)
    L = max(2, a//5)
    levels = [1] if a < 2 else [j for j in range(1, a//2+2)
                                if j <= L or (j-L) % 4 in (0, 3)]
    tests = [2**j for j in levels]
    if a >= 2:
        N = a//2+1-L
        assert len(levels) == L+2*(N//4)+(N % 4 == 3)
    tests += [16*(n//l**r)*l**t for l, r in pr.items() if l != 2
              for t in range(1+r//2)]
    if len(pr) == 1 and n % 2:
        l, r = next(iter(pr.items()))
        tests = [2] + [l**t for t in range(1, r//2+1)]
    inv2 = pow(2, -1, P)

    @cache
    def qexp(block):
        m, b, u = block
        if b == 1:
            scale = c//m*pow(2, -1, m) if m % 2 else c//(2*m)
            return tuple(u*scale*x*x % c for x in range(m))
        return tuple((x*y + (x*x+y*y if u == 'F' else 0))*(c//m) % c
                     for x, y in product(range(m), repeat=2))

    @cache
    def gauss(block, k):
        return sum(pow(w, v*k % c, P) for v in qexp(block)) % P

    @cache
    def direct_block(block):
        # Root exponents for all q(x) and chi(x,y), and all
        # normalized sums of the refinements q(.) chi(x,.).
        m, rank, u = block
        q = qexp(block)
        pairs, refs = Counter(), []
        for i, x in enumerate(q):
            total = 0
            for j, y in enumerate(q):
                ij = (i+j) % m
                if rank == 2:
                    ij += m*((i//m+j//m) % m)
                z = (q[ij]-x-y) % c
                pairs[z] += 1
                total += pow(w, (y+z) % c, P)
            refs.append(total % P)
        return pairs, refs

    @cache
    def sums(block, k):
        pairs, refs = direct_block(block)
        return (sum(z*pow(w, -a*k % c, P) for a, z in pairs.items()) % P,
                sum(pow(r, k//2, P) for r in refs) % P if k % 2 == 0 else 0)

    def inspect(blocks, sign, extra):
        def g(k):
            return prod(gcd(q, k)**b for q, b, u in blocks)

        def G(k):
            return prod(gauss(block, k % c) for block in blocks) % P

        gamma = G(1)*pow(s, -1, P) % P
        rank = sum(b for m, b, u in blocks if m % 2 == 0)
        assert pow(gamma, 4, P) == (-1)**rank % P

        def trace(k):
            diag = G(-2*k)
            last = 0 if k % 2 else 2*pow(sign*gamma, k//2, P)*G(-k//2) % P
            value = (n*g(k)+3*diag+2*last)*inv2 % P
            if extra:
                # Compute the three families directly, including the
                # unordered pairs, without using character orthogonality
                # or translation of a refinement.
                both = prod(sums(bl, k)[0] for bl in blocks) % P
                middle = (both-diag)*inv2 % P
                last2 = 2*pow(sign*pow(s, -1, P), k//2, P)*prod(
                    sums(bl, k)[1] for bl in blocks) % P if k % 2 == 0 else 0
                assert (2*diag + middle + last2) % P == value
                assert both == n*g(k) % P and last2 == last
            if k and k % 4 == 0:
                assert last == 2*pow(gamma, k//2, P)*G(-k//2) % P
            return value

        assert trace(0) == (n*n+7*n)//2 % P
        # The group, primary diagonal sums, and sign are independent
        # reference data for the fixed-list collision test.
        lengths = tuple(sorted(q for q, b, u in blocks for _ in range(b)))
        sig = tuple(prod(gauss(bl, -2*l**j % c)
                         for bl in blocks if bl[0] % l == 0) % P
                    for l, r in pr.items() for j in range(r))
        return tuple(map(trace, tests)), (lengths, sig, sign)

    forw, rev = {}, {}
    count = 0
    for parts in product(*(primary(l, r) for l, r in pr.items())):
        blocks = sum(parts, ())
        assert prod(q**b for q, b, _ in blocks) == n
        for sign in [-1, 1]:
            count += 1
            key, label = inspect(blocks, sign, n <= 128)
            assert forw.setdefault(key, label) == label, (n, blocks, sign)
            assert rev.setdefault(label, key) == key
    return count, len(rev)


def basak_johnson():
    # Direct power sums in Z[X]/(X^4+1), X = exp(2 pi i/8).
    def mult(f, g):
        ans = [0]*4
        for i, a in enumerate(f):
            for j, b in enumerate(g):
                ans[(i+j) % 4] += a*b*(-1 if i+j >= 4 else 1)
        return tuple(ans)

    def moments(ms, sign):
        points = list(product(*(range(m) for m in ms)))
        q = [sum((4//m)*x*x for m, x in zip(ms, t)) % 8 for t in points]
        diagonal = [-2*t % 8 for t in q]
        pair = [-sum((8//m)*a*b for m, a, b in zip(ms, x, y)) % 8
                for j, x in enumerate(points) for y in points[:j]]

        def tot(vals, k):
            c = Counter(k*i % 8 for i in vals)
            return tuple(c[i]-c[i+4] for i in range(4))
        gamma = tot(q, 1)
        assert all(v % 8 == 0 for v in gamma)
        gamma = tuple(sign*(v//8) for v in gamma)
        z = (1,0,0,0)
        lens, bundle = [], []
        for k in range(16):
            tail = (0,)*4 if k % 2 else mult(z, tot(q, -k//2))
            if k % 2 == 0:
                z = mult(z, gamma)
            terms = list(zip(tot(diagonal,k), tot(pair,k), tail))
            lens.append(tuple(2*d+4*m+128*t for d,m,t in terms))
            bundle.append(tuple(2*d+m+2*t for d,m,t in terms))
        assert z == (1,0,0,0)
        return lens, bundle
    a, b = moments([2,2,2,2,4], -1)
    c, d = moments([2,2,4,4], 1)
    assert a == c
    assert b[2] == (1008,0,0,0) and d[2] == (528,0,0,0)
    print("Order 64: all 16 weighted moments agree. U(2) = 1008 and 528.")


if __name__ == '__main__':
    basak_johnson()
    orders = set(range(1,129)) | {2**j for j in range(8,12)} | {
        3**j for j in range(5,9)} | {5**j for j in range(4,7)} | {
        192, 240, 288, 360, 384, 576, 720, 768, 960, 1152, 1728}
    tested, labels = 0, 0
    for n in sorted(orders):
        seen, classes = check_order(n)
        tested += seen
        labels += classes
        if n in [1,4,8,16,32,64,128,256,512,1024,2048,6561,15625]:
            print(f"n={n:5d}  presentations with sign={seen:5d}  reference data={classes:5d}")
    print("Orders:", len(orders), "  signed presentations:", tested,
          "  reference data:", labels)
    print("Direct three-family tests for orders 1 to 128 passed.")
    print("All fixed lists matched the reference partitions after reduction.")

