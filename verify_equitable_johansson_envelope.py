#!/usr/bin/env python3
"""Finite checks for main.tex. No imports outside the standard library."""
import ast
import json
from collections import Counter, deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product, permutations
from pathlib import Path

COUNTS = Counter()
# Auxiliary scales for the power, moment and strict-threshold samples.
H, L, DS = 10**12, 10**11, 10**9
K = 2*H
MIN_LOG2_X = 10**18
AUX_PALETTE = 10**30
NEG = []


def check(value, message):
    if not value:
        raise RuntimeError(message)


def require(value, message):
    if not value:
        raise ValueError(message)


def reject(name, procedure, *args):
    try:
        procedure(*args)
    except ValueError as error:
        check(bool(str(error)), "unnamed failure")
        NEG.append(name)
        return
    raise RuntimeError("accepted negative control " + name)


def ast_check():
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    counts = [0, 0, 0, 0]
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            target = getattr(node.func, "id", getattr(node.func, "attr", None))
            counts[0] += int(target in {"eval", "exec", "compile", "__import__"})
        counts[1] += int(isinstance(node, ast.Pass))
        counts[2] += int(isinstance(node, ast.Assert))
        if isinstance(node, ast.ExceptHandler):
            counts[3] += int(node.type is None or not any(
                isinstance(sub, (ast.Return, ast.Raise, ast.Call)) for sub in ast.walk(node)))
    check(counts == [0]*4, "AST hygiene")
    return counts


# For X >= 2^(10^18) bound sum(c_i X^e_i) / X^e by outward
# dyadic rounding. Truncating the denominator exponent only widens the bound.
def power_bound(terms, exponent, coefficient=1):
    upper = F(0)
    for c, e in terms:
        gap = F(exponent)-F(e)
        require(gap >= 0 and c >= 0, "power order")
        upper += F(c)/(1 << min(4096, int(gap*MIN_LOG2_X)))
    require(upper < coefficient, "power margin " + str((terms, exponent, coefficient)))
    COUNTS["power_envelopes"] += 1


def moment_row(b, a, t, expected_gap=None):
    gap = F(t) - F(a+b, 2)
    require(b >= a and gap >= 2 and (4*H)**3 < 2**256 and H >= 20*DS,
            "central moment gap")
    if expected_gap is not None:
        check(gap == expected_gap, "reported exponent gap")
    COUNTS["moment_rows"] += 1


def scale_checks():
    check(10**30//8 > 10**27 and 2*10**28 < 10**30, "small degree cutoff")
    check(10**27//10**7-1 >= 10**18 and 10**27//1000 >= 10**20, "root scales")
    check(F(2*10**7, 10**28) < F(1, 2*10**14*10**5), "degree conversion")
    check(400+100*10**9 <= 10**17 and 10**18//10**14 >= 1000, "log allowance")
    check(F(1000, 101) < 10 and 2**1000 > 2, "small class height")
    # Small orders. Exponents are relative to z.
    pb = power_bound
    pb([(4, 600)], 602)
    pb([(2, 602+11-200+300)], 715)
    pb([(1, 602+11), (1, 602)], 615)
    pb([(1, 715), (1, 615), (1, 711), (1, 0)], 930)
    pb([(1, 930), (1, 950)], 1000, F(1, 3))
    pb([(1, 22), (1, 941), (1, 11)], 950)
    pb([(3, -80)], 0)
    pb([(2, 200), (2, 11), (3, 22)], 220, F(1, 2))
    pb([(1, 200), (1, 11), (1, 22), (1, 0)], 300)
    pb([(1, 900), (1, 602)], 930, F(1, 2))
    pb([(1, 920), (1, 900), (1, 602)], 930)
    pb([(3, 920), (1, 602)], 962)
    pb([(3, -80)], 0, F(1, 15))
    pb([(1, 962+11), (1, 11)], 1000, F(1, 9))
    pb([(1, 22), (1, 22), (1, 11)], 899, F(1, 4))
    pb([(1, 899)], 900, F(1, 3))
    pb([(5, 22)], 899)
    pb([(1, 44), (2, 11)], 899, F(1, 2))
    pb([(3, F(33, 2))], 899, F(1, 4))
    pb([(1, 55+22), (1, 44+22), (1, 33)], 899, F(1, 4))
    check(F(1, 4)*(2+1) == F(3, 4) and F(3, 4)+F(2, 16) == F(7, 8),
          "convex potential")
    # log truncation error <= m^2(m+2)*6/(4*8*(m+2)^6).
    check(F(6, 32*3**3) < F(1, 16), "log tail at all m")
    check(10**6*10 >= 2*96*3 and 10**6//2 >= 18 and 8 < 9,
          "independence and AM-GM margins")
    check(64*20+1 < 2**20 and F(1, 2)+F(1, 192*2**20)+F(1, 4) < 1,
          "alteration")
    check(32//8 == 4 and 1-3*10 < -2 and 2*65 == 130, "independent set estimate")
    # Large-order grouping and collective sampling.
    pb([(4, 2000)], 10**7)
    pb([(2**20, 20000)], 1000+10**7//100, F(1, 2))
    check(20*100 < 10**5 and 2*4+1 == 9 and 9**2 < 100, "slot capacities")
    pb([(400, 2000-10**7//1000)], 0)
    pb([(18*H, 0)], 1)
    pb([((18*H)**2, 0), (18*H, F(10001, 10))], 1010)
    pb([(1, 900)], 1000, F(99, 100))
    pb([(1, 0), (1, 1090)], 1100)
    moment_row(1010, 1, 900, F(789, 2))
    moment_row(1010, 1010, 1090, 80)
    moment_row(40, -940, -300, 150)
    moment_row(20100, 9000, 17600, 3050)
    check(F(4, 2**18) < F(1, 8) and F(2, 8)*F(4, 3) < 1,
          "witness sum at x >= 2 and D* >= 1")
    pb([(1, 0), (16, 6*2*10**7)], DS)
    pb([(10**4*L*3**3*2**20*3**2, 3000+20000+2002)], 30000)
    check(60000 < DS and 3*L >= 20*DS, "table scope and unsafe tuple")
    # Schedule, nominal cap, moment expectations and touching bounds.
    pb([(11, F(1, 10))], 1)
    pb([(1, -120)], 0, F(1, 10))
    check(10*F(9, 10)/2 >= 4 and -10-1 == -11, "stopping margins")
    pb([(4, F(41, 10))], 6)
    check(121-114 == 7 and 4-1000 == -996, "cost and cap")
    pb([(1, F(8, 1)+F(1, 10)-1000)], -991)
    pb([(8, 8), (1, F(1, 10))], 12)
    pb([(8, 12), (2, 12), (4, 12)], 40)
    pb([(100*(K+2)**3, 9-996), (100*(K+2)**3, 9-991)], -940)
    pb([(100*(K+1)*3**7, 10+5*1001+2*1000)], 9000)
    pb([(2*H*3*(1+3*L**3), 2002)], 9000)
    pb([(8, 6+8), (4, 6)], 16)
    pb([(4, -2400+2000)], -300)
    pb([(100, 16-228), (3, -300), (8, -120-996),
        (32, -120-1988+1100)], -190)
    check(12-2000 == -1988 and 2*4+1+4 <= 20 and 4**2//2 == 8,
          "endpoint and product corrections")
    pb([(1, -190)], -120-22, F(1, 2))
    pb([(2, 1+121-190)], -67)
    pb([(1, -67), (1, -69)], -40)
    pb([(1, 11+121-190)], 0)
    check(F(8*10, 9)+1 < 10, "normalized cost drift")
    # Frozen mass, active rows/columns and pair losses.
    frozen = F(10, 2*10**14)  # log2 x <= 2 ln x
    check(frozen < F(1, 10**10), "frozen mass")
    pb([(2, -40+11)], 0, F(1, 10**12))
    err = F(1, 10**12)
    check((2*err+frozen)/(1-err) < F(1, 10**8), "active entries")
    check((1-err)/(1+err) > F(99, 100) and 5*frozen < F(1, 10**8),
          "pair baseline and loss")
    check(F(1, 10**8)/F(49, 100) < F(1, 100), "spoiled pairs")
    eps = F(1, 10**8)
    check((1+eps)/(1-eps)-1 < F(1, 10**6) and 1-(1-eps)/(1+eps) < F(1, 10**6),
          "normalization")
    check(1-F(2, 100)-F(2, 100) >= F(1, 2) and 4*F(1, 10**6)*2*2 < F(2, 10**5),
          "fractional leg load")
    check(1/(1+eps)-F(2, 10**5) >= F(1, 2) and 1/(1-eps)+F(2, 10**5) <= 2,
          "entrywise transport")
    check(2**5000//4 > 1, "integral rounding room")
    # Remaining capacities and final counts.
    pb([(1, -19*1000), (2, -40), (1, -60)], -31)
    pb([(2*10**6, 11)], 18*1000)
    pb([(4*L, -996), (16*L, F(1, 10)-4)], -3)
    pb([(32*L**2, F(1, 10)-4), (16*L**3, F(1, 10)-4)], -3)
    pb([(8, 11+2000-2400)], -100)
    pb([(1, -100)], 0, F(1, 64)-F(1, 100))
    pb([(2, -3), (1, -20), (1, -100)], 0, F(1, 10**7))
    pb([(400, -3)], 0, F(1, 20)-F(1, 50))
    check(2*2000*F(1, 10**7) == F(4, 10000) and
          F(4, 10000)+F(1, 10)+F(2, 100) < 1 and F(2, 1000) < F(1, 200),
          "integer leg load")
    check(10**6//1000-1 >= 10**6//2000, "floor loss")



def quotas(n, k):
    require(n >= 1 and k > 0, "order or palette")
    a, b = divmod(n, k)
    return (a+1,)*b + (a,)*(k-b)


def graph(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        require(0 <= u < n and 0 <= v < n and v != u and v not in adj[u],
                "not simple")
        adj[u].add(v)
        adj[v].add(u)
    return tuple(frozenset(row) for row in adj)


def edges(g):
    return [(u, v) for u, row in enumerate(g) for v in sorted(row) if u < v]


def triangle_free(g):
    require(all(g[u].isdisjoint(g[v]) for u, v in edges(g)), "triangle")


def validate(g, q, colors):
    n = len(g)
    require(len(q) > 0 and tuple(sorted(q, reverse=True)) == quotas(n, len(q)),
            "quota vector")
    require(len(colors) == n and all(type(c) is int and 0 <= c < len(q) for c in colors),
            "invalid labels")
    require(tuple(Counter(colors)[i] for i in range(len(q))) == tuple(q), "color sizes")
    require(all(colors[u] != colors[v] for u, v in edges(g)), "edge conflict")
    COUNTS["validated_colorings"] += 1


def exact(g, q):
    """Independent bit-mask subset recursion. No template assumptions."""
    masks = [sum(1 << v for v in row) for row in g]
    cols = tuple(i for i, b in enumerate(q) if b)

    @lru_cache(None)
    def solve(remaining, labels):
        if not labels:
            return () if remaining == 0 else None
        root = (remaining & -remaining).bit_length()-1
        avail = remaining & ~(masks[root] | (1 << root))
        seen = set()
        for i in labels:
            if q[i] in seen:
                continue
            seen.add(q[i])
            pool = [u for u in range(len(g)) if (avail >> u) & 1]
            for rest in combinations(pool, q[i]-1):
                chunk = (root,) + rest
                bits = sum(1 << v for v in chunk)
                if any(masks[v] & bits for v in chunk):
                    continue
                sub = solve(remaining ^ bits, tuple(c for c in labels if c != i))
                if sub is not None:
                    return ((i, chunk),) + sub
        return None

    solution = solve((1 << len(g))-1, cols)
    COUNTS["subset_searches"] += 1
    if solution is not None:
        output = [-1]*len(g)
        for i, chunk in solution:
            for v in chunk:
                output[v] = i
        validate(g, q, output)
        return tuple(output)
    return None


def assign(options, q):
    """Augmenting paths to labeled capacity slots, including zero capacities."""
    require(all(c >= 0 for c in q) and sum(q) == len(options), "capacity sum")
    slots = [i for i, c in enumerate(q) for _ in range(c)]
    adj = [tuple(j for j, i in enumerate(slots) if i in row) for row in options]
    owner, dest = {}, {}
    for root in range(len(options)):
        queue = deque([root])
        source = {}
        end = None
        while queue and end is None:
            v = queue.popleft()
            for j in adj[v]:
                if j in source:
                    continue
                source[j] = v
                if j not in owner:
                    end = j
                    break
                queue.append(owner[j])
        require(end is not None, "no saturating matching")
        while end is not None:
            v = source[end]
            owner[end] = v
            dest[v], end = end, dest.get(v)
    result = tuple(slots[dest[v]] for v in range(len(options)))
    check(all(c in options[v] for v, c in enumerate(result)), "slot eligibility")
    COUNTS["slot_matchings"] += 1
    return result


def safe(g, proposals):
    require(len(proposals) == len(g), "proposal domain")
    options = [set(row) - {c for u in g[v] for c in proposals[u]}
               for v, row in enumerate(proposals)]
    require(all(options), "vertex without a safe proposal")
    return options


def intervals(a, b, r, k):
    s, e = divmod(a+b+r, k)
    return any(max(a, i*s+max(0, e-k+i)) <= min(a+r, i*s+min(i, e))
               for i in range(k+1))


def copies(a, b, m, r=0):
    return graph(m*(a+b)+r, ((off+i, off+a+j) for off in range(0, m*(a+b), a+b)
                              for i in range(a) for j in range(b)))


def blow(base, t):
    return graph(len(base)*t, ((v*t+i, w*t+j) for v, w in edges(base)
                               for i in range(t) for j in range(t)))


def cycle(n):
    return graph(n, ((i, (i+1) % n) for i in range(n)))


def intervals_color(g, order, q):
    output = [-1]*len(g)
    start = 0
    for c, b in enumerate(q):
        for v in order[start:start+b]:
            output[v] = c
        start += b
    validate(g, q, output)


def three_supports(base, t):
    # Compute the maximal allowed supports directly, then test the slot-side
    # inequalities on all one-, two- and three-label subsets.
    n = len(base)
    independent = [bits for bits in range(1, 1 << n)
                   if all(not ((bits >> a) & (bits >> b) & 1) for a, b in edges(base))]
    maximal = [a for a in independent if not any(a != b and (a | b) == b for b in independent)]
    q = quotas(n*t, 3)
    for a, b, c in product(maximal, repeat=3):
        if a | b | c != (1 << n)-1:
            continue
        sets = (a, b, c)
        if any(t*bin(sets[i]).count("1") < q[i] for i in range(3)):
            continue
        if any(t*bin(sets[i] | sets[j]).count("1") < q[i]+q[j]
               for i, j in combinations(range(3), 2)):
            continue
        opts = [tuple(j for j in range(3) if sets[j] & (1 << (i//t))) for i in range(n*t)]
        validate(blow(base, t), q, assign(opts, q))
        return True
    return False


def arithmetic_and_obstructions():
    for k in range(2, 55):
        for e in range(k):
            for i in range(k):
                gap_term = min(i, e)-max(0, e-k+i+1)
                check(gap_term == min(i, e, k-i-1, k-e-1), "gap identity")
                for s in (1, 2, 3, 5, 9):
                    h = s+int(e > 0)
                    if min(i, k-i-1) > 2*h and s-gap_term > 1:
                        check(s-gap_term == s+int(2*e > k)-min(e, k-e), "central gap")
                COUNTS["interval_identities"] += 1
    for p in range(2, 46):
        for l in range(1, p):
            for r in range(1, p-l+1):
                f = p-l-r
                check((l+f-1)*(p-1)+(r-1) <= (p-1)**2 <= p*p-p+1, "padding")
                check(l*(p-1) < p*p and p*p*p*p >= (l-1)*(p-1)*p*p, "star exclusions")
                check((l+r+2*f)**2 >= 8*(l+r)*f, "AM-GM")
                COUNTS["padding_and_gap_cases"] += 1
    for m in range(1, 10):
        for p in range(2, 9):
            for vals in product(range(1, p+1), repeat=min(m, 4)):
                repeated = (vals*m)[:m]
                kept = list(repeated)
                while len(kept) >= p:
                    seen = {0: 0}
                    total = 0
                    for i, v in enumerate(kept[:p], 1):
                        total = (total+v) % p
                        if total in seen:
                            del kept[seen[total]:i]
                            break
                        seen[total] = i
                check(len(kept) < p and (sum(kept)-sum(repeated)) % p == 0, "zero sums")
                COUNTS["residue_reductions"] += 1
    for a in range(1, 7):
        for b in range(1, 8):
            for r in range(4):
                g = copies(a, b, 1, r)
                triangle_free(g)
                n = len(g)
                for k in range(2, n+2):
                    q = quotas(n, k)[::-1]
                    feasible = exact(g, q) is not None
                    check(feasible == intervals(a, b, r, k), "complete bipartite slots")
                    if a == 1:
                        check(feasible == (k*(r+2) > n), "padded star floor")
                        if r == 0:
                            check(feasible == (k >= 1+(b+1)//2), "star ceiling")
                    if a == b and r == 0:
                        s, e = divmod(n, k)
                        check(feasible == (k % 2 == 0 or (k//2)*s+min(e, k//2) >= a),
                              "equal sides criterion")
    for k in range(3, 120, 2):
        for t in range(1, 30):
            check(not intervals(k*t, k*t, 0, k), "odd divisor")
            COUNTS["odd_divisor_checks"] += 1
    for m in range(2, 8):
        for d in range(2, 9):
            g = copies(d, d, m)
            perm = [2*d*j+i+offset for offset in (0, d) for j in range(m) for i in range(d)]
            for k in range(2, min(12, len(g)+2)):
                intervals_color(g, perm, quotas(len(g), k)[::-1])
            stars = copies(1, d, m)
            if len(stars) <= 18:
                check((exact(stars, quotas(len(stars), 2)) is not None) ==
                      (m % 2 == 0 or d <= 2), "two star colors")
            for k in range(3, 13):
                q = quotas(len(stars), k)
                centers = [i for i, b in enumerate(quotas(m, k)) for _ in range(b)]
                opts = [({centers[i]} if j == 0 else set(range(k))-{centers[i]})
                        for i in range(m) for j in range(d+1)]
                validate(stars, q, assign(opts, q))
    pairs = list(combinations(range(5), 2))
    pet = graph(10, ((i, j) for i, j in combinations(range(10), 2)
                     if set(pairs[i]).isdisjoint(pairs[j])))
    p_order = [pairs.index(tuple(map(int, label))) for label in "01 02 03 04 34 14 13 12 23 24".split()]
    for base in (cycle(5), cycle(7), cycle(9), pet):
        triangle_free(base)
        n = len(base)
        for t in range(1, 10):
            g = blow(base, t)
            triangle_free(g)
            feasible = three_supports(base, t)
            check(feasible == (n in (7, 9) or t <= 2), "three supports")
            COUNTS["blowup_support_tests"] += 1
            if len(g) <= 20:
                check((exact(g, quotas(n*t, 3)) is not None) == feasible, "blow-up cross-check")
            for k in range(4, 13):
                q = quotas(len(g), k)
                order = p_order if n == 10 else [(2*i) % n for i in range(n)]
                if k == 4 and n == 10:
                    q = (q[0], q[3], q[1], q[2])
                intervals_color(g, [i*t+j for i in order for j in range(t)], q)


def sidon(n, count, modulus):
    vals, differences = [], set()
    for i in range(count):
        for x in range(i % modulus, n, modulus):
            new = {(x-y) % n for y in vals} | {(y-x) % n for y in vals}
            if len(new) == 2*i and 0 not in new and new.isdisjoint(differences):
                vals.append(x)
                differences.update(new)
                break
        else:
            raise RuntimeError("offset supply")
    return vals


def sharp_examples():
    for t in (3, 5, 7, 9, 11):
        p = 2*t*(t+1)
        d = p-t-2
        k = t*(20*t*t*p**3+1)
        n = (k//2)*p+t
        check(n % (t*t) == 0 and n//(t*t) > 10*p**3 and d >= t*t, "residue supply")
        step = ((2*d+t*t-1)//(t*t))*t*t
        s = [i+step*i*i for i in range(d)]
        check(step >= 2*d and step % (t*t) == 0 and 2*max(s) < n,
              "explicit difference realization")
        check(len({(a-b) % n for a in s for b in s if a != b}) == d*(d-1),
              "unique differences")
        for sign in (-1, 1):
            labels = Counter((sign*a) % (t*t) for a in s)
            check(len(labels) == t*t and min(labels.values()) >= 1, "all leaves covered")
            for i in range(d+1):
                check(len({(sign*a) % (t*t) for a in s[i:]}) >= t*t-i, "omitted leaves")
                check(p-1-(d-i)-i == t+1, "forced padding")
        D = n-d+1
        check(2*n+2*t*t == k*p and n//(t*t) <= D and 2*d < n, "family degrees")
        check(2*D+3*p-k*p == 4*t+6 and (4*t)**2 <= 8*p <= (4*t+2)**2,
              "sharp second term")
        check((k//2)*p+t == n and t*(t+1) > t*t, "class obstruction")
        COUNTS["connected_offset_examples"] += 1
    for p, k in ((4, 5), (6, 11), (8, 101), (10, 301)):
        n = k*p//2
        s = sidon(n, p-2, 1)
        check(len({(a-b) % n for a in s for b in s if a != b}) == (p-2)*(p-3),
              "regular C4 check")
        check(n % p != 0 and 2*n-2*(n-len(s)) == 2*p-4, "regular order")
        if n <= 40:
            g = graph(2*n, ((i, n+j) for i in range(n) for j in range(n)
                            if (j-i) % n not in s))
            triangle_free(g)
            for a in range(1, p):
                for left in combinations(range(n), a):
                    available = set(range(n, 2*n)).difference(*(g[i] for i in left))
                    check(len(available) < p-a, "no mixed class")
            if n <= 10:
                check(exact(g, quotas(2*n, k)) is None, "regular coloring impossibility")
        COUNTS["regular_offset_examples"] += 1



def transition_tests(g, cap):
    """Enumerate every trial state. Check every item before averaging."""
    theta = F(1, 8)
    n = len(g)
    trial_prob = {-1: 1-theta, 0: theta/2, 1: theta/2}
    delta = [theta*len(row)/2 for row in g]
    rho = max(delta)
    plus = [(1+b)/2 for b in delta]
    atoms = []
    for v in range(n):
        for block in (False, True):
            activities = (v,) if block else ()
            atoms.append(("mass", ((v, 0),), activities))
            atoms.append(("cost", ((v, 1),), activities))
            if block:
                atoms.append(("pair", ((v, 0), (v, 1)), activities))
                atoms.append(("free", (), activities))
            for y in sorted(g[v]):
                atoms.append(("energy", ((v, 0), (y, 0)), activities+(y,)))
    total = F(0)
    means = [[F(0)]*3 for _ in atoms]
    # A nonzero cost also tests the multiplicative cross term.
    old_cost = F(2, 7)
    for trials in product((-1, 0, 1), repeat=n):
        prob = F(1)
        for c in trials:
            prob *= trial_prob[c]
        total += prob
        active = [int(x >= 0) for x in trials]
        rejected = [sum(trials[y] == c for y in g[v]) if c >= 0 else 0
                    for v, c in enumerate(trials)]
        free = [not a or j > 0 for a, j in zip(active, rejected)]
        new_w = [[plus[v] if free[v] and all(trials[y] != c for y in g[v]) else F(0)
                  for c in (0, 1)] for v in range(n)]
        for u, v in edges(g):
            check(free[u] or free[v] or trials[u] != trials[v], "permanent conflict")
            if not free[u]:
                check(new_w[v][trials[u]] == 0, "permanent edge loss")
            if not free[v]:
                check(new_w[u][trials[v]] == 0, "permanent edge loss")
        for idx, (kind, entries, acts) in enumerate(atoms):
            endpoints = {v for v, _ in entries} if kind == "energy" else set()
            events = {(y, c) for v, c in entries for y in g[v] if y not in endpoints}
            count = sum(active[y] for y in acts)+sum(trials[y] == c for y, c in events)
            joint = count*(count-1)//2
            loss = sum(rejected[y] for y in acts)
            for j, val in enumerate((count, joint, loss)):
                means[idx][j] += val*prob
            gplus, observed = F(1), F(1)
            for v, c in entries:
                gplus *= plus[v]
                observed *= new_w[v][c]
                if kind == "energy" and new_w[v][c] > cap:
                    observed = F(0)
                if kind == "cost":
                    observed *= old_cost+delta[v]
                    gplus *= old_cost+delta[v]
            if kind == "free":
                observed = F(int(free[acts[0]]))
            if entries and entries[0][0] not in acts and not free[entries[0][0]]:
                continue
            if kind != "energy":
                check(gplus*(1-count) <= observed, "lower item")
            check(observed <= gplus*(1-count+joint+loss), "upper item")
            COUNTS["item_inequalities"] += 1
        COUNTS["trial_patterns"] += 1
    check(total == 1, "trial probability")
    for (kind, entries, acts), (linear, pairs, reject_sum) in zip(atoms, means):
        nominal = len(acts)*theta+sum(delta[v] for v, _ in entries)
        charge = 0
        if kind == "energy":
            u, v = (a for a, _ in entries)
            charge = theta*(2+len(g[u] & g[v]))/2
        check(linear == nominal-charge, "endpoint and common-source omission")
        check(pairs <= linear**2/2 <= 8*rho**2, "quadratic mean")
        check(reject_sum <= 2*theta*rho, "rejection mean")
        COUNTS["exact_step_means"] += 1


def sampling_tests():
    # Exact arithmetic on a nonconstant resampling weight with disjoint rows.
    t = F(1, 8)
    for trials in (2, 3, 4):
        for labels in product(range(2), repeat=trials):
            r = []
            for i in range(trials):
                r.append(tuple((v, sum(v in (old, old+1) for old in labels[:i]))
                               for v in (labels[i], labels[i]+1)))
            check(len({cell for row in r for cell in row}) == 2*trials, "duplicate table cell")
            mean = sum((t**sum(bits)*(1-t)**(2*trials-sum(bits)) for bits in
                        product((0, 1), repeat=2*trials) if all(bits)), F(0))
            check(mean == (t*t)**trials, "table product")
            COUNTS["table_products"] += 1
    # Balanced group sizes from the rotating remainders.
    for m in range(2, 10):
        for q0 in range(2, 6):
            for k in range(m*q0, m*(q0+1)):
                for a in (1, 2, 10):
                    for b in (0, 1, k//2, k-1):
                        n = a*k+b
                        q = quotas(n, k)
                        sizes = [sum(q[i::m]) for i in range(m)]
                        rows = [[0]*m for _ in range(n//m)]
                        idx = 0
                        for col, total in enumerate(sizes):
                            for _ in range(total):
                                rows[idx][col] += 1
                                idx = (idx+1) % len(rows)
                        check(all(m <= sum(row) <= 2*m and max(row) <= 9 for row in rows),
                              "split bounds")
                        check([sum(c) for c in zip(*rows)] == sizes, "group sums")
                        COUNTS["group_schedules"] += 1
    # Compare sampling-without-replacement probabilities with direct enumeration.
    for vec in ((0, 0, 1, 2), (0, 1, 1, 2, 2)):
        arrangements = sorted(set(permutations(vec)))
        for prefix_len in range(len(vec)-1):
            for prefix in sorted({p[:prefix_len] for p in arrangements}):
                cond = [p[prefix_len:] for p in arrangements if p[:prefix_len] == prefix]
                left = Counter(vec)-Counter(prefix)
                m = len(vec)-len(prefix)
                for a, b in product(range(3), repeat=2):
                    direct = F(sum(p[:2] == (a, b) for p in cond), len(cond))
                    formula = F(left[a]*(left[b]-int(a == b)), m*(m-1))
                    check(direct == formula, "prefix assignment")
                    COUNTS["permutation_conditionals"] += 1
    # Central moments on overlapping indicators using independent exact enumeration.
    for n in (3, 4, 5):
        g = cycle(n)
        samples = list(product(range(2), repeat=n))
        counts = [sum(row[u]*row[v] for u, v in edges(g)) for row in samples]
        mu = F(sum(counts), len(samples))
        for h in (2, 4, 6):
            moment = sum((v-mu)**h for v in counts)/len(samples)
            u = n
            check(0 < moment <= (4*h)**(3*h)*max(mu, u)**(h//2)*u**(h//2), "central moment")
            COUNTS["central_moments"] += 1
    for g in (cycle(3), cycle(4), copies(2, 3, 1)):
        for cap in (F(1, 2), F(9, 16), F(1)):
            transition_tests(g, cap)
    # With-replacement proposal witnesses. A neighbor may be reused.
    g = cycle(4)
    witnesses = 0
    success = 0
    for values in product(range(3), repeat=8):
        proposals = [values[i:i+2] for i in range(0, 8, 2)]
        count = 1
        for a in proposals[0]:
            count *= sum(proposals[v].count(a) for v in g[0])
        witnesses += count
        options = [set(row)-{c for u in g[v] for c in proposals[u]}
                   for v, row in enumerate(proposals)]
        check(bool(count) == (not options[0]), "unsafe witness equivalence")
        if all(options):
            for u, v in edges(g):
                check(options[u].isdisjoint(options[v]), "unsafe overlap")
            q = (1, 2, 1)
            if any(tuple(row.count(i) for i in range(3)) == q for row in product(*options)):
                out = assign(safe(g, proposals), q)
                validate(g, q, out)
                success += 1
        COUNTS["proposal_patterns"] += 1
    check(F(witnesses, 3**8) == F(16, 9) and success > 0, "with-replacement expectation")
    # An explicit two-leg reroute, with separate first/second counters.
    q = (2, 2, 2, 2)
    proposals = [(0, 1), (0, 1), (0, 3), (1, 2), (1, 0), (2, 3), (3, 2), (3, 0)]
    g = graph(8, [(0, 5), (1, 6), (2, 3), (3, 7), (4, 5)])
    opts = safe(g, proposals)
    initial = [p[0] for p in proposals]
    for i, j in ((0, 1), (1, 2)):
        v = next(v for v, pair in enumerate(proposals) if pair == (i, j) and initial[v] == i)
        initial[v] = j
    validate(g, q, initial)
    validate(g, q, assign(opts, q))
    # Exhaust every eligibility matrix on 3 vertices and 3 singleton slots.
    for bits in range(1 << 9):
        opt = [{c for c in range(3) if bits & (1 << (3*v+c))} for v in range(3)]
        direct = any(all(c in opt[v] for v, c in enumerate(p)) for p in permutations(range(3)))
        if direct:
            assign(opt, (1, 1, 1))
        else:
            try:
                assign(opt, (1, 1, 1))
            except ValueError as failure:
                check(str(failure) == "no saturating matching", "unexpected cut")
            else:
                raise RuntimeError("accepted a deficient graph")
        COUNTS["eligibility_matrices"] += 1



def flow_checks(matrix, raw):
    n, q = len(raw), len(raw[0])
    require(len(matrix) == n and all(len(row) == q for row in matrix), "matrix shape")
    require(all(sum(row) == 1 for row in matrix), "row sums")
    require(all(sum(col) == F(n, q) for col in zip(*matrix)), "column sums")
    for i, row in enumerate(matrix):
        for j, value in enumerate(row):
            require(raw[i][j]/4 <= value <= 4*raw[i][j], "entry capacity")


def fractional_transport():
    # Perturb a positive row-stochastic matrix, rebalance via intermediate
    # colors and independently check integral realization at a reduced scale.
    q = 5
    n = 10
    for delta in (F(1, 10**8), F(-1, 10**8), F(1, 10**9)):
        a = [[F(1, q)]*q for _ in range(n)]
        for i in range(n):
            a[i][0] += delta*(1+i % 3)
            a[i][1] -= delta*(1+i % 3)
        c, d = (0, 1) if delta > 0 else (1, 0)
        amount = sum(row[c] for row in a)-F(n, q)
        m = [row[:] for row in a]
        for k in range(2, q):
            for left, right in ((c, k), (k, d)):
                joint = sum(row[left]*row[right] for row in a)
                for idx, row in enumerate(a):
                    val = amount*row[left]*row[right]/((q-2)*joint)
                    m[idx][left] -= val
                    m[idx][right] += val
        flow_checks(m, a)
        check(all(row[j]/2 <= m[i][j] <= 2*row[j] for i, row in enumerate(a)
                  for j in range(q)), "tighter capacity before rounding")
        denominator = 10*q
        lows = [[-((-v*denominator)//4) for v in row] for row in a]
        highs = [[(4*v*denominator)//1 for v in row] for row in a]
        # Unit paths from rows to columns with reverse arcs.
        sent = [row[:] for row in lows]
        for root in range(n):
            while sum(sent[root]) < denominator:
                queue = deque([root])
                parent = {root: -1}
                end = None
                while queue and end is None:
                    u = queue.popleft()
                    if u < n:
                        for j in range(q):
                            if sent[u][j] < highs[u][j] and n+j not in parent:
                                parent[n+j] = u
                                queue.append(n+j)
                    else:
                        j = u-n
                        if sum(row[j] for row in sent) < n*denominator//q:
                            end = u
                            break
                        for i in range(n):
                            if sent[i][j] > lows[i][j] and i not in parent:
                                parent[i] = u
                                queue.append(i)
                check(end is not None, "augmenting fractional rounding")
                while end != root:
                    prev = parent[end]
                    if end >= n:
                        sent[prev][end-n] += 1
                    else:
                        sent[end][prev-n] -= 1
                    end = prev
        flow_checks([[F(x, denominator) for x in row] for row in sent], a)
        COUNTS["fractional_and_integral_flows"] += 1



def extension_checks():
    pb = power_bound
    check(10**32//4000 >= 10**20 and 4*10**28 < 10**32, "local sparsity scales")
    pb([(2, 10), (1, 0)], 11)
    pb([(4, 60)], 250-80)
    pb([(4, 80+60)], 141)
    pb([(2, 60+141-250), (8, 60+282-1000)], 0, F(1, 2))
    pb([(1, -80)], 0, F(1, 2))
    pb([(3, -5), (3, -80)], -1, F(1, 2))
    check(F(1, 4)/(2+F(1, 2)) >= F(1, 12), "minimum degree margin")
    pb([(12, 1)], 189, F(1, 4))
    pb([(1, -59), (2, -69), (1, -49), (1, -250)], 0, F(1, 2))
    pb([(2, -10), (2, 11-60), (3, 22-60)], -5, F(1, 2))
    pb([(1, -10), (2, 11-60), (1, 22-60)], 0)
    # Induction for the split. Use exact hundredths throughout.
    pb([(4*H, F(1, 10))], F(11, 100))
    pb([(4*H, F(111, 100))], F(112, 100))
    pb([(2*(4*H)**3, 0)], F(1, 100))
    for b, a, t, gap in ((101, 11, 80, 24), (202, 112, 180, 23)):
        check(F(t, 100)-F(a+b, 200) == F(gap, 100), "split moment gap")
        check(F(gap-1, 100) >= F(1, 5) and H//5 >= 20*DS, "split table weight")
        COUNTS["split_moment_rows"] += 1
    pb([(16, F(212, 100))], DS)
    pb([(18, F(-9, 100)), (3, F(-1, 5))], F(-6, 100))
    pb([(54, F(-8, 100)), (9, F(-1, 5))], F(-6, 100))
    pb([(100, F(-6, 100))], F(-5, 100))
    check(3**3*100**50 > 2**3*101**50, "geometric ancestor sum")
    pb([(1, F(-9, 10)), (1, F(-1, 20))], F(-1, 1000))
    pb([(1, F(-1, 20))], 0, F(1, 10**28)-F(2, 10**32))
    # log2 v <= v^0.001 follows from the same bound using log2(log2 v).
    check(10**9 < 10**18//1000, "leaf logarithm")
    pb([(2, F(1, 1000)), (1, F(-1, 20))], F(1, 100))
    for y in range(2, 65):
        for larger in range(y+1):
            left = y//2
            got = (2*left*larger+y)//(2*y)
            check(max(0, larger-y+left) <= got <= min(larger, left), "rounded labels")
            for s in (1, 4):
                n = s*y+larger
                want = s*left+got
                check(abs(F(want, n)-F(left, y)) <= F(1, y), "split proportion")
                b = max(1, y//7)
                ends = [0]+list(range(b, n-b+1, b))+[n]
                positions = [v*want//n for v in ends]
                check(positions[0] == 0 and positions[-1] == want, "split totals")
                for i in range(len(ends)-1):
                    size = ends[i+1]-ends[i]
                    amount = positions[i+1]-positions[i]
                    check(b <= size <= 2*b and abs(amount*n-size*want) < n, "prefix rounding")
                COUNTS["balanced_splits"] += 1


def bridge(g, parts, q, loose):
    """Use the path procedure with padding and disjoint one-center transfers."""
    groups = [set(row) for row in parts]
    result = [-1]*len(g)
    step = 0

    def place(batch):
        nonlocal step
        require(len(batch) == q[step], "declared size")
        for v in batch:
            require(result[v] == -1, "reused witness")
            result[v] = step
        step += 1

    for v in loose:
        for row in groups:
            avail = sorted(row-g[v])
            if len(avail) >= q[step]-1:
                picked = avail[:q[step]-1]
                row.difference_update(picked)
                place([v]+picked)
                break
        else:
            raise ValueError("no padding")
    for i, row in enumerate(groups):
        first = step
        rest = len(row)
        while rest and rest >= q[step]:
            rest -= q[step]
            step += 1
        last = step
        step = first
        if rest:
            require(i+1 < len(groups), "last remainder")
            nxt = groups[i+1]
            reserved = []
            for j in range(last, last+rest):
                for v in sorted(row):
                    avail = sorted(nxt-g[v])
                    if len(avail) >= q[j]-1:
                        picked = avail[:q[j]-1]
                        reserved.append([v]+picked)
                        nxt.difference_update(picked)
                        row.remove(v)
                        break
                else:
                    raise ValueError("no center")
        while step < last:
            picked = sorted(row)[:q[step]]
            row.difference_update(picked)
            place(picked)
        if rest:
            for batch in reserved:
                place(batch)
        check(not row, "uncovered part")
    validate(g, q, result)
    COUNTS["path_constructions"] += 1


def mixed_test(g, side, q):
    """Test equal positive quotas on two independent sides with no exceptions."""
    vset = frozenset(range(len(g)))
    require(q and all(type(s) is int and s == q[0] > 0 for s in q)
            and sum(q) == len(g), "equal positive quotas covering the graph")
    require(side <= vset and all((u in side) != (v in side) for u, v in edges(g)),
            "two independent sides")
    p = q[0]

    @lru_cache(None)
    def visit(rem, budget):
        # Each mixed class removes p vertices, so divisibility on one side
        # implies divisibility on the other and both can be filled purely.
        if len(rem & side) % p == 0:
            return True
        if not budget:
            return False
        for chunk in combinations(sorted(rem), p):
            part = frozenset(chunk)
            if part.isdisjoint(side) or part <= side:
                continue
            if not any(g[u] & part for u in part) and visit(rem-part, budget-1):
                return True
        return False
    return visit(vset, p-1)


def small_reductions():
    for t in (19, 32, 47):
        for m in range(2, 6):
            n = m*t+2
            g = graph(n, [(i, i+t) for i in range((m-1)*t)]+[(0, n-1), (1, n-2)])
            triangle_free(g)
            for k in (n//3+1, n//4+1, n//2+1):
                bridge(g, [range(i*t, (i+1)*t) for i in range(m)],
                       quotas(n, k)[::-1], [n-1, n-2])
    for a, b, k in ((4, 2, 3), (5, 3, 4), (5, 4, 3), (4, 5, 3), (6, 4, 5)):
        # All twenty fixtures have equal quotas.
        n = a+b
        for missing in ((), ((0, a),), ((0, a), (0, a+1)), ((0, a), (1, a+1))):
            g = graph(n, [(i, j) for i in range(a) for j in range(a, n)
                          if (i, j) not in missing])
            q = quotas(n, k)
            actual = exact(g, q) is not None
            check(mixed_test(g, frozenset(range(a, n)), q) == actual, "mixed certificate")
            COUNTS["mixed_certificate_tests"] += 1



def log_interval(a, levels=32):
    """Certified ln(a) by binary scaling followed by the atanh series."""
    require(a >= 1 and levels > 0, "positive series argument")

    def series(x):
        y = (x-1)/(x+1)
        lo = 2*sum((y**(2*j+1)/(2*j+1) for j in range(levels)), F(0))
        return lo, lo + 2*y**(2*levels+1)/(1-y*y)

    idx = a.bit_length()-1
    l2, u2 = series(F(2))
    lr, ur = series(F(a, 1 << idx))
    return idx*l2+lr, idx*u2+ur


def threshold_certificate(d, k, c):
    require(d >= 2 and k >= 1 and c >= 1, "invalid threshold arguments")
    low, high = log_interval(d)
    require(low*k > c*d, "strict color threshold")
    check(high >= low, "interval direction")


def floor_palette(n, t):
    """Section 11 with smaller quota t. Return k and the number of larger quotas."""
    k = (2*n)//(2*t+1)
    a, b = divmod(n, k)
    check(a == t and k <= 2*b < k+2*t+1 and 3*min(b, k-b) >= k,
          "floor palette counts")
    return k, b


def boundary_checks():
    check(10**60//2 > 12 and (10**30//2)**6 > 720*100, "exponential series margins")
    check(3**2 > 2 and 3*4 >= 4**2//2, "monotonicity and substitution")
    check(2*F(1, 10**30) < 1 and 4*F(1, 10**30) < 1, "order offset interval")
    check(F(10**31, 2) > 10**30 and 3*2*10**31 < 10**32, "chosen palette bounds")
    check((10**31)**3 > 6*800 and F(10**33, 10**31) >= 100,
          "large degree and multiplicity cutoff")
    # For a>=2^100, log(a)/a<=1/sqrt(a)<=2^-50, a^(-a)<=2^-100.
    check(16*F(1, 2**50) < F(1, 2) and 2*F(16, 2**50)**3 < F(1, 2),
          "Ramsey weights")
    check(6*F(16**3, 10**6*2**50)+F(1, 2**100) < F(1, 4), "triangle product")
    check(2*F(16**3, 10**6)+F(1, 2**100) < F(1, 2) and 8*(2**100-1) > 7*2**100,
          "independent-event product")
    check(F(1, 4)*2 < 1 and F(1, 2**100)*10**6 < 1, "isolated center gap")
    for i in [2, 3, 5, 10, 97, 2**20, 2**100, 2**1000]:
        lo, hi = log_interval(i)
        check(0 < lo < hi and hi-lo < F(1, 2**80), "log interval")
        check(lo >= F(i.bit_length()-1, 2) and hi <= i.bit_length(), "log bounds")
        k = (i*AUX_PALETTE)//lo+1
        threshold_certificate(i, k, AUX_PALETTE)
        COUNTS["strict_log_intervals"] += 1
    for t in (3, 5, 7, 9, 11, 15, 17, 51, 105):
        p = 2*t*(t+1)
        for k in (t*(20*t*t*p**3+1), t*(20*t*t*p**3+3)):
            D = ((k-1)//2)*p+t-(p-t-2)+1
            check(D == k*p//2-t*t-p+t+3 and F(D, k) < F(p, 2),
                  "last-failure substitution")
            check(F(p, 2)+F(2, AUX_PALETTE) < (t+1)**2 and t*t <= F(p, 2),
                  "last-failure root interval")
            check(k*p-2*D == 3*p-4*t-6, "last-failure excess")
            COUNTS["degree_substitutions"] += 1
    for size in range(2, 64):
        for t in (2, 3, 6, 12):
            n = 101*(t+1)**3+size
            # Retain the auxiliary nearest-integer sample for comparison.
            k = (2*n+t)//(2*t+1)
            a, b = divmod(n, k)
            check(a == t and 3*min(b, k-b) >= k, "nearest-integer counts")
            COUNTS["chosen_palettes"] += 1
            # The default q_0 = s (here t) and every adaptive |R| at this s.
            floor_palette(n, t)
            COUNTS["floor_palettes"] += 1
            for r_size in range(t, (2*t+1)**2):
                j = r_size//t
                q0 = r_size//j
                k, larger = floor_palette(n, q0)
                need = r_size-j*q0
                check(t <= q0 <= 2*t and 3*j < k and 0 <= need < j,
                      "adaptive quotient and remainder")
                check(need <= larger and j-need <= k-larger and
                      (j-need)*q0 + need*(q0+1) == r_size, "exact cover of R")
                COUNTS["adaptive_palettes"] += 1
            for u in range(t*t, t*t+size):
                j, r = divmod(u, t)
                check(r < t <= j and u == (j-r)*t+r*(t+1), "two sizes")


def negative_controls():
    g = graph(4, [(0, 1)])
    q = (2, 2)
    validate(g, q, (0, 1, 1, 0))
    reject("strict color threshold", threshold_certificate, 10**6, 100, 1000)
    reject("zero degree", threshold_certificate, 0, 1000, 1)
    reject("loop", graph, 1, [(0, 0)])
    reject("duplicate edge", graph, 2, [(0, 1), (1, 0)])
    reject("missing vertex", graph, 2, [(0, 2)])
    reject("triangle", triangle_free, cycle(3))
    reject("empty palette", quotas, 8, 0)
    star, unequal = copies(1, 9, 1), quotas(10, 3)
    check(unequal == (4, 3, 3) and exact(star, unequal) is None
          and not intervals(1, 9, 0, 3), "star center needs a singleton")
    reject("unequal quotas in mixed test", mixed_test, star, frozenset(range(1, 10)), unequal)
    reject("illegal quotas", validate, g, (3, 1), (0, 1, 0, 0))
    reject("wrong population", validate, g, q, (0, 1, 1, 1))
    reject("negative color", validate, g, q, (0, -1, 0, 1))
    reject("unknown color", validate, g, q, (0, 1, 2, 1))
    reject("missing color", validate, g, q, (0, 1, 0))
    reject("conflict", validate, g, q, (0, 0, 1, 1))
    reject("capacity mismatch", assign, [(0,), (1,)], (1, 2))
    reject("Hall deficit", assign, [(0,), (0,), (1, 2)], (1, 1, 1))
    reject("no safe option", safe, g, [(0, 1), (1, 0), (0,), (1,)])
    reject("residual edge", safe, g, [(0,), (0,), (1,), (1,)])
    reject("wrong table size", safe, g, [(1,)])
    reject("weak concentration", moment_row, 1010, 1010, 1010)
    reject("impossible U", moment_row, 10, 11, 21)
    reject("too coarse small cut", power_bound, [(1, 960)], 930)
    reject("exhausted bridge", power_bound, [(2, 200)], 200, F(1, 2))
    reject("endpoint slack", power_bound, [(1, -190)], -191)
    raw = [[F(1, 2)]*2 for _ in range(2)]
    reject("unbalanced flow rows", flow_checks, [[1, 1], [0, 0]], raw)
    reject("unbalanced flow columns", flow_checks, [[0, 1], [0, 1]], raw)
    reject("disallowed trial", flow_checks, [[0, 1], [1, 0]], raw)
    check(len(NEG) == len(set(NEG)) == 27, "negative coverage")


def main():
    hygiene = ast_check()
    scale_checks()
    boundary_checks()
    extension_checks()
    small_reductions()
    arithmetic_and_obstructions()
    sharp_examples()
    sampling_tests()
    fractional_transport()
    negative_controls()
    auxiliary = {
        "scale_checks": {"H": H, "L": L, "K": K, "DS": DS},
        "power_envelopes": {"minimum_log2_X": MIN_LOG2_X},
        "moment_rows": {"H": H, "DS": DS},
        "split_moment_rows": {"H": H, "DS": DS},
        "strict_log_intervals": {"palette_constant": AUX_PALETTE},
        "degree_substitutions": {"root_interval_offset": str(F(2, AUX_PALETTE))},
        "chosen_palettes": "nearest integer to 2n/(2t+1)"
    }
    print(json.dumps({"status": "PASS", "ast": hygiene, "checks": dict(COUNTS),
                      "auxiliary_checks": auxiliary,
                      "negative_controls": len(NEG), "rejections": NEG,
                      "scope": "exact arithmetic and finite tests; unbounded proofs are analytic"},
                     sort_keys=True))


if __name__ == "__main__":
    main()

