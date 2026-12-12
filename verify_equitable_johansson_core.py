#!/usr/bin/env python3
"""Offline exact arithmetic certificates and independent finite experiments.

No proof assistant is invoked. The induction arguments in main.tex are analytic.
Finite graph oracles use zero-based vertices and names.
"""
import ast
import itertools
import json
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

counts = Counter()
controls = []


def check(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def cert(ok, reason):
    check(ok, reason)
    counts["arithmetic_checks"] += 1


def negative(name, condition):
    check(not condition, "negative control accepted: " + name)
    check(name not in controls, "duplicate negative control")
    controls.append(name)


def source_audit():
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    bad = [0, 0, 0, 0]
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            ident = getattr(node.func, "id", getattr(node.func, "attr", ""))
            if ident in {"eval", "exec", "compile", "__import__"}:
                bad[0] += 1
        if isinstance(node, ast.Pass):
            bad[1] += 1
        if isinstance(node, ast.Assert):
            bad[2] += 1
        if isinstance(node, ast.ExceptHandler):
            if not any(isinstance(s, ast.Raise) for s in node.body):
                bad[3] += 1
    check(bad == [0, 0, 0, 0], "AST audit")
    return bad


def decay(coef, logs, power, bits=4096):
    """Upper endpoint for c*(1+ln x)^logs / x^power, x>=2^bits.
    The logarithmic derivative is nonpositive since ln 2 > 1/2.
    Downward rounding the binary exponent weakens the estimate.
    """
    power = F(power)
    check(coef >= 0 and logs >= 0 and power >= 0, "invalid monomial")
    check(2 * logs <= bits * power, "interval is not decreasing")
    return F(coef) * (bits + 1) ** logs / (1 << min(2048, int(bits * power)))


def small_polynomials():
    # All entries express sums of positive monomials divided by a
    # common leading power of Q. Maximize lower powers at Q=2.
    def poly(terms, top):
        check(all(i <= top for i, c in terms), "power order")
        return sum(F(c, 2 ** (top - i)) for i, c in terms)
    cert(8 < 10 and (1 << 409600) > 10**8 * 2**8, "k vs Q^8")
    cert(poly([(6, 200), (7, 200)], 8) < 10**8 // 4, "ejection and insertion")
    cert(poly([(5, 500), (3, 20)], 5) < 1000, "one side budget")
    cert(poly([(1, 1), (4, 100)], 5) < 500, "second core lower size")
    cert(poly([(5, 1000), (6, 200), (1, 2)], 8) < 10**8 // 4,
         "degree exceeds one-side and ejection losses")
    cert(poly([(1, 1), (2, 4)], 3) <= 10, "T after ejections")
    cert(poly([(2, 2), (1, 1)], 2) < 4, "flexible fillers")
    cert(poly([(4, 8), (1, 1)], 4) < 100, "disjoint stars")
    cert(poly([(3, 1), (2, 1)], 3) < 10, "filler and residue sizes")
    cert(poly([(3, 10), (1, 1)], 8) < 10**8 // 8, "rigid independent")
    cert(2 * 4 < 10 and 1 < 10, "switch balls and profile margins")
    cert(2 * 501 * 8192 < 20_000_000, "scale conversion")
    cert(2_500_000 > 4096 * 500, "dyadic cutoff")
    cert(4 * 5_000_000 <= 30_000_000, "small degree minimum palette")
    cert(3 * 2 < 30_000_000 and 4 * 2 < 9, "minimum and 3D")
    cert(decay(10**6, 6, 1, 5_000_000) < 1, "large D vs log powers")
    cert(6 > 1 + 2 + 1 and 10**4 > 2 * 3**3 * 3, "minimum fillers")
    # m >= 2^40 in the triangle alteration. ln(2m^4)<=5(1+ln m).
    cert(decay(5, 1, F(1, 2), 40) <= F(1, 8), "Ramsey logarithm")
    cert(F(4, 3 * 2**40) + F(1, 2) < 1 and F(2, 2**20) < 1,
         "triangle deletion and b/w")
    cert(4 * 2 < 10 and 2 * 2 < 10, "4-cycle switching and root budget")
    for k in range(4, 34):
        for d in range(2, 39):
            nmax = k * (2 * d - 3) // (k - 3)
            cert((k - 3) * nmax <= k * (2 * d - 3) < (k - 3) * (nmax + 1),
                 "last possible order")
            for n in range(max(k + 1, nmax - 4), nmax + 6):
                if n <= 2 * d + 3 * ((n + k - 1) // k) - 6:
                    cert(n <= nmax, "envelope implies scan bound")


def weight_certificates():
    h = 10**6
    l = 10**6
    e = F(1, 800)
    tiny = F(1, 2**100)
    cert(4096 >= 2 * 500 and 500 + F(500, 4096) < 501, "dyadic int range")
    cert(F(2048, 8192) >= F(1, 4), "lambda lower")
    cert(decay(10**30, 10, F(1, 4)) < 1, "log absorption")
    cert(decay(1, 0, 11) + decay(4, 1, 1) < 1, "T bound")
    cert(decay(1, 0, 10) < F(1, 2), "u overshoot")
    cert(500 // 10 == 50 and 2 * 50 < 500, "block extent")
    cert(decay(1, 1, 5) < 1, "D<=k^1.01")
    cert(decay(1, 1, 1) < F(1, 100), "k^(11/10) exceeds envelope")
    cert(2 + 2 * F(101, 100) < 6 and 2 * F(101, 100) < 3 and
         6 + 3 + 7 < 20 and 3 * 2 < 7, "sampling scopes")
    cert(1 - 2 * tiny > F(9, 10) and tiny < 1, "positive scales")
    cert(4 * 2 < 2**20 and 400 - 20 > 2 + 1, "witness tree geometric bound")
    # All inequalities involving x^-1 or smaller can use tiny.
    cert(decay(1, 0, 1) < tiny, "dyadic proxy")
    cert(F(1, 2) * (1 + 3 * e) / (1 - e)**2 +
         tiny * (1 + e) / (1 - e)**2 < F(51, 100), "small cut squares")
    cert(2 + 4 == 6 and 2 + 8 + 16 + 4 == 30, "signed indicators")
    cert((1 + 90 * e + tiny * (1 + 6 * e)) / (1 - e)**2 - 1 < F(12, 100),
         "complement second moment")
    cert(2 * (1 - 6 * e) / (1 + e) - 2 + F(1, 3) - F(12, 100) >= F(18, 100),
         "complement slack")
    cert(F(18, 100) - F(1, 8) > F(9, 8) * tiny and
         F(51, 100) < F(7, 8) * (1 - tiny), "actual count normalization")
    cert(2 / (1 - e) + tiny < 4, "rounded capacity")
    cert(2 * F(3, 2) - 2 == 1 and 1 - F(2, 3) == F(1, 3), "cut crossover")
    cert(decay(4, 1, 9) <= F(1, 10), "trial loss bound")
    # rho <= 10*(1+ln x)*x^-9. Bound (28) after multiplying by x^16.
    err = (decay(1000 * 100, 3, 2) + decay(4000, 2, 3) +
           decay(1000, 1, 493) + decay(128, 0, 3))
    cert(err < 1, "primary secondary and triangle errors")
    cert(2 + 1 - 3 == 0 and 3 - 20 == -17,
         "three position factors after cancellation of k^3")
    cert(4 * 8 + 8 <= 1000 and 1 + 3 < 2**12, "endpoint and witness terms")
    cert(decay(32, 1, 3) < 1, "rejected increments")
    cert(decay(10**5 * (4*h + 1)**3, 4, 1) <= 1, "conditional touched terms")
    cert(50 - 2 * 4 - 1 >= 41 and 500 - 4 - 1 >= 41, "statistic scales")
    cert(decay((4*h)**3, 0, 1) <= 1 and 16 + F(1 + 4 - 41, 2) == -2,
         "centred power")
    cert(h >= 501 * 400 and 2 * l >= 501 * 400, "test probabilities")
    cert(4 * tiny < 1 and (1 - tiny)**(-2) < 2 and 11 - 15 == -4,
         "one step tolerance and normalization")
    cert(F(8, 8192) + 2*tiny < F(1, 900), "deletion account")
    cert(F(1, 900) + 2*tiny < e and 2*tiny < F(1, 4), "row and column")
    cert((1 + 2*tiny)/900 + (1 + e)/900 + F(1, 900**2) + 10*tiny < 3*e,
         "partner losses")
    cert(2*(1+2*tiny)/900 + 2*tiny < 3*e, "rare pair losses")
    cert(4 * 2 == 8 and 6 + 1 == 7 and 10 - 15 == -5, "signed increment sum")
    cert((1-tiny)/2 > F(1, 3) and 50 - 4 - 1 == 45, "final B")
    cert(decay(4*l, 1, 1) < 1, "all unsafe")
    cert(decay(12*l**3, 1, 2) < F(1, 2), "incidence expectation")
    cert(decay(60*l**3*(4*h + 1)**2, 0, 1) < 1, "final touched variables")
    cert(decay((4*h)**3 * 4, 0, 20) < 1 and F(1 - 45, 2) + 1 == -21,
         "sampling moments")
    cert(decay(3*(4*h)**2, 0, 1) < 1 and
         1 + 501*3 + (1+2-45)*h <= -501*400, "trace bound")
    cert(2 + 8 + 4 + 2*6 <= 40 and 40 + 4 == 44, "signed trace aggregation")
    cert(F(1, 8) - 44*tiny >= F(1, 10) and 21*tiny < F(1, 20),
         "capacity and slack")
    cert(2**45 >= 20 and 2 + 2 * 4 <= 20, "unit quota errors")
    negative("oversized moment tolerance", 19 + F(1 + 4 - 41, 2) <= -1)
    negative("too small a block", 16 + F(1 + 4 - 35, 2) <= -1)
    negative("excessive truncation drift", F(8, 4096) <= F(1, 900))
    negative("lost complement margin", F(1, 3) - 200*e > F(1, 8))
    negative("reduced all-unsafe exponent", 2 * 10**4 >= 501*400)
    negative("missing endpoint factor", F(1, 8) - F(44, 1000) >= F(1, 10))


def extension_certificates():
    bits = 500 * 4096

    def at(coef, logpower, power):
        # Pass the full rational exponent to decay, including gaps below 1/100.
        return decay(coef, logpower, power, bits)

    def pool_exponents(u, delta):
        return 2*u - F(8, 5), 1 - u, delta - u

    def extracts(parameters, u):
        gamma, a, _, _, delta, _ = parameters
        high, first, second = pool_exponents(u, delta)
        # Divide each target (p^a or 2p^gamma) by its greedy lower bound.
        ratios = ((5, high-a), (10, high-gamma),
                  (40, first-a), (4, second-gamma))
        return 0 < u <= F(8, 5) and all(
            gap > 0 and at(coef, 0, gap) < 1 for coef, gap in ratios)

    parameters = (F(1, 10), F(12, 100), F(87, 100), F(11, 100),
                  F(97, 100), F(1, 10**6))
    gamma, a, b, c, delta, beta = parameters
    u = F(173, 200)
    high, first, second = pool_exponents(u, delta)
    cert((high, first, second) == (F(13, 100), F(27, 200), F(21, 200)),
         "greedy exponents in both pools")
    cert(bits * min(high-a, high-gamma, first-a, second-gamma) == 10240,
         "smallest extraction gain at K")
    cert(extracts(parameters, u), "independent sets in both pools")
    old = (F(1, 10), F(14, 100), F(85, 100), F(12, 100),
           F(92, 100), F(1, 10**6))
    negative("old reservoir threshold gives zero high-degree exponent",
             extracts(old, F(4, 5)))

    cert(gamma < delta < 1 and (1-a-b, a-gamma, a-6*beta-c, c-gamma, b+c-delta)
         == (F(1, 100), F(2, 100), F(9994, 10**6), F(1, 100), F(1, 100)),
         "reservoir margins")
    cert(at(2, 0, 1-a-b) < F(1, 100) and at(2, 0, a-gamma) < F(1, 100),
         "packet losses")
    cert((F(2, 3)-F(1, 100)-F(1, 20))*F(99, 100) >= F(1, 2),
         "eligible packet volume")
    cert(at(8, 0, a-6*beta-c) + at(32, 1, a-6*beta) < 1,
         "reservoir failure sum")
    # Each floor-adjusted factor is at least half its leading power.
    cert(at(2, 0, b) < 1 and at(2, 0, c) + at(4, 0, c-gamma) < 1,
         "root sets and usable places per set")
    cert(at(4, 0, b+c-delta) + at(4, 0, b+c) + at(8, 0, b+c-gamma) < 1,
         "whole quota packing")

    cert(6 * F(1, 10) < 2 and 4 - 2 > 0 and F(4, 20) < F(1, 4), "fixed clique exponents")
    cert(10**6 // 20 >= 100 and 2**100 > 1000**3, "fixed clique floors")
    cert(10**9 // 4 == 250_000_000 and 250_000_000 // 4 > bits, "sparsity cutoff")
    cert(56*2 - 101 >= 9 and 156*2 - 3*101 >= 9, "sampling exponent")
    cert(at(8*400, 1, F(9, 100)) < 1 and at(2, 0, F(55, 100)) < 1,
         "sampling deviations")
    cert(F(2, 1)/F(49, 100)/(1-F(4, 5)) < 21, "branch geometric first bound")
    cert(F(51, 100)**11 < F(4, 5)**25 and
         F(2, 1)/F(49, 100)/(1-F(4, 5)) * F(4, 5) < 20, "summed degree errors")
    cert(1/(1-F(51, 100)) < 5, "order errors")
    cert(4*10**7 < 10**9 and at(20*10**7, 0, F(44, 100)) < F(1, 2), "leaf degree")
    cert(at(5, 0, 1) + at(60, 0, F(44, 100)) < F(1, 4), "leaf order")
    cert(F(49, 100)**8 > F(29, 100)**5 and
         at(3, 0, F(4, 100)) < F(29, 100)-F(51, 100)**2, "triangle allowance")
    cert(at(100, 2, F(360, 100)) < 1 and at(2, 0, F(36, 100)) < 1 and 501*8192 < 10**7,
         "leaf edge allowance")
    # The dyadic leaf log is at least ln(p)/501.
    cert(8192 * 501 <= 10**7, "log base")



def quota(n, k):
    q, r = divmod(n, k)
    return (q,) * (k-r) + (q+1,) * r


def sums(n, k):
    q, r = divmod(n, k)
    return {i*q+j for i in range(k+1)
            for j in range(max(0, i-k+r), min(i, r)+1)}


def complete_test(a, b, z, k):
    return not sums(a+b+z, k).isdisjoint(range(a, a+z+1))


def graph(n, edges):
    adj = [0]*n
    for i, j in edges:
        check(0 <= i < n and 0 <= j < n and i != j, "simple graph")
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return tuple(adj)


def bits(mask):
    while mask:
        one = mask & -mask
        yield one.bit_length()-1
        mask ^= one


def size(mask):
    return bin(mask).count("1")


def degree(g):
    return max((size(a) for a in g), default=0)


def triangle_free(g):
    return all(not (g[i] & g[j]) for i, row in enumerate(g) for j in bits(row))


def independent(g, mask):
    return all(not (g[i] & mask) for i in bits(mask))


def valid(g, lab, target):
    if lab is None or len(lab) != len(g) or sum(target) != len(g):
        return False
    if any(c < 0 or c >= len(target) for c in lab):
        return False
    if tuple(lab.count(c) for c in range(len(target))) != tuple(target):
        return False
    return all(lab[i] != lab[j] for i, row in enumerate(g) for j in bits(row))


def exact_partition(g, target):
    """Independent set exact cover, assigning the least remaining vertex first."""
    n = len(g)
    pool = [[] for i in range(n+1)]
    for mask in range(1, 1 << n):
        if size(mask) in target and independent(g, mask):
            pool[size(mask)].append(mask)

    @lru_cache(maxsize=None)
    def visit(left, lengths):
        if not left:
            return () if not lengths else None
        for length in sorted(set(lengths)):
            child = list(lengths)
            child.remove(length)
            for mask in pool[length]:
                if mask & (left & -left) and mask & left == mask:
                    ans = visit(left ^ mask, tuple(child))
                    if ans is not None:
                        return (mask,) + ans
        return None

    out = visit((1 << n)-1, tuple(sorted(v for v in target if v)))
    if out is None:
        return None
    lab = [-1]*n
    available = list(range(len(target)))
    for mask in out:
        c = next(i for i in available if target[i] == size(mask))
        available.remove(c)
        for v in bits(mask):
            lab[v] = c
    check(valid(g, lab, target), "exact cover witness")
    return lab


def all_triangle_free(n):
    """Inductively add the last vertex with an independent neighbourhood."""
    if n == 0:
        yield ()
        return
    for g in all_triangle_free(n-1):
        for mask in range(1 << (n-1)):
            if independent(g, mask):
                yield tuple(row | ((1 << (n-1)) if mask >> v & 1 else 0)
                            for v, row in enumerate(g)) + (mask,)


def swap_repair(g, target):
    lab = [c for c, amount in enumerate(target) for _ in range(amount)]
    for _ in range(1 + sum(map(size, g))//2):
        bad = next((v for v in range(len(g))
                    if any(lab[w] == lab[v] for w in bits(g[v]))), None)
        if bad is None:
            return lab
        y = next((v for v in range(len(g))
                  if all(lab[u] != lab[v] for u in bits(g[bad]))
                  and all(lab[u] != lab[bad] for u in bits(g[v]))), None)
        check(y is not None, "no exchange under promised bound")
        lab[bad], lab[y] = lab[y], lab[bad]
        counts["conflict_swaps"] += 1
    raise RuntimeError("swap bound exceeded")


def move_path(g, labels, target):
    """Reverse a shortest simple path. Absence of a path is only a local failure."""
    lab = list(labels)
    k = len(target)
    if not valid(g, lab, tuple(lab.count(i) for i in range(k))):
        return None
    while True:
        miss = {c for c in range(k) if lab.count(c) < target[c]}
        if not miss:
            return lab
        todo = [c for c in range(k) if lab.count(c) > target[c]]
        pred = {c: None for c in todo}
        finish = None
        for c in todo:
            if c in miss:
                finish = c
                break
            for v, old in enumerate(lab):
                if c != old:
                    continue
                blocked = {lab[w] for w in bits(g[v])}
                for j in range(k):
                    if j not in pred and j not in blocked:
                        pred[j] = (c, v)
                        todo.append(j)
        if finish is None:
            return None
        length = 0
        while pred[finish] is not None:
            old, v = pred[finish]
            lab[v] = finish
            finish = old
            length += 1
        counts["reverse_transfers"] += length
        if length > 1:
            counts["multi_leg_paths"] += 1
        check(valid(g, lab, tuple(lab.count(i) for i in range(k))), "reverse path conflict")


def slot_match(options, caps):
    slots = [i for i, cap in enumerate(caps) for _ in range(cap)]
    owner = [-1]*len(slots)

    def visit(v, seen):
        for j, c in enumerate(slots):
            if j in seen or c not in options[v]:
                continue
            seen.add(j)
            if owner[j] < 0 or visit(owner[j], seen):
                owner[j] = v
                return True
        return False

    for v in range(len(options)):
        if not visit(v, set()):
            return None
    lab = [-1]*len(options)
    for j, v in enumerate(owner):
        if v >= 0:
            lab[v] = slots[j]
    return lab


def safe_lists(g, proposed, forbidden):
    return tuple(tuple(c for c in row if not any(
        forbidden(v, c, w, d) for w in bits(g[v]) for d in proposed[w]))
                 for v, row in enumerate(proposed))


def grouped_solver(parts, edges, k):
    """Dynamic exact cover on twin multiplicities, with no cut formula."""
    sizes = tuple(sorted(quota(sum(parts), k), reverse=True))

    @lru_cache(maxsize=None)
    def vectors(left, need):
        found = []
        def fill(acc, rem):
            i = len(acc)
            if rem == 0:
                found.append(tuple(acc) + (0,)*(len(left)-i))
                return
            if i == len(left) or sum(left[i:]) < rem:
                return
            end = min(left[i], rem)
            if any(acc[j] and (min(i, j), max(i, j)) in edges for j in range(i)):
                end = 0
            for t in range(end, -1, -1):
                fill(acc+[t], rem-t)
        fill([], need)
        return tuple(found)

    @lru_cache(maxsize=None)
    def solve(left, pos):
        if pos == len(sizes) or not sizes[pos]:
            return sum(left) == 0
        for vec in vectors(left, sizes[pos]):
            if solve(tuple(t-u for t, u in zip(left, vec)), pos+1):
                return True
        return False
    return solve(tuple(parts), 0)


def blowup(parts, edges):
    owner = [i for i, t in enumerate(parts) for _ in range(t)]
    return graph(len(owner), ((i, j) for i, j in itertools.combinations(range(len(owner)), 2)
                              if (owner[i], owner[j]) in edges))


def obstruction_checks():
    cut = {(0, 1)}
    for d in range(2, 36):
        for z in range(7):
            n = 1 + d + z
            for k in range(1, n+2):
                expected = k >= 2 and n // k <= z + 1
                check(grouped_solver((1, d, z), cut, k) == expected, "star with isolates")
                counts["star_cases"] += 1
                if not z:
                    check(expected == (k >= (d+1)//2 + 1), "star threshold")
        feasible = [grouped_solver((d, d), cut, k) for k in range(1, 2*d+2)]
        if d % 2:
            check(not feasible[d-1] and all(feasible[d:]), "odd threshold")
    for k in range(2, 26):
        for t in range(1, 8):
            check(grouped_solver((k*t, k*t), cut, k) == (k % 2 == 0), "balanced cut")
            counts["balanced_cut_cases"] += 1
    for a in range(1, 10):
        for b in range(1, 10):
            for z in range(4):
                for k in range(1, a+b+z+2):
                    test = complete_test(a, b, z, k)
                    check(test == grouped_solver((a, b, z), cut, k), "cut sum test")
                    counts["complete_cut_cases"] += 1
    cycle = {(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)}
    for t in range(1, 16):
        for k in range(1, 5*t+2):
            expected = k >= 4 or (k == 3 and t <= 2)
            check(grouped_solver((t,)*5, cycle, k) == expected, "five-cycle")
            if t <= 2:
                witness = exact_partition(blowup((t,)*5, cycle), quota(5*t, k))
                check((witness is not None) == expected, "direct five-cycle")
            counts["five_cycle_cases"] += 1
    for n in range(1, 26):
        for k in range(1, 15):
            found = {0}
            for z in quota(n, k):
                found |= {x+z for x in found}
            cert(found == sums(n, k), "subfamily sums")
    for s in range(1, 20):
        k = 10*(s+1)
        for r in range(k//3, k-k//3+1):
            n = k*s+r
            cert(set(range((s+1)**2, n-(s+1)**2+1)).issubset(sums(n, k)),
                 "interior quota interval")
    negative("odd-star off-by-one", grouped_solver((1, 5), cut, 3))
    negative("singleton star isolate too few", grouped_solver((1, 10, 1), cut, 4))
    negative("regular odd palette", grouped_solver((15, 15), cut, 5))
    negative("five-cycle all t fail", not grouped_solver((2,)*5, cycle, 3))
    negative("five-cycle at first failure", grouped_solver((3,)*5, cycle, 3))
    negative("odd k alone implies failure", not grouped_solver((6, 6), cut, 5))
    negative("extra isolate always repairs", grouped_solver((4, 4, 1), cut, 3))


def independence_number(g):
    return max(size(m) for m in range(1 << len(g)) if independent(g, m))


def shifted_cut(a, shifts, wgraph):
    off = 2*a
    edges = [(i, j+a) for i in range(a) for j in range(a) if (j-i) % a not in shifts]
    edges.extend((i+off, j+off) for i, row in enumerate(wgraph) for j in bits(row) if i < j)
    return graph(off+len(wgraph), edges)


def sidon(a, shifts):
    diffs = [(s-t) % a for s in shifts for t in shifts if s != t]
    return len(set(shifts)) == len(shifts) and len(set(diffs)) == len(diffs) and 0 not in diffs


def larger_obstructions():
    best = F(0)
    for w in range(1, 9):
        examples = [graph(w, [])]
        if w >= 2:
            examples.append(graph(w, [(i, i+1) for i in range(0, w-1, 2)]))
        if w == 5:
            examples.append(graph(5, [(i, (i+1) % 5) for i in range(5)]))
        for wg in examples:
            check(triangle_free(wg), "exception graph")
            alpha = independence_number(wg)
            s, h = w+2, w-alpha
            for k in (5, 9, 17):
                a = (k-1)*s//2+1
                shifts = [1 << i for i in range(h)]
                if a <= 2**(h+1):
                    continue
                g = shifted_cut(a, shifts, wg)
                check(sidon(a, shifts) and degree(g) == a-h and triangle_free(g), "shifted cut")
                mask = ((1 << a)-1) << a
                missing = [mask & ~row for row in g[:a]]
                check(all(size(row) == h for row in missing), "deletion regularity")
                check(all(size(u & v) <= 1 for u, v in itertools.combinations(missing, 2)),
                      "four-cycle in missing graph")
                check(1 + h + alpha < s and 2*a+w == k*s and
                      not any(a <= j*s <= a+w for j in range(k+1)), "mixed quota gap")
                check(len(g)-2*degree(g) == 3*s-6-2*alpha, "excess identity")
                best = max(best, F(len(g), degree(g)))
                counts["shifted_families"] += 1
    # Direct exact-cover rejection of a positive excess example with missing edges.
    wg = graph(2, [(0, 1)])
    g = shifted_cut(5, [1], wg)
    check(triangle_free(g) and degree(g) == 4 and len(g) == 12, "small shifted witness")
    check(exact_partition(g, (4, 4, 4)) is None, "direct mixed obstruction")
    for h in range(1, 65):
        check(sidon(2**(h+1)+1, [1 << i for i in range(h)]), "ordered differences")
        counts["sidon_checks"] += 1
    negative("repeated missing difference", sidon(25, [1, 2, 3]))
    negative("cyclic wraparound", sidon(6, [1, 2, 4]))
    negative("drop exception edge", exact_partition(shifted_cut(5, [1], graph(2, [])),
                                                   (4, 4, 4)) is None)
    return str(best)



def finite_graph_checks():
    census = []
    high = {}
    for n in range(1, 7):
        total = 0
        for g in all_triangle_free(n):
            total += 1
            check(triangle_free(g), "independent-neighbour generation")
            d = degree(g)
            for k in range(1, n+1):
                target = quota(n, k)[::-1]
                witness = exact_partition(g, target)
                counts["exhaustive_graph_palette_pairs"] += 1
                if witness is None:
                    if d >= 2:
                        high[d, k] = max(high.get((d, k), 0), n)
                    counts["infeasible_pairs"] += 1
                if k >= 4*d:
                    check(valid(g, swap_repair(g, target), target), "guaranteed swap")
                if k >= 2 and d < k:
                    lab = []
                    for v in range(n):
                        blocked = {lab[u] for u in bits(g[v]) if u < v}
                        lab.append(next(t for t in range(k) if t not in blocked))
                    out = move_path(g, lab, target)
                    if out is not None:
                        check(valid(g, out, target) and witness is not None, "transfer match")
                        counts["balanced_by_paths"] += 1
                if k == n:
                    check(witness is not None, "distinct labels")
        census.append(total)
    check(census == [1, 2, 7, 41, 388, 5789], "labelled graph census")
    for n in range(12, 55, 3):
        for k in range(8, min(n, 13)):
            g = graph(n, [(i, (i+1) % n) for i in range(n)])
            target = quota(n, k)[::-1]
            check(valid(g, swap_repair(g, target), target), "cycle rebalancing")
    check(counts["conflict_swaps"] and counts["multi_leg_paths"], "moves exercised")
    # A path of length two and a genuine closed cut.
    ex = graph(6, [(0, 5), (1, 5), (2, 5)])
    check(valid(ex, move_path(ex, [0, 0, 0, 1, 1, 2], (2, 2, 2)), (2, 2, 2)),
          "intermediate class")
    cut = blowup((3, 3), {(0, 1)})
    negative("blocked cut admits directed path", move_path(cut, [0, 0, 0, 1, 2, 2], (2, 2, 2)) is not None)
    negative("proper but wrong quotas", valid(ex, [0, 0, 0, 1, 1, 2], (2, 2, 2)))
    negative("right quotas but conflict", valid(ex, [0, 1, 1, 2, 2, 0], (2, 2, 2)))
    negative("bad colour domain", valid(ex, [0, 1, 2, 1, 0, 3], (2, 2, 2)))
    negative("triangle as triangle free", triangle_free(graph(3, [(0, 1), (1, 2), (0, 2)])))
    return census, sorted([list(pair) + [value] for pair, value in high.items() if pair[1] >= 3])


def packing_test(g, a, b, target):
    """Small-pattern oracle. Use no pure side classes until the final sum test."""
    full = (1 << len(g))-1
    left_side = (1 << a)-1
    right_side = ((1 << b)-1) << a
    exc = full ^ left_side ^ right_side
    sizes = sorted(set(target))
    choices = []
    for s in sizes:
        choices.append(tuple(mask for mask in range(1, full+1)
                             if size(mask) == s and independent(g, mask) and
                             (mask & exc or (mask & left_side and mask & right_side))))

    @lru_cache(maxsize=None)
    def pack(free, amounts, extras):
        if not free & exc:
            possible = {0}
            for length, num in zip(sizes, amounts):
                possible = {x+y*length for x in possible for y in range(num+1)}
            if size(free & left_side) in possible:
                return True
        first = (free & exc) & -(free & exc)
        for i, s in enumerate(sizes):
            if amounts[i] == 0:
                continue
            for mask in choices[i]:
                if mask & free != mask or (first and not mask & first):
                    continue
                ext = list(extras)
                if not mask & exc:
                    ext[i] += 1
                    if ext[i] >= s:
                        continue
                child = list(amounts)
                child[i] -= 1
                if pack(free ^ mask, tuple(child), tuple(ext)):
                    return True
        return False

    return pack(full, tuple(target.count(s) for s in sizes), (0,)*len(sizes))


def packing_checks():
    for a, b, w in [(2, 3, 0), (2, 2, 1), (2, 2, 2), (3, 3, 0)]:
        n = a+b+w
        permitted = [(i, j) for i in range(n) for j in range(i+1, n)
                     if not (j < a or a <= i and j < a+b)]
        for choice in range(1 << len(permitted)):
            g = graph(n, [permitted[i] for i in bits(choice)])
            if not triangle_free(g):
                continue
            for k in range(2, min(n, 4)+1):
                target = quota(n, k)
                check(packing_test(g, a, b, target) == (exact_partition(g, target) is not None),
                      "small packing equivalence")
                counts["core_packing_comparisons"] += 1
    for s in range(2, 8):
        for vec in itertools.product(range(1, s), repeat=s):
            z = 0
            seen = {0}
            for i in vec:
                z = (z+i) % s
                if z in seen:
                    break
                seen.add(z)
            else:
                raise RuntimeError("no pure replacement")
            counts["residue_eliminations"] += 1


def switch_check():
    """Exact two-switch stress with fixed edges, two vertex labels on each side."""
    L = 3
    n = 4096
    # The initial residual graph is a union of repeated pairs and squares.
    edges = [(v, v) for v in range(n)]*2 + [(v, v ^ 2) for v in range(n)]
    fixed = {0, 1, 2, 3}
    rows = [Counter() for i in range(n)]
    cols = [Counter() for i in range(n)]
    def change(u, v, z):
        for row, x in ((rows[u], v), (cols[v], u)):
            row[x] += z
            if not row[x]:
                del row[x]
    for u, v in edges:
        change(u, v, 1)

    def bad(u, v, phase):
        if phase == 0:
            return rows[u][v] > 1
        return any(j != v and any(i != u and i in cols[v] for i in cols[j])
                   for j in rows[u])

    def close(u, v):
        if v in rows[u]:
            return True
        return any(v in rows[x] for y in rows[u] for x in cols[y])

    for phase in (0, 1):
        for idx in range(len(edges)):
            if idx in fixed:
                continue
            u, v = edges[idx]
            if not bad(u, v, phase):
                continue
            for step in range(1, n+1):
                j = (idx+step) % len(edges)
                x, y = edges[j]
                if j in fixed or u % 2 != x % 2 or v % 2 != y % 2:
                    continue
                if close(u, y) or close(x, v):
                    continue
                if any(t in rows[x] for t in rows[u]) or any(t in cols[y] for t in cols[v]):
                    continue
                change(u, v, -1)
                change(x, y, -1)
                change(u, y, 1)
                change(x, v, 1)
                edges[idx], edges[j] = (u, y), (x, v)
                counts["switches_phase_" + str(phase)] += 1
                break
            else:
                raise RuntimeError("no distant residual switch")
    check(all(edges[i] == (i, i) for i in fixed), "fixed edges preserved")
    for i, row in enumerate(rows + cols):
        check(len(row) == L and sum(row.values()) == L and all(z%2 == i%2 for z in row),
              "profiles after switches")
    check(all(not bad(v, w, 1) for v, w in edges), "residual four-cycle")
    check(n*L//2 - len(fixed) > 10*(L+1)**4, "pool bound")


def correspondence_checks():
    # One permutation per edge, reverse orientations by inverse permutations.
    g = graph(4, [(0, 1), (1, 2), (2, 3), (0, 3)])
    k = 3
    caps = (1, 2, 1)
    choices = tuple(itertools.combinations_with_replacement(range(k), 2))
    def conflict(i, c, j, d):
        return (c + (1 if i < j else -1)) % k == d
    for trial in itertools.product(choices, repeat=len(g)):
        safe = safe_lists(g, trial, conflict)
        for v, row in enumerate(safe):
            for c in row:
                check(all(not conflict(v, c, w, d) for w in bits(g[v]) for d in safe[w]),
                      "unsafe proposal retained")
        match = slot_match(safe, caps)
        oracle = any(tuple(lab.count(i) for i in range(k)) == caps
                     for lab in itertools.product(*safe))
        check((match is not None) == oracle, "slot oracle")
        if match is not None:
            check(all(not conflict(i, match[i], j, match[j])
                      for i, row in enumerate(g) for j in bits(row)), "DP completion")
            counts["dp_success"] += 1
        counts["dp_proposal_tests"] += 1
    check(counts["dp_success"] > 0, "DP successes")
    negative("inadequate slot cut", slot_match(((0,), (0,), (1, 2)), (1, 1, 1)) is not None)
    negative("unmarked cross-packet conflict",
             all(safe_lists(graph(2, [(0, 1)]), ((0,), (0,)), lambda i, a, j, b: a == b)))
    negative("DP permutation treated as equality",
             all(safe_lists(graph(2, [(0, 1)]), ((0,), (1,)), conflict)))
    # Independent sets in separate packets can force a monochromatic edge.
    check(slot_match(((0,), (0,)), (2,)) == [0, 0], "two isolated slots")
    negative("separate matching preserves edges", valid(graph(2, [(0, 1)]), [0, 0], (2,)))



def activation_checks():
    # Exhaustively verify item-wise union bounds, including duplicate loss sources
    # on triangles and the omission of an active root. Include a 4-cycle.
    choices = (-1, 0, 1)
    for g in (graph(3, [(0, 1), (0, 2), (1, 2)]),
              graph(4, [(0, 1), (1, 2), (2, 3), (0, 3)])):
        n = len(g)
        for shifted in (False, True):
            def image(i, j, c):
                return c ^ int(shifted and (i+j) % 2 == 1)
            items = []
            for i in range(n):
                items.append(((), (i,), -1))
                for c in (0, 1):
                    items.extend([(((i, c),), (), i), (((i, c),), (i,), -1)])
                    for j in bits(g[i]):
                        ab = ((i, c), (j, image(i, j, c)))
                        items.extend([(ab, (i, j), -1), (ab, (j,), i)])
                items.append((((i, 0), (i, 1)), (i,), -1))
            for trial in itertools.product(choices, repeat=n):
                active = {i for i in range(n) if trial[i] != -1}
                rejects = [sum(trial[j] == image(i, j, trial[i]) for j in bits(g[i]))
                           if i in active else 0 for i in range(n)]
                survived = {i for i in range(n) if i not in active or rejects[i]}
                for positions, wanted, root in items:
                    if root >= 0 and root not in survived:
                        continue
                    conflicts = {(j, image(i, j, c)) for i, c in positions for j in bits(g[i])}
                    actual = int(all(i in survived for i in wanted) and
                                 all(trial[j] != d for j, d in conflicts))
                    causes = len(active.intersection(wanted))
                    causes += sum(trial[j] == d for j, d in conflicts if j not in wanted and j != root)
                    upper = 1-causes+causes*(causes-1)//2+sum(rejects[i] for i in wanted)
                    check(actual <= upper, "item survival upper")
                    if root < 0 or len(positions) == 1:
                        check(actual >= 1-causes, "item survival lower")
                    counts["item_bounds"] += 1
            # Position losses of one ordered edge, under exact rational trials.
            theta = F(1, 8)
            probs = (1-theta, theta/3, 2*theta/3)
            total = F(0)
            energy = F(0)
            i, j, c = 0, 1, 0
            b = image(i, j, c)
            for states in itertools.product(range(3), repeat=n):
                trial = [r-1 for r in states]
                pr = F(1)
                for r in states:
                    pr *= probs[r]
                total += pr
                if any(trial[y] == image(v, y, name)
                       for v, name in ((i, c), (j, b)) for y in bits(g[v])):
                    continue
                energy += pr
            losses = [sum(probs[1+image(v, y, name)] for y in bits(g[v]))
                      for v, name in ((i, c), (j, b))]
            check(total == 1 and energy >= 1-sum(losses), "loss union")
            if triangle_free(g):
                check(energy*(1+losses[0])*(1+losses[1]) <= 1, "edge product drift")
            counts["exact_trial_spaces"] += 1
    negative("duplicates as independent causes", F(3, 4) <= F(3, 4)**2)
    # Conditioning on the post-erasure centre being blank couples the leaves.
    star = [(a == c, b == c) for a, b, c in itertools.product((0, 1), repeat=3)
            if a == c or b == c]
    joint = F(sum(u and v for u, v in star), len(star))
    first = F(sum(u for u, v in star), len(star))
    second = F(sum(v for u, v in star), len(star))
    check(joint == F(1, 3) and first == second == F(2, 3), "conditional star")
    negative("uncolouring preserves independence", joint == first*second)


def cut_checks():
    # Direct Hall and square-slack comparisons on named lists.
    universe = tuple(range(5))
    for lists in itertools.combinations_with_replacement(
            tuple(itertools.combinations(universe, 3)), 3):
        k = 3
        R = {i for i in universe if sum(i in row for row in lists) <= 1}
        for t in (1, 2):
            for names in itertools.combinations(universe, t):
                I = set(names)
                J = set(universe)-I
                M = sum(F(len(set(row) & J), k) for row in lists)
                g = F(t) if t == 1 else M
                pos = J-R
                neg = I & R
                check(len(pos) + len(neg) <= 4*M, "signed singleton count")
                check(sum(F(len(R & set(row)), k) for row in lists) <= 2*M,
                      "rare aggregate size")
                square = sum(F(len(I & set(row)), k)**2 for row in lists)
                check(square <= t - g/8, "two-choice slack")
                check(sum(max(0, 1-2*F(len(J & set(row)), k)) for row in lists)
                      <= square, "entry cap cut")
                counts["signed_cuts"] += 1
    # Centred matrix trace identity and cut estimates, on small rational matrices.
    for draws in itertools.product(range(4), repeat=3):
        z = [[sum(1 for item in draws if item == 2*i+j)-F(3, 4) for j in (0, 1)]
             for i in (0, 1)]
        gram = [[sum(z[i][a]*z[j][a] for a in (0, 1)) for j in (0, 1)] for i in (0, 1)]
        trace4 = 2*sum(q*q for row in gram for q in row)
        for combo in ((0,), (1,), (0, 1)):
            inside = sum(z[i][j] for i in combo for j in combo)
            check(inside**4 <= trace4*len(combo)**4, "trace cut domination")
        cert(trace4 <= 4 * 8**4 * F(9, 2)**2, "finite fourth trace moment")
        counts["empirical_matrices"] += 1


def main():
    audit = source_audit()
    small_polynomials()
    weight_certificates()
    extension_certificates()
    obstruction_checks()
    largest = larger_obstructions()
    census, failed = finite_graph_checks()
    packing_checks()
    switch_check()
    correspondence_checks()
    activation_checks()
    cut_checks()
    check(len(controls) == 28, "negative-control count")
    result = {
        "status": "PASS",
        "ast": audit,
        "counts": dict(counts),
        "labelled_triangle_free_by_order_1_to_6": census,
        "last_failure_in_census_d_k_n_for_k_at_least_3": failed,
        "largest_ratio_in_finite_shifted_sample_only": largest,
        "negative_control_count": len(controls),
        "negative_controls": controls,
        "scope": "exact parameter bounds and finite tests; general proofs are analytic"
    }
    print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=True))


if __name__ == "__main__":
    main()

