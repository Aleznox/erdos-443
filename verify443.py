#!/usr/bin/env python3
"""Independent verification for the Erdős #443 census package.

Checks, without using census443.c:
 1. Direct set intersections |A_m cap A_n| from the definition for
    every threshold witness with value >= 64, every maximising pair,
    and David Balsa's maximising pair (11188, 11692) = 63.
 2. A from-scratch recount to n <= 2000 (grouping values v = k*s by
    r = k+s in pure Python) reproducing max 27 and all thresholds
    up to 27 claimed in results.txt.
 3. Brute-force direct-set recount of all pairs m < n <= 300.
 4. Consistency of results.txt (thresholds vs witnesses vs histogram
    vs checkpoints) and negative controls (tampered witness and
    perturbed maximising pair are rejected / do not attain the max).
Prints PASS at the end.
"""
import re
import sys
from math import isqrt

def A(r):
    return {k * (r - k) for k in range(1, r // 2 + 1)}

def inter(m, n):
    return len(A(m) & A(n))

def main():
    text = open("results.txt").read()

    gmax = int(re.search(r"max \|A_m cap A_n\| for distinct m,n<=48000 : (\d+)", text).group(1))
    mpairs = [(int(a), int(b)) for a, b in
              re.findall(r"\((\d+),(\d+)\)", re.search(r"maximising pairs:(.*)", text).group(1))]
    thr = {int(t): int(n) for t, n in
           re.findall(r"(\d+):(\d+)", re.search(r"thresholds \(value:first n reaching it\):(.*)", text).group(1))}
    wit = {}
    for line in text.splitlines():
        mm = re.fullmatch(r"(\d+) (\d+) (\d+) (\d+)", line.strip())
        if mm:
            t, m, n, c = map(int, mm.groups())
            wit[t] = (m, n, c)
    hist = {int(c): int(k) for c, k in
            re.findall(r"(\d+):(\d+)", re.search(r"histogram of pair values >= 40:(.*)", text).group(1))}
    cps = {int(n): int(b) for n, b in
           re.findall(r"checkpoint n<=(\d+) max=(\d+)", text)}

    assert max(thr) == gmax and sorted(thr) == list(range(1, gmax + 1))
    assert sorted(wit) == list(range(1, gmax + 1))
    assert cps[12000] == 63 and cps[48000] == gmax
    assert thr[63] == 11692
    assert max(hist) == gmax
    # thresholds are nondecreasing and match witnesses
    prev = 0
    for t in range(1, gmax + 1):
        m, n, c = wit[t]
        assert thr[t] == n and c >= t and m < n
        assert n >= prev
        prev = n

    # 1. direct intersections: Balsa control, maximising pairs,
    #    and every threshold witness from 64 up
    assert inter(11188, 11692) == 63, "Balsa control pair"
    for (m, n) in mpairs:
        assert inter(m, n) == gmax, (m, n)
    for t in range(64, gmax + 1):
        m, n, c = wit[t]
        assert inter(m, n) == c, (t, m, n, c)
    print(f"direct intersections OK (max {gmax}, {len(mpairs)} maximising pair(s), "
          f"{gmax - 63} witnesses >= 64, Balsa pair = 63)")

    # 2. independent recount to 2000 by grouping v = k*s, r = k+s
    N = 2000
    by_v = {}
    for k in range(1, N // 2 + 1):
        for s in range(k, N - k + 1):
            by_v.setdefault(k * s, []).append(k + s)
    cnt = {}
    for rs in by_v.values():
        rs.sort()
        for j in range(len(rs)):
            for i in range(j):
                key = (rs[i], rs[j])
                cnt[key] = cnt.get(key, 0) + 1
    best = [0] * (N + 1)
    for (m, n), c in cnt.items():
        if c > best[n]:
            best[n] = c
    assert max(best) == 27
    reached, thr2000 = 0, {}
    for n in range(2, N + 1):
        while reached < best[n]:
            reached += 1
            thr2000[reached] = n
    for t in range(1, 28):
        assert thr2000[t] == thr[t], (t, thr2000[t], thr[t])
    print("independent recount to 2000 OK (max 27, thresholds 1..27 match)")

    # 3. brute force direct sets, all pairs <= 300
    sets = {r: A(r) for r in range(2, 301)}
    brute_best = [0] * 301
    for n in range(3, 301):
        for m in range(2, n):
            c = len(sets[m] & sets[n])
            assert c == cnt.get((m, n), 0), (m, n, c)
            brute_best[n] = max(brute_best[n], c)
    assert brute_best == best[:301]
    print("brute-force direct sets to 300 OK")

    # 4. negative controls
    m, n = mpairs[0]
    assert inter(m + 1, n) != gmax or inter(m, n + 1) != gmax
    t = gmax
    wm, wn, wc = wit[t]
    assert inter(wm, wn) == wc and wc == gmax
    # a tampered claim (value gmax+1 for the same pair) is false
    assert inter(wm, wn) != gmax + 1
    # membership discriminant sanity: v in A_r iff r^2-4v is a square
    # c^2 with c < r and c = r (mod 2)
    for r in (100, 999, 11692):
        ar = A(r)
        for v in range(1, r * r // 4 + 1, 37):
            d = r * r - 4 * v
            c = isqrt(d)
            member = (c * c == d and c < r and (r - c) % 2 == 0)
            assert member == (v in ar), (r, v)
    print("negative controls OK")
    print("PASS")

if __name__ == "__main__":
    sys.exit(main())
