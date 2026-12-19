#!/usr/bin/env python3
"""Exact maximum-flow solver for batches of directed networks.

Input: networks back to back until EOF.  Each network is a line "N M"
followed by M lines "u v c" (directed edge u -> v, integer capacity c).
The source is node 0, the sink is node N-1.  Output: one line per
network, the exact maximum flow value.

In grading the test is read from /input/<id>.in and answers written to
/output/<id>.out (MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR override the
directories); with no input file present it reads stdin and writes
stdout, so it is reusable as a plain filter.

Algorithm (exact in every branch; dispatch only picks the faster one):
  * flat-array push-relabel (LIFO active stack, gap heuristic, exact
    initial heights from a reverse BFS) as the default;
  * bidirectional Dinic when both the source fan-out and sink fan-in
    are large and capacities are not unit -- the level graph is built
    by alternating BFS layers from both ends (smaller frontier first)
    until the shortest augmenting-path length is pinned down, then a
    current-arc blocking-flow DFS runs on the admissible arcs
    (planted-cut / star shapes, where push-relabel spends its time
    returning excess);
  * parallel/antiparallel edges are aggregated into one residual pair
    first when the network is dense in edges per node (repeated-edge
    shapes), which shrinks the graph several-fold there.

Residual arcs come in signed pairs: arc ei^1 is the reverse of arc ei,
so no separate reverse-index array is kept.  Both solvers stop as soon
as the flow reaches min(source out-capacity, sink in-capacity), a
bound the answer often attains.  Edges that can never carry s-t flow
(capacity 0, self-loops, into the source, out of the sink) are dropped
while parsing.  Standard library only; capacities and answers are
exact Python integers.
"""

import os
import sys

sys.setrecursionlimit(10000)


def _push_relabel(n, g, to, cap, bound):
    s, t = 0, n - 1
    height = [n] * n; height[t] = 0; q = [t]
    for v in q:
        hv = height[v] + 1
        for ei in g[v]:
            w = to[ei]
            if cap[ei ^ 1] and height[w] == n:
                height[w] = hv; q.append(w)
    if height[s] == n: return 0
    height[s] = n
    excess = [0] * n; count = [0] * (2 * n + 2)
    for h in height: count[h] += 1
    active = []; inq = bytearray(n); ap = active.append
    for ei in g[s]:
        c = cap[ei]
        if c:
            w = to[ei]; excess[w] += c; cap[ei ^ 1] += c; cap[ei] = 0
            if w != t and not inq[w]: ap(w); inq[w] = 1
    if excess[t] >= bound: return excess[t]
    it = [0] * n; pop = active.pop
    while active:
        v = pop(); inq[v] = 0; gv = g[v]; ex = excess[v]
        while ex > 0:
            i = it[v]; hm1 = height[v] - 1; glen = len(gv)
            while i < glen:
                ei = gv[i]; w = to[ei]
                if cap[ei] and height[w] == hm1:
                    ce = cap[ei]; d = ex if ex < ce else ce
                    cap[ei] = ce - d; cap[ei ^ 1] += d; ex -= d; excess[w] += d
                    if w == t:
                        if excess[t] >= bound: return excess[t]
                    elif w != s and not inq[w]:
                        ap(w); inq[w] = 1
                    if ex == 0: break
                i += 1
            it[v] = i
            if ex > 0:
                old = height[v]; count[old] -= 1
                minh = 2 * n + 1
                for ei in gv:
                    if cap[ei]:
                        hw = height[to[ei]]
                        if hw < minh: minh = hw
                height[v] = minh + 1; count[minh + 1] += 1; it[v] = 0
                if count[old] == 0 and old < n:
                    for u in range(n):
                        if u != s and u != t and old < height[u] <= n:
                            count[height[u]] -= 1; height[u] = n + 1; count[n + 1] += 1
                            if excess[u] > 0 and not inq[u]:
                                ap(u); inq[u] = 1
        excess[v] = ex
    return excess[t]

def _dinic_bidir(n, g, to, cap, bound):
    s, t = 0, n - 1; flow = 0; INF = 1 << 62
    while flow < bound:
        ds = [-1] * n; dt = [-1] * n
        ds[s] = 0; dt[t] = 0
        fs = [s]; ft = [t]; depth_s = 0; depth_t = 0; L = -1
        while fs and ft:
            if L >= 0 and depth_s + depth_t >= L:
                break
            if len(fs) <= len(ft):
                depth_s += 1; nxt = []; nap = nxt.append
                for v in fs:
                    for ei in g[v]:
                        w = to[ei]
                        if cap[ei] and ds[w] < 0:
                            ds[w] = depth_s; nap(w)
                            if dt[w] >= 0:
                                cand = depth_s + dt[w]
                                if L < 0 or cand < L: L = cand
                fs = nxt
            else:
                depth_t += 1; nxt = []; nap = nxt.append
                for v in ft:
                    for ei in g[v]:
                        w = to[ei]
                        if cap[ei ^ 1] and dt[w] < 0:
                            dt[w] = depth_t; nap(w)
                            if ds[w] >= 0:
                                cand = ds[w] + depth_t
                                if L < 0 or cand < L: L = cand
                ft = nxt
        if L < 0:
            return flow
        ds[t] = L
        while fs and depth_s < L - 1:
            depth_s += 1; nxt = []; nap = nxt.append
            for v in fs:
                for ei in g[v]:
                    w = to[ei]
                    if cap[ei] and ds[w] < 0:
                        ds[w] = depth_s; nap(w)
            fs = nxt
        it = [0] * n; dead = bytearray(n)
        def dfs(v, f, g=g, to=to, cap=cap, ds=ds, dt=dt, it=it, dead=dead, t=t, L=L):
            if v == t: return f
            gv = g[v]; i = it[v]; pushed = 0; dv = ds[v]; glen = len(gv)
            while i < glen and pushed < f:
                ei = gv[i]; w = to[ei]; ce = cap[ei]
                if ce and not dead[w] and ds[w] == dv + 1 and (dt[w] < 0 or dv + 1 + dt[w] == L):
                    rem = f - pushed
                    d = dfs(w, rem if rem < ce else ce)
                    if d:
                        cap[ei] = ce - d; cap[ei ^ 1] += d; pushed += d
                        if cap[ei]: continue
                i += 1
            it[v] = i
            if not pushed: dead[v] = 1
            return pushed
        while flow < bound:
            d = dfs(s, INF)
            if not d: break
            flow += d
    return flow

def solve_bytes(data):
    """Solve every network in `data` (bytes); return answer lines (str)."""
    nums = list(map(int, data.split()))
    total = len(nums); p = 0; out = []; append = out.append
    while p < total:
        n = nums[p]; m = nums[p + 1]; p += 2; t = n - 1
        g = [[] for _ in range(n)]; to = []; cap = []
        sd = td = 0; maxc = 0; sout = 0; tin = 0
        tap = to.append; capap = cap.append
        if m >= 6 * n and 60 < n < 350:
            agg = {}; aget = agg.get
            end = p + 3 * m
            for u, v, c in zip(nums[p:end:3], nums[p+1:end:3], nums[p+2:end:3]):
                if c and u != v and v and u != t:
                    if u < v:
                        k = u * n + v; agg[k] = aget(k, 0) + (c << 42)
                    else:
                        k = v * n + u; agg[k] = aget(k, 0) + c
            p = end
            for k, packed in agg.items():
                u, v = divmod(k, n)
                cf = packed >> 42; cr = packed & ((1 << 42) - 1)
                i = len(to)
                g[u].append(i); tap(v); capap(cf)
                g[v].append(i + 1); tap(u); capap(cr)
                if u == 0 and cf:
                    sd += 1; sout += cf
                    if cf > maxc: maxc = cf
                if v == t and cf: td += 1; tin += cf
                if v == 0 and cr: sd += 1; sout += cr
                if u == t and cr: td += 1; tin += cr
        else:
            end = p + 3 * m
            for u, v, c in zip(nums[p:end:3], nums[p+1:end:3], nums[p+2:end:3]):
                if c and u != v and v and u != t:
                    i = len(to)
                    g[u].append(i); tap(v); capap(c)
                    g[v].append(i + 1); tap(u); capap(0)
                    if u == 0: sd += 1; sout += c
                    if v == t: td += 1; tin += c
                    if c > maxc: maxc = c
            p = end
        if sd == 0 or td == 0:
            append("0")
        else:
            bound = sout if sout < tin else tin
            if sd >= 100 and td >= 100 and maxc > 1:
                append(str(_dinic_bidir(n, g, to, cap, bound)))
            else:
                append(str(_push_relabel(n, g, to, cap, bound)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        for fn in sorted(os.listdir(in_dir)):
            if fn.endswith(".in"):
                name = fn
                break
    except OSError:
        pass
    if name is None:
        sys.stdout.write(solve_bytes(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    ans = solve_bytes(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(ans)


if __name__ == "__main__":
    main()
