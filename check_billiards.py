"""Checks for 'Exponential complexity of a polygonal symplectic billiard and positive entropy in the stadium'.

Python 3 standard library only.

Part 1 (exact, Fractions): the hexagon H. The symplectic billiard map sends a pair (x, y) of boundary points to (y, z),
where z is the other boundary point of the line through x parallel to the tangent line at y. For a polygon the tangent
line at an interior point of an edge is that edge's line. Here z is found by intersecting the line with every edge,
independently of the closed formula used in the paper.

Part 2 (floating point, an illustration only): the stadium. For several periodic codes the fixed-point equations of the
construction are solved by iteration, and each collision of the resulting orbit is compared with the billiard map
computed directly from line-circle and line-segment intersections."""
from fractions import Fraction as F
from itertools import product

V = [(0, 3), (27, 2), (38, 10), (39, 22), (27, 38), (7, 33)]
V = [(F(a), F(b)) for a, b in V]
m = len(V)
E = [(V[(i + 1) % m][0] - V[i][0], V[(i + 1) % m][1] - V[i][1]) for i in range(m)]


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def pt(i, s):
    return (V[i][0] + s * E[i][0], V[i][1] + s * E[i][1])


def second_hit(i, s, j):
    """Line through pt(i,s) with direction E[j]: return (k, u) for its other boundary point."""
    x = pt(i, s)
    d = E[j]
    hits = []
    for k in range(m):
        den = det(d, E[k])
        if den == 0:
            continue
        # x + lam d = V[k] + u E[k]  ->  u = det(d, x - V[k]) / det(d, E[k])
        u = det(d, (x[0] - V[k][0], x[1] - V[k][1])) / den
        if 0 <= u <= 1:
            hits.append((k, u))
    others = [(k, u) for (k, u) in hits if k != i]
    # a vertex hit is reported by two edges; regularity requires u strictly inside (0, 1)
    return others


def run(word, s0, s1):
    """Follow the word from (s0 on edge w0, s1 on edge w1); return parameters and the minimum margin."""
    s = [s0, s1]
    margin = min(s0, 1 - s0, s1, 1 - s1)
    for r in range(len(word) - 2):
        i, j, k = word[r], word[r + 1], word[r + 2]
        hits = second_hit(i, s[r], j)
        assert len(hits) == 1, (word, r, hits)
        kk, u = hits[0]
        assert kk == k, ("wrong edge", word, r, kk, k)
        assert 0 < u < 1
        s.append(u)
        margin = min(margin, u, 1 - u)
    return s, margin


def main():
    # strict convexity: every vertex not on edge i lies strictly to the left of edge i
    mins = min(det(E[i], (V[j][0] - V[i][0], V[j][1] - V[i][1]))
               for i in range(m) for j in range(m) if j not in (i, (i + 1) % m))
    print("min det(e_i, v_j - v_i) over non-incident vertices:", mins)
    assert mins > 0
    # no two edges parallel (opposite sides of a hexagon with parallel sides give a local isometry)
    assert all(det(E[i], E[j]) != 0 for i in range(m) for j in range(m) if i != j)

    X = (F("0.910"), F("0.995"))
    Y = (F("0.800"), F("0.990"))
    words = {
        "A": ([int(c) for c in "0234503513503502"], (F("0.962"), F("0.992"))),
        "B": ([int(c) for c in "023450350234503513503502"], (F("0.926"), F("0.946"))),
    }
    G = {}
    for name, (w, J) in words.items():
        assert w[:2] == [0, 2] and w[-2:] == [0, 2] and (len(w) - 2) % 2 == 0
        assert all(det(E[w[r]], E[w[r + 1]]) > 0 for r in range(len(w) - 1))
        corners = {}
        mg = None
        for a, b in product(J, Y):
            s, margin = run(w, a, b)
            corners[(a, b)] = (s[-2], s[-1])
            mg = margin if mg is None else min(mg, margin)
        # final pair: s_l depends on s0 only, s_{l+1} on s1 only
        g = {a: corners[(a, Y[0])][0] for a in J}
        assert all(corners[(a, b)][0] == g[a] for a in J for b in Y)
        h = {b: corners[(J[0], b)][1] for b in Y}
        assert all(corners[(a, b)][1] == h[b] for a in J for b in Y)
        gi = (min(g.values()), max(g.values()))
        hi = (min(h.values()), max(h.values()))
        print(f"{name}: {len(w)} letters, {len(w) - 2} updates, min margin {mg} = {float(mg):.3e}")
        print(f"   g(J) = [{float(gi[0]):.6f}, {float(gi[1]):.6f}]  h(Y) = [{float(hi[0]):.6f}, {float(hi[1]):.6f}]")
        assert mg > 0
        assert X[0] < J[0] and J[1] < X[1], "J inside int X"
        assert gi[0] < X[0] and X[1] < gi[1], "X inside int g(J)"
        assert Y[0] < hi[0] and hi[1] < Y[1], "h(Y) inside int Y"
        G[name] = w
    a, b = G["A"], G["B"]
    first = next(r for r in range(min(len(a), len(b))) if a[r] != b[r])
    print("words first differ at index", first)
    assert first == 8
    for name, (w, J) in words.items():
        # g and h are affine with g'(s) h'(t) = 1 (the return preserves the area form ds dt)
        s_lo, _ = run(w, J[0], Y[0])
        s_hi, _ = run(w, J[1], Y[0])
        t_hi, _ = run(w, J[0], Y[1])
        gp = (s_hi[-2] - s_lo[-2]) / (J[1] - J[0])
        hp = (t_hi[-1] - s_lo[-1]) / (Y[1] - Y[0])
        print(f"{name}: g' = {gp}, h' = {hp}, product {gp * hp}")
        assert gp * hp == 1
    print("Hexagon checks passed.")


# ---------------------------------------------------------------- stadium
# Floating-point illustration: for periodic codes, solve the fixed-point equations of the stadium
# construction and confirm every collision with an independent computation of the billiard map.
import math

C = 10.0  # half-length of the straight sides; the caps are unit half-circles centred at (+-C, 0)


def cap_point(s, t):
    return (s * (C + math.cos(t)), s * math.sin(t))


def tangent_dir(P):
    # boundary tangent at a point of an open cap
    cx = C if P[0] > 0 else -C
    nx, ny = P[0] - cx, P[1]
    return (-ny, nx)


def other_hit(P, d):
    """All boundary points P + lam d with lam != 0 (line through P with direction d)."""
    out = []
    for cx, side in ((C, 1), (-C, -1)):
        # |P + lam d - (cx,0)|^2 = 1
        px, py = P[0] - cx, P[1]
        a = d[0] ** 2 + d[1] ** 2
        b = 2 * (px * d[0] + py * d[1])
        c = px * px + py * py - 1
        disc = b * b - 4 * a * c
        if disc < 0:
            continue
        for lam in ((-b - math.sqrt(disc)) / (2 * a), (-b + math.sqrt(disc)) / (2 * a)):
            X = (P[0] + lam * d[0], P[1] + lam * d[1])
            if side * X[0] >= C and abs(lam) > 1e-9:
                out.append(X)
    for yy in (1.0, -1.0):
        if abs(d[1]) > 1e-15:
            lam = (yy - P[1]) / d[1]
            X = (P[0] + lam * d[0], yy)
            if abs(X[0]) <= C and abs(lam) > 1e-9:
                out.append(X)
    return out


def stadium_orbit(code, iters=200):
    """code: tuple of run lengths (2 or 4), repeated periodically. Returns one period of collision points."""
    m = len(code)
    L = [0.0] * m
    H = [0.0] * m
    for _ in range(iters):
        a = [-math.pi / 2 + L[j] for j in range(m)]
        b = [math.pi / 2 - H[j] for j in range(m)]

        def t(j, k):
            jj = j % m
            l = code[jj]
            return (1 - k / l) * b[jj] + (k / l) * a[(jj + 1) % m]
        newL, newH = [], []
        for j in range(m):
            v = t(j - 1, code[(j - 1) % m] - 1)
            u = t(j, 1)
            newL.append(math.atan((math.sin(v) + math.cos(H[j])) / (2 * C + math.cos(v) + math.cos(b[j]))))
            newH.append(math.atan((math.cos(L[j]) - math.sin(u)) / (2 * C + math.cos(a[j]) + math.cos(u))))
        L, H = newL, newH
    a = [-math.pi / 2 + L[j] for j in range(m)]
    b = [math.pi / 2 - H[j] for j in range(m)]
    pts = []
    for j in range(m):
        l = code[j]
        pts.append(cap_point(1, a[j]))
        for k in range(0, l):
            tk = (1 - k / l) * b[j] + (k / l) * a[(j + 1) % m]
            pts.append(cap_point((-1) ** k, tk))
    return pts, min(L + H), max(L + H)


def stadium_checks():
    worst = 0.0
    for code in ((2,), (4,), (2, 4), (2, 2, 4), (4, 4, 2, 4, 2), (2, 4, 4, 2, 2, 2, 4)):
        pts, lo, hi = stadium_orbit(code)
        n = len(pts)
        assert n == sum(1 + l for l in code)
        assert math.atan(1 / 440) - 1e-12 <= lo and hi <= math.atan(0.1) + 1e-12
        for i in range(n):
            P, Q, R = pts[i], pts[(i + 1) % n], pts[(i + 2) % n]
            hits = [X for X in other_hit(P, tangent_dir(Q))]
            assert len(hits) == 1, (code, i, hits)
            err = math.hypot(hits[0][0] - R[0], hits[0][1] - R[1])
            worst = max(worst, err)
            assert abs(R[0]) > C  # every collision is on a cap
        print(f"code {code}: period {n}, deviations in [{lo:.6f}, {hi:.6f}], max error {worst:.2e}")
    assert worst < 1e-10
    print("Stadium checks passed.")


if __name__ == "__main__":
    main()
    stadium_checks()
    print("All checks passed.")
