# Bond joins at bare vertices: a molecule's bond strokes and join fills are filled as one outline, each fill exactly the
# open corner between the line ends (a mitre, or a bevel straight across both end corners), so where lines meet no edge
# is drawn twice (a darker run on the outline), split (a pale speck in the ink) or snapped apart (a notch at an upright
# corner), in PNG, SVG and PDF alike.
# 1. imipenem (PubChem CID 104838; the carbapenem template, its beta-lactam square upright), cubane, cyclobutanone and a
#    pinned bicycle with a 35 deg vertex and broken back crossings: at every bare vertex every line end's corners lie
#    inside other ink, every open corner (wider than 180 deg) is filled to its mitre point (or across its bevel), and no
#    corner of a join fill lies inside a line (nothing drawn twice)
# 2. pixels at 150, 300 and 1200 dpi: at the square's upright corner C6 the anti-aliased row over the top edge and the
#    column beside the left edge run on evenly round the corner; the ink is solid around every point where line ends meet
import math
import numpy as np
from matplotlib.path import Path
from PIL import Image
from rdkit import Chem
from bondline import *

def unit(v): return v / np.linalg.norm(v)
def perp(v): return np.array([-v[1], v[0]])
def ang(v): return math.degrees(math.atan2(v[1], v[0])) % 360

def joins(S, m, eps=0.02):
    """(vertices, line ends, end corners out of the outline, open corners, fill corners inside a line, meeting points)"""
    prims = S._build()[0]; st = S.st; sh = []; rects = []
    for k, pr in enumerate(prims):
        if pr[0] == "line" and len(pr[1]) == 2 and pr[5] == "butt":
            P = np.asarray(pr[1], float); n = perp(unit(P[1] - P[0])) * pr[2] / 2; rects.append((P, pr[2] / 2))
            sh.append((k, Path([P[0] + n, P[1] + n, P[1] - n, P[0] - n, P[0] + n], closed=True)))
        elif pr[0] == "poly": sh.append((k, Path(np.vstack([pr[1], pr[1][0]]), closed=True)))
    ink = lambda p, skip=-1: any(k != skip and q.contains_point(p) for k, q in sh)
    def inside(p, P, h):                                  # strictly inside line P (half width h)
        u = unit(P[1] - P[0]); t = (p - P[0]) @ u
        return 1e-6 < t < np.linalg.norm(P[1] - P[0]) - 1e-6 and abs((p - P[0]) @ perp(u)) < h - 1e-6
    nv = ne = out = gap = 0; meet = []
    deep = sum(inside(np.asarray(p), P, h) for j in S._joints(m) for p in j[1] for P, h in rects)
    for a in m.atoms:
        if a.drawn or a.hidden or len(m.nbrs(a)) < 2: continue
        V = S.P(a); ends = []
        for k, pr in enumerate(prims):
            if pr[0] == "line" and len(pr[1]) == 2 and pr[5] == "butt" and not pr[4]:
                P = np.asarray(pr[1], float)
                for e, f in ((P[0], P[1]), (P[1], P[0])):
                    if np.linalg.norm(e - V) < 0.25 * st.bond < np.linalg.norm(f - V): ends.append((k, e, unit(f - e), pr[2] / 2))
        ends += [(next(i for i, pr in enumerate(prims) if pr is b._prims[0]), V, unit(S.P(b.b) - V), st.wedge_tip / 2)
                 for b in m.bonds if b.style == "wedge" and b.a is a]
        groups = []
        for t in ends:
            g = next((g for g in groups if np.linalg.norm(g[0][1] - t[1]) < 0.6), None)
            if g is None: groups.append([t])
            else: g.append(t)
        for g in (g for g in groups if len(g) > 1):
            nv += 1; ne += len(g)
            for k, e, u, h in g:
                for s in (1, -1):
                    c = e + perp(u) * s * (h - eps)
                    out += not ink(c + u * eps, k) and not ink(c - u * eps, k)
            G = np.mean([t[1] for t in g], axis=0); L = sorted(g, key=lambda t: ang(t[2]))
            if max(np.linalg.norm(t[1] - G) for t in g) < 0.05: meet.append((G, min(t[3] for t in g)))
            for i in range(len(L)):
                (_, e2, u2, h2), (_, e1, u1, h1) = L[i], L[(i + 1) % len(L)]
                if not 181 < (ang(u1) - ang(u2)) % 360 < 359: continue
                A1, A2 = e1 - perp(u1) * h1, e2 + perp(u2) * h2
                s_, _ = np.linalg.solve(np.array([[u1[0], -u2[0]], [u1[1], -u2[1]]]), A2 - A1); X = A1 + u1 * s_
                if np.linalg.norm(X - G) >= 3 * max(h1, h2): X = (A1 + A2) / 2
                gap += not ink(X + unit(G - X) * eps)
    return nv, ne, out, gap, deep, meet

imi = "C[C@@H]([C@@H]1[C@H]2CC(=C(N2C1=O)C(=O)O)SCCN=CN)O"
pins = {6: (0, 0), 1: (0.78, 0.2), 0: (1.65, 0.69), 2: (0.46, -0.58), 3: (-0.5, -0.3), 4: (-1.48, -0.59), 5: (-0.94, 0.29),
        7: (0, -0.96), 10: (-0.54, -1.85), 11: (0.43, -1.54), 8: (-0.94, -1.22), 9: (0.89, -1.41)}
ms = [from_smiles(imi, abbrev=True), from_smiles("C12C3C4C1C5C2C3C45"), from_smiles("O=C1CCC1"),
      from_smiles("O=C1C2CCCC1C(C)(O)CC2", xy=pins)]
ms[3].find(ms[3][6], ms[3][7]).behind = True; ms[3].find(ms[3][7], ms[3][9]).behind = True   # (broken where they cross)
S = Scene(Style()); S.row(ms, gap=1.5); print(S.save("joins.png", dpi=300)); S.check()
meets = []
for name, m in zip(("imipenem", "cubane", "cyclobutanone", "pinned bicycle"), ms):
    nv, ne, out, gap, deep, meet = joins(S, m); meets += meet
    print(f"{name}: {nv} joined vertices, {ne} line ends | end corners out of the outline {out}, open corners {gap}, "
          f"fill corners inside a line {deep}")
h = Chem.MolFromSmiles(imi).GetSubstructMatch(Chem.MolFromSmarts("O=C1[#6][#6]N1"))
c6, c5 = ms[0][h[2]], ms[0][h[3]]
print("imipenem square upright, C6 top left:", abs(c6.xy[1] - c5.xy[1]) < 1e-6 and c6.xy[0] < c5.xy[0])
ev, specks = [], []
for dpi in (150, 300, 1200):
    S.save("joins_px.png", dpi=dpi); _, d, x0, y1 = S._last; k = d / 72; V = S.P(c6); hw = S.st.lw / 2
    im = Image.open("joins_px.png").convert("RGBA"); a = np.asarray(Image.alpha_composite(Image.new("RGBA", im.size, "white"), im).convert("L")).astype(int)
    r, c = int((y1 - V[1] - hw) * k), int((V[0] - hw - x0) * k)       # the pixel row over the top edge, column beside the left
    ev.append(int(max(np.ptp(a[r, c + 1: int((V[0] + 5 * hw - x0) * k)]), np.ptp(a[r + 1: int((y1 - V[1] + 5 * hw) * k), c]))))
    if dpi >= 300:                                                      # pixels wholly within 0.9 half-widths of a meeting point
        for G, hh in meets:
            cx, cy = (G[0] - x0) * k, (y1 - G[1]) * k; R = 0.9 * hh * k - 0.71
            win = [a[j, i] for j in range(int(cy - R) - 1, int(cy + R) + 2) for i in range(int(cx - R) - 1, int(cx + R) + 2)
                   if math.hypot(i + 0.5 - cx, j + 0.5 - cy) <= R]
            specks.append(int(max(win, default=0)))
print("C6 corner: spread of the edge row and column (levels) at 150/300/1200 dpi:", ev, "| even:", max(ev) <= 3)
print(f"meeting points {len(meets)}: palest ink pixel around them at 300 and 1200 dpi {max(specks)} | solid:", max(specks) <= 2)
