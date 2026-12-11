"""Lettres murales « RADIO B » — police à rayures (dessin original), sans cadre.
Face avant = rayures ajourées (on voit le mur entre les rayures), imprimée face sur le plateau.
Au dos : nervures perpendiculaires qui relient les rayures + 2 patins pour adhésif Command."""
import numpy as np, trimesh, os, pickle
from shapely.geometry import LineString, box, Point
from shapely.ops import unary_union
import manifold3d as mf

H = 150.0                 # hauteur des lettres
N_SIDE, PITCH, RIDGE = 4, 4.0, 2.0     # 9 rayures de 2 mm, jours de 2 mm
HW = N_SIDE * PITCH + RIDGE / 2        # demi-largeur du trait = 17
FRONT, BACK = 6.0, 4.0                 # épaisseur des rayures / des nervures au dos
E = 30.0

def fillet(pts, r, n=48):
    """Polyligne avec coins arrondis (rayon r scalaire ou liste par coin intérieur)."""
    pts = [np.array(p, float) for p in pts]
    rs = r if isinstance(r, (list, tuple)) else [r] * (len(pts) - 2)
    out = [pts[0]]
    for i in range(1, len(pts) - 1):
        A, B, C = pts[i - 1], pts[i], pts[i + 1]; rr = rs[i - 1]
        u = (A - B) / np.linalg.norm(A - B); v = (C - B) / np.linalg.norm(C - B)
        th = np.arccos(np.clip(u @ v, -1, 1))
        if rr <= 0 or th > np.pi - 1e-6: out.append(B); continue
        t = rr / np.tan(th / 2)
        p1, p2 = B + u * t, B + v * t
        bis = (u + v) / np.linalg.norm(u + v); c = B + bis * rr / np.sin(th / 2)
        a1, a2 = np.arctan2(*(p1 - c)[::-1]), np.arctan2(*(p2 - c)[::-1])
        d = (a2 - a1 + np.pi) % (2 * np.pi) - np.pi
        for s in np.linspace(0, 1, n): out.append(c + rr * np.array([np.cos(a1 + d * s), np.sin(a1 + d * s)]))
    out.append(pts[-1])
    return LineString(out)

def letters():
    h, k = H, HW
    d = {}
    W = 120
    d["R"] = (W, [fillet([(k, -E), (k, h - k), (W - k, h - k), (W - k, 75), (k, 75)], [14, 29, 29]),
                  LineString([(58, 75), (W - k + 2, 0), (W - k + 2 + 25, -40)])])
    d["A"] = (W, [fillet([(k, -E), (k, h - k), (W - k, h - k), (W - k, -E)], [42.9, 42.9]),
                  LineString([(k, 62), (W - k, 62)])])
    W = 125
    d["D"] = (W, [fillet([(k, 75), (k, h - k), (W - k, h - k), (W - k, k), (k, k), (k, 75)], [14, 50, 50, 14])])
    d["I"] = (2 * k, [LineString([(k, -E), (k, h + E)])])
    W = 110
    d["O"] = (W, [fillet([(W / 2, h - k), (W - k, h - k), (W - k, k), (k, k), (k, h - k), (W / 2, h - k)], [38] * 4)])
    W = 120
    d["B"] = (W, [fillet([(k, 75), (k, h - k), (W - 26, h - k), (W - 26, 75), (k, 75)], [14, 29, 29]),
                  fillet([(k, 75), (k, k), (W - k, k), (W - k, 75), (k, 75)], [14, 29, 29])])
    return d

def ext(poly, z0, z1):
    ms = [trimesh.creation.extrude_polygon(g, z1 - z0) for g in getattr(poly, "geoms", [poly]) if g.area > 0.05]
    m = trimesh.util.concatenate(ms); m.apply_translation([0, 0, z0]); return m

def M(t): return mf.Manifold(mf.Mesh(np.asarray(t.vertices, np.float32), np.asarray(t.faces, np.uint32)))

def build(W, paths):
    clip = box(0, 0, W, H)
    s = unary_union(paths)
    B = lambda r: s.buffer(r, quad_segs=32, cap_style="flat", join_style="round")
    rings = [B(RIDGE / 2)] + [B(c + RIDGE / 2).difference(B(c - RIDGE / 2)) for c in np.arange(1, N_SIDE + 1) * PITCH]
    stripes = unary_union(rings).intersection(clip).buffer(0)
    sil = B(HW).intersection(clip)
    inset = sil.buffer(-0.4)   # nervures jusque sous la rayure extérieure (cachées derrière)
    # nervures perpendiculaires tous les ~32 mm le long de chaque trait
    ribs = []
    for p in paths:
        q = p.intersection(clip.buffer(-1))
        for g in getattr(q, "geoms", [q]):
            n = max(2, int(g.length // 24) + 1)
            for sd in np.linspace(6, g.length - 6, n):
                a, b = np.array(g.interpolate(sd - .5).coords[0]), np.array(g.interpolate(sd + .5).coords[0])
                t = (b - a) / np.linalg.norm(b - a); nn = np.array([-t[1], t[0]]); c = (a + b) / 2
                ribs.append(LineString([c - nn * HW, c + nn * HW]).buffer(2.5, cap_style="flat"))
    # 2 patins (adhésif) haut/bas sur le premier trait vertical rencontré
    pads = [Point(x, y).buffer(12) for x, y in PADS.get(CUR, [])]
    back = unary_union(ribs + pads).intersection(inset).buffer(0)
    m = M(ext(stripes, 0, FRONT)) + M(ext(back, FRONT - 0.01, FRONT + BACK))
    mm = m.to_mesh(); mesh = trimesh.Trimesh(mm.vert_properties[:, :3], mm.tri_verts)
    return mesh, stripes, back

PADS = {"R": [(HW, 30), (HW, 120)], "A": [(HW, 30), (103, 30)], "D": [(HW, 40), (HW, 110)],
        "I": [(HW, 30), (HW, 120)], "O": [(HW, 75), (110 - HW, 75)], "B": [(HW, 40), (HW, 110)]}

if __name__ == "__main__":
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    res = {}
    for ch, (W, paths) in letters().items():
        CUR = ch
        mesh, st, bk = build(W, paths)
        res[ch] = (W, st, bk)
        mesh.export(f"lettre_{ch}.stl")
        print(ch, np.round(mesh.extents, 1), f"{mesh.volume/1000:.1f} cm3")
    pickle.dump(res, open("geo.pkl", "wb"))
