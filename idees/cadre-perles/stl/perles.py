"""Cadre à perles (façon « moldura » festonnée) autour de la plaque 150 x 150 x 10 mm.
Une rangée de grosses perles qui mordent ~6 mm sur le bord de la plaque.
x horizontal, y vertical, z profondeur (0 = porte)."""
import sys, numpy as np, trimesh
from skimage.measure import marching_cubes
OUT = "/Users/thomaslefevre/Documents/plateau-cadre-femur/perles/"
P, T = 150.0, 10.0
PH, PT = P / 2 + 0.4, T + 0.4
RB = float(sys.argv[1]) if len(sys.argv) > 1 else 7.5     # rayon des perles
OFF = PH + 1.6                                             # axe du chapelet
RC = 9.0                                                   # rayon des coins du chapelet
ZB = 9.5                                                   # centre des perles (≈ face avant de la plaque)
RES = 0.25
E = OFF + RB + 2
xs = np.arange(-E, E, RES, dtype=np.float32); zs = np.arange(-1, ZB + RB + 1.5, RES, dtype=np.float32)
X, Y, Z = np.meshgrid(xs, xs, zs, indexing="ij")

# centres des perles, régulièrement espacés sur un carré arrondi
a = OFF - RC
seg = [("l", (-a, -OFF), (a, -OFF)), ("c", (a, -a), -90), ("l", (OFF, -a), (OFF, a)), ("c", (a, a), 0),
       ("l", (a, OFF), (-a, OFF)), ("c", (-a, a), 90), ("l", (-OFF, a), (-OFF, -a)), ("c", (-a, -a), 180)]
L = 8 * a + 2 * np.pi * RC
N = int(round(L / (2 * RB * 0.93)))
N -= N % 4                                                 # symétrie
pts = []
for i in range(N):
    s = (i + 0.5) * L / N - a                              # commence au milieu du côté bas
    s %= L
    for kind, p, q in seg:
        l = 2 * a if kind == "l" else np.pi * RC / 2
        if s <= l:
            if kind == "l":
                p, q = np.array(p), np.array(q); pts.append(p + (q - p) * s / l)
            else:
                th = np.radians(q) + s / RC; pts.append(np.array(p) + RC * np.array([np.cos(th), np.sin(th)]))
            break
        s -= l
pts = np.array(pts)

def smin(a, b, k):
    h = np.clip(0.5 + 0.5 * (b - a) / k, 0, 1); return b * (1 - h) + a * h - k * h * (1 - h)

F = np.full(X.shape, 50, np.float32)
for cx, cy in pts:
    d = np.sqrt((X - cx)**2 + (Y - cy)**2 + (Z - ZB)**2) - RB
    F = smin(F, d, 1.2)
# anneau d'appui caché derrière les perles (dos plat collé à la porte)
qx, qy = np.abs(X) - (OFF - RC), np.abs(Y) - (OFF - RC)
dpath = np.abs(np.sqrt(np.maximum(qx, 0)**2 + np.maximum(qy, 0)**2) + np.minimum(np.maximum(qx, qy), 0) - RC)
ring = np.maximum(dpath - RB * 0.6, Z - ZB)       # bande qui suit le chapelet, cachée sous les perles
F = smin(F, ring, 1.5)
# logement de la plaque + dos plat
F = np.maximum(F, -np.maximum(np.maximum(np.abs(X) - PH, np.abs(Y) - PH), Z - PT))
F = np.maximum(F, -Z)
occ = F < 0
idx = np.where(occ.any(2), occ.shape[2] - 1 - np.argmax(occ[:, :, ::-1], axis=2), -1)
np.save(OUT + "heightmap.npy", np.where(idx >= 0, zs[0] + idx * RES, np.nan).astype(np.float32))
v, f, _, _ = marching_cubes(np.pad(F, 1, constant_values=50), 0, spacing=(RES,) * 3)
v += np.array([xs[0], xs[0], zs[0]]) - RES
m = trimesh.Trimesh(v, f, process=True)
m = m.simplify_quadric_decimation(face_count=400000) if len(m.faces) > 400000 else m
m.export(OUT + "cadre_perles.stl")
e = m.extents
print(f"{N} perles Ø{2*RB:.0f} mm — {e[0]:.1f} x {e[1]:.1f} x {e[2]:.1f} mm, vol {m.volume/1000:.1f} cm3, "
      f"recouvrement plaque {PH - (OFF - RB):.1f} mm, étanche {m.is_watertight}")
