"""Lisse les 2 jonctions des tronçons du scanner KubiV (espacées de 171,6 x 0,425 = 73 mm)."""
import numpy as np, trimesh
from trimesh.smoothing import filter_taubin
m = trimesh.load('femur_droit_plaque.stl')
ang = m.face_adjacency_angles; e = m.face_adjacency_edges[ang > np.radians(35)]
ys = m.vertices[e].mean(1)[:, 1]; ys = ys[np.abs(ys) < 60]
h, b = np.histogram(ys, bins=np.arange(-60, 60.5, 0.5))
# couple de pics séparés de 73 ± 1,5 mm avec le plus d'arêtes vives
best = None
for i in range(len(h)):
    for j in range(i + 1, len(h)):
        if abs((b[j] - b[i]) - 73) < 1.5 and (best is None or h[i] + h[j] > best[0]): best = (h[i] + h[j], b[i] + 0.25, b[j] + 0.25)
print("jonctions en y =", round(best[1], 2), "et", round(best[2], 2), "(", best[0], "arêtes vives )")
sel = (np.abs(m.vertices[:, 1] - best[1]) < 1.6) | (np.abs(m.vertices[:, 1] - best[2]) < 1.6)
w = m.copy(); filter_taubin(w, iterations=12); m.vertices[sel] = w.vertices[sel]
m.export('femur_droit_plaque.stl')
L = m.copy(); L.apply_scale([-1, 1, 1]); L.fix_normals(); L.export('femur_gauche_plaque.stl')
print("étanche", m.is_watertight, L.is_watertight)
