"""Plaque + 2 fémurs anatomiques (MakerWorld 2354807, ZForm14) en relief de part et d'autre.
Fémur source = fémur gauche ; vue antérieure obtenue par rotation de 90° autour de y."""
import numpy as np, trimesh
from trimesh.intersections import slice_mesh_plane
OUT = "/Users/thomaslefevre/Documents/plateau-cadre-femur/femurs-mw/"
L_TARGET, ZMAX, PH, PT = 172.0, 22.0, 75.4, 10.4
import sys
SRC = sys.argv[1] if len(sys.argv) > 1 else "kubiv"
if SRC == "kubiv":   # scanner KubiV (MakerWorld 114916, CC BY-NC), 3 tronçons réassemblés, vue postérieure
    src = trimesh.load("/Users/thomaslefevre/Documents/plateau-cadre-femur/makerworld/kubiv_aligne.stl")
    src.apply_transform(trimesh.transformations.rotation_matrix(np.pi / 2, [0, 1, 0]))   # face postérieure vers +z
    src.apply_transform(trimesh.transformations.rotation_matrix(np.pi, [0, 0, 1]))       # tête en haut
else:                # ZForm14 (MakerWorld 2354807), vue antérieure
    src = trimesh.load("/Users/thomaslefevre/Documents/plateau-cadre-femur/makerworld/femur_mw_aligne.stl")
    src.apply_transform(trimesh.transformations.rotation_matrix(np.pi / 2, [0, 1, 0]))
s = L_TARGET / src.extents[1]; src.apply_scale(s)
src.apply_translation([0, -src.bounds[:, 1].mean(), -src.bounds[0, 2]])
print("échelle", round(s, 3), "épaisseur brute", round(src.extents[2], 1))
# relief : on garde l'avant, dos plat à z=0 (épaisseur max ZMAX)
cut = max(0.0, src.extents[2] - ZMAX)
src.apply_translation([0, 0, -cut])
src = slice_mesh_plane(src, [0, 0, 1], [0, 0, 0], cap=True)
print("dos coupé de", round(cut, 1), "mm, épaisseur", round(src.extents[2], 1), "étanche", src.is_watertight)

def place(m, side):
    """side=+1 : fémur à droite (gauche anatomique, tête vers -x). side=-1 : miroir."""
    m = m.copy()
    if side < 0:
        m.apply_scale([-1, 1, 1]); m.fix_normals()
    # axe de la diaphyse au milieu : x moyen des sommets entre y=-30 et y=30
    v = m.vertices; mid = v[np.abs(v[:, 1]) < 30]
    xs = (mid[:, 0].min() + mid[:, 0].max()) / 2
    m.apply_translation([side * (PH + 3.5) - xs, 0, 0])
    plaque = trimesh.creation.box(extents=(2 * PH, 2 * PH, PT * 2)); plaque.apply_translation([0, 0, 0])
    return trimesh.boolean.boolean_manifold([m, plaque], "difference")

# semelle cachée : silhouette de l'os rétrécie de 2 mm, extrudée de z=0 à mi-épaisseur
from trimesh.path.polygons import projected
# semelle qui épouse le dessous de l'os : pour chaque point de la silhouette (rétrécie de 1,5 mm),
# matière de z=0 jusqu'à la face arrière locale de l'os (+0,6 mm de recouvrement)
from skimage.measure import marching_cubes
from scipy.ndimage import binary_erosion
_r = 0.35; lo = src.bounds[0]; hi = src.bounds[1]
gx = np.arange(lo[0] - 2, hi[0] + 2, _r); gy = np.arange(lo[1] - 2, hi[1] + 2, _r)
GX, GY = np.meshgrid(gx, gy, indexing="ij")
orig = np.c_[GX.ravel(), GY.ravel(), np.full(GX.size, lo[2] - 5)]
loc, ri, _ = src.ray.intersects_location(orig, np.tile([0, 0, 1.0], (GX.size, 1)), multiple_hits=False)
back = np.full(GX.size, np.nan); back[ri] = loc[:, 2]; back = back.reshape(GX.shape)
inside = binary_erosion(np.isfinite(back), iterations=int(1.5 / _r))
gz = np.arange(-0.53, hi[2], _r)
top = np.where(inside, np.nan_to_num(back) + 0.6, -1)
F = gz[None, None, :] - top[:, :, None]          # < 0 : plein
F = np.maximum(F, -gz[None, None, :])
v, f, _, _ = marching_cubes(np.pad(F, 1, constant_values=5), 0, spacing=(_r,) * 3)
v += np.array([gx[0], gy[0], gz[0]]) - _r
sem = trimesh.Trimesh(v, f, process=True)
print("semelle étanche", sem.is_watertight)
src = trimesh.boolean.boolean_manifold([src, sem], "union")
sil = type("S", (), {"area": float(inside.sum() * _r * _r)})()
print("avec semelle : étanche", src.is_watertight, "contact dos", round(sil.area), "mm2")
R = place(src, +1); Lf = place(src, -1)
for n, m in (("femur_droit_plaque", R), ("femur_gauche_plaque", Lf)):
    parts = m.split(only_watertight=False)
    if len(parts) > 1:
        print(n, "fragments", [round(abs(p.volume), 1) for p in parts]); m = max(parts, key=lambda p: abs(p.volume))
    m.export(OUT + n + ".stl"); e = m.extents; b = m.bounds
    print(f"{n}: {e[0]:.1f} x {e[1]:.1f} x {e[2]:.1f} mm, x de {b[0][0]:.1f} à {b[1][0]:.1f}, vol {m.volume/1000:.1f} cm3, étanche {m.is_watertight}")
