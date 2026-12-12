import numpy as np, trimesh
from shapely.geometry import Polygon
from shapely import affinity
def sec(m, z):
    s = m.section([0, 0, 1], [0, 0, z]); p, _ = s.to_2D(to_3D=np.eye(4)) if False else (None, None)
    pl = s.to_planar(to_2D=np.eye(4))[0] if hasattr(s, 'to_planar') else s.to_2D(to_2D=np.eye(4))[0]
    polys = pl.polygons_full
    return max(polys, key=lambda g: g.area)
shaft = trimesh.load("kubiv_7.stl"); A = trimesh.load("kubiv_1.stl"); B = trimesh.load("kubiv_4.stl")
for m in (shaft, A, B): m.apply_translation([-m.bounds[0][0], -m.bounds[0][1], -m.bounds[0][2]])
H = shaft.extents[2]
s_bot = sec(shaft, 0.6); s_top = sec(shaft, H - 0.6)
cA = sec(A, 0.6); cB = sec(B, 0.6)
print("aires : tige bas", round(s_bot.area), "haut", round(s_top.area), "| A", round(cA.area), "B", round(cB.area))
def best(target, piece_sec):
    # pièce retournée (rotation 180° autour de x : y -> -y)
    ps = affinity.scale(piece_sec, 1, -1, origin=(0, 0))
    best = (0, None)
    for th in np.arange(0, 360, 1.0):
        q = affinity.rotate(ps, th, origin=(0, 0))
        q = affinity.translate(q, target.centroid.x - q.centroid.x, target.centroid.y - q.centroid.y)
        iou = q.intersection(target).area / q.union(target).area
        if iou > best[0]: best = (iou, th)
    return best
for name, tgt in (("bas", s_bot), ("haut", s_top)):
    for pn, ps in (("A", cA), ("B", cB)):
        print(name, pn, [round(v, 3) for v in best(tgt, ps)])

def best2(target, piece_sec, flip):
    ps = affinity.scale(piece_sec, 1, -1, origin=(0, 0)) if flip else piece_sec
    b = (0, None, None)
    for th in np.arange(0, 360, 0.5):
        q = affinity.rotate(ps, th, origin=(0, 0))
        d = (target.centroid.x - q.centroid.x, target.centroid.y - q.centroid.y)
        q = affinity.translate(q, *d)
        iou = q.intersection(target).area / q.union(target).area
        if iou > b[0]: b = (iou, th, d)
    return b
R = trimesh.transformations.rotation_matrix
iA = best2(s_bot, cA, True); iB = best2(s_top, cB, False)
print("A sous la tige", round(iA[0], 3), iA[1], " B sur la tige", round(iB[0], 3), iB[1])
a = A.copy(); a.apply_transform(R(np.pi, [1, 0, 0]))              # retourné : corps vers -z
a.apply_transform(R(np.radians(iA[1]), [0, 0, 1])); a.apply_translation([iA[2][0], iA[2][1], 0])
b = B.copy(); b.apply_transform(R(np.radians(iB[1]), [0, 0, 1])); b.apply_translation([iB[2][0], iB[2][1], H])
full = trimesh.boolean.boolean_manifold([a, shaft, b], "union")
print("assemblé", full.extents.round(1), "étanche", full.is_watertight, "faces", len(full.faces))
full.export("kubiv_assemble.stl")
