import numpy as np, trimesh
from scipy import ndimage as ndi
from skimage import measure
P=0.3
SRC='./src/'
PAD=(34,34,12,40)   # x, y, zlow, zhigh (voxels)
_w=np.load(SRC+'ws2.npy')
W=np.zeros((_w.shape[0]+2*PAD[0],_w.shape[1]+2*PAD[1],_w.shape[2]+PAD[2]+PAD[3]),np.uint8)
W[PAD[0]:-PAD[0],PAD[1]:-PAD[1],PAD[2]:-PAD[3]]=_w
O=np.array([88.2-PAD[0]*P,82.5-PAD[1]*P,125.1-PAD[2]*P])
SH=W.shape
def clean(m):
    lab,n=ndi.label(m); sz=np.bincount(lab.ravel()); sz[0]=0
    m=lab==sz.argmax(); m=ndi.binary_closing(m,iterations=2); m=ndi.binary_fill_holes(m)
    m=ndi.binary_opening(m,iterations=2)
    lab,n=ndi.label(m); sz=np.bincount(lab.ravel()); sz[0]=0
    return lab==sz.argmax()
L1=clean(W==1).astype(np.float32); L2=clean(W==2).astype(np.float32)
del _w
ix,iy,iz=np.ogrid[0:SH[0],0:SH[1],0:SH[2]]
X=(O[0]+ix*P).astype(np.float32); Y=(O[1]+iy*P).astype(np.float32); Z=(O[2]+iz*P).astype(np.float32)
XM=126.5      # midsagittal x (mm)
YPW=121.5     # posterior wall of bodies (y)
ANT=86.0
Z2B,Z2T=140.5,168.5   # L2 inferior / superior endplate (centre)
def body2(): return (L2>0.5)&(Y<YPW)&(np.abs(X-XM)<25)
def noise(seed,amp=0.8,scale=7.0,n=5):
    r=np.random.default_rng(seed); f=0
    for i in range(n):
        k=r.normal(size=3); k=k/np.linalg.norm(k)*(2*np.pi/scale)*r.uniform(.6,1.6); ph=r.uniform(0,6.28)
        f=f+np.sin(k[0]*X+k[1]*Y+k[2]*Z+ph)*(amp/np.sqrt(n))
    return f.astype(np.float32)
def rot(axis,deg):
    a=np.radians(deg); c,s=np.cos(a),np.sin(a)
    if axis=='x': return np.array([[1,0,0],[0,c,-s],[0,s,c]])
    if axis=='y': return np.array([[c,0,s],[0,1,0],[-s,0,c]])
    return np.array([[c,-s,0],[s,c,0],[0,0,1]])
def move(F,R=np.eye(3),t=(0,0,0),c=(0,0,0)):
    """new(p)=F(R^T (p-c-t)+c)  (world mm)"""
    R=np.asarray(R,float); t=np.asarray(t,float); c=np.asarray(c,float)
    Ri=R.T
    # index-space affine: q_idx = (Ri @ (O+P*i - c - t) + c - O)/P
    M=Ri
    off=(Ri@(O-c-t)+c-O)/P
    return ndi.affine_transform(F.astype(np.float32),M,offset=off,order=1,mode='constant',cval=0).astype(np.float32)
def warpz(F,dz):
    """new(p)=F(p - (0,0,dz(p)))  dz array broadcastable"""
    dz=np.broadcast_to(dz,SH).astype(np.float32)
    zi=(iz - dz/P).astype(np.float32)
    xi=np.broadcast_to(ix,SH).astype(np.float32); yi=np.broadcast_to(iy,SH).astype(np.float32)
    return ndi.map_coordinates(F,[xi,yi,zi],order=1,mode='constant',cval=0).astype(np.float32)
def warp(F,dx=0,dy=0,dz=0):
    xi=(np.broadcast_to(ix,SH)-np.broadcast_to(dx,SH)/P).astype(np.float32)
    yi=(np.broadcast_to(iy,SH)-np.broadcast_to(dy,SH)/P).astype(np.float32)
    zi=(np.broadcast_to(iz,SH)-np.broadcast_to(dz,SH)/P).astype(np.float32)
    return ndi.map_coordinates(F,[xi,yi,zi],order=1,mode='constant',cval=0).astype(np.float32)
def crack(F,s,width=0.9,region=None):
    """remove a gap where |s|<width/2 (within region)"""
    g=np.abs(s)<width/2
    if region is not None: g&=region
    F=F.copy(); F[g]=0; return F
def disc(Lo,Up,maxgap=10.0,inset=0.9,ymax=YPW+1):
    """fill between top of Lo and bottom of Up, per column, inside body footprint"""
    lo=Lo>0.5; up=Up>0.5
    zz=np.broadcast_to(iz,SH)
    body=(np.broadcast_to(Y,SH)<ymax)
    # top of lower: max z of lo within body columns, bottom of upper
    lo_b=lo&body; up_b=up&body
    has_lo=lo_b.any(2); has_up=up_b.any(2)
    ztop=np.where(lo_b,zz,-1).max(2)
    # lowest upper voxel above ztop
    zbot=np.where(up_b&(zz>ztop[:,:,None]),zz,10**6).min(2)
    ok=has_lo&has_up&(zbot<10**6)&((zbot-ztop)*P<maxgap)
    ok=ndi.binary_opening(ok,iterations=5)
    lab,n=ndi.label(ok); sz=np.bincount(lab.ravel()); sz[0]=0
    ok=np.isin(lab,np.where(sz>400)[0])
    ok=ndi.binary_erosion(ok,iterations=int(round(inset/P)))
    D=np.zeros(SH,bool)
    D|=ok[:,:,None]&(zz>=ztop[:,:,None]-1)&(zz<=zbot[:,:,None]+1)
    D=ndi.gaussian_filter(D.astype(np.float32),1.3)
    return np.clip((D-0.5)*1.6+0.5,0,1).astype(np.float32)
def to_mesh(F,name,sigma=0.7,taubin=8,target=450000):
    f=np.pad(ndi.gaussian_filter(F.astype(np.float32),sigma),2)
    v,fa,_,_=measure.marching_cubes(f,0.50137,spacing=(P,P,P))
    v=v+O-2*P
    t=trimesh.Trimesh(v,fa[:,::-1])
    t.update_faces(t.nondegenerate_faces()); t.remove_unreferenced_vertices(); t.merge_vertices()
    if t.volume<0: t.invert()
    print(' mc',t.bounds.round(1).tolist(),round(t.edges_unique_length.max(),2))
    trimesh.smoothing.filter_taubin(t,lamb=0.5,nu=-0.53,iterations=taubin)
    print(' tb',t.bounds.round(1).tolist(),round(t.edges_unique_length.max(),2))
    import manifold3d as mf
    M=mf.Manifold(mf.Mesh(vert_properties=t.vertices.astype(np.float32),tri_verts=t.faces.astype(np.uint32)))
    parts=sorted(M.decompose(),key=lambda q:-q.volume())
    print(' parts',[round(q.volume()) for q in parts[:5]])
    M=parts[0].simplify(0.03)
    mm=M.to_mesh(); t=trimesh.Trimesh(mm.vert_properties[:,:3],mm.tri_verts)
    print(' sp',t.bounds.round(1).tolist(),round(t.edges_unique_length.max(),2))
    cc=t.split(only_watertight=False)
    big=max(cc,key=lambda c:len(c.faces))
    print(name,'faces',len(t.faces),'comps',len(cc),[len(c.faces) for c in sorted(cc,key=lambda c:-len(c.faces))[:4]])
    t.export(name); return t

ZS=124.6   # socle top
def pedestal(L2f):
    b=(L2f>0.5)&(np.broadcast_to(Y,SH)<YPW)&(np.broadcast_to(Z,SH)<Z2B+3)
    fp=b.any(2)
    zz=np.broadcast_to(iz,SH)
    zlow=np.where(b,zz,10**6).min(2)
    fp=ndi.binary_fill_holes(ndi.binary_closing(fp,iterations=10))
    fp=ndi.binary_erosion(fp,iterations=8)
    fp=ndi.binary_opening(fp,iterations=4)
    bad=zlow>=10**6
    if bad.any():
        idx=ndi.distance_transform_edt(bad,return_distances=False,return_indices=True)
        zlow=zlow[idx[0],idx[1]]
    zs=int((ZS-O[2])/P)-2
    Pd=fp[:,:,None]&(zz>=zs)&(zz<=zlow[:,:,None]+2)
    Pd=ndi.gaussian_filter(Pd.astype(np.float32),1.5)
    return np.clip((Pd-0.5)*1.6+0.5,0,1)
def cutbelow(F):
    F=F.copy(); F[:,:,:int((ZS-O[2])/P)-1]=0; return F
def finish(L2f,L1m,name,D=None,maxgap=10.0):
    if D is None: D=disc(L2f,L1m,maxgap=maxgap)
    F=np.maximum.reduce([L2f,L1m,D,pedestal(L2f)])
    F=cutbelow(F)
    return to_mesh(F,name)
