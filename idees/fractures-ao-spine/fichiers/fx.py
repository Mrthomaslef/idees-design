import sys; sys.path.insert(0,".")
from lib import *
B=body2(); Bf=B.astype(np.float32)
L2body=L2*Bf; L2post=L2*(1-Bf)
def wedge(F,ant,post,zbase=Z2B):
    fy=np.clip((YPW-Y)/(YPW-ANT),0,1)
    loss=post+(ant-post)*fy
    tz=np.clip((Z-zbase)/(Z2T-zbase),0,1.2)
    return warpz(F,-(loss*tz))
def frag_mask(F,cond): return F*cond.astype(np.float32)

def A0():
    # fracture de l'apophyse transverse gauche
    s=(X-(XM+27))+noise(11,0.7,5)
    reg=(L2>0.5)&(Y>112)&(Y<150)&(Z>140)&(Z<167)
    F=crack(L2,s,0.9,reg&(Z>143.5))
    tp=frag_mask(F,(s>0)&reg)
    rest=F-tp
    tpm=move(tp,rot('y',7),(0,0,-0.6),(XM+27,124,144))
    L2f=np.maximum(rest,tpm)
    # petite fracture de la pointe de l'épineuse
    s2=(Z-(134+ (Y-150)*0.5))+noise(12,0.5,4)
    reg2=(L2f>0.5)&(Y>146)&(np.abs(X-XM)<10)
    L2f=crack(L2f,s2,0.8,reg2&(X>XM-3))
    return finish(L2f,L1,'A0.stl')
def A1():
    body=wedge(L2body,12.0,0.3)
    r2=((X-XM)**2+(Y-104)**2); body=warpz(body,-1.4*np.exp(-r2/110.0)*(Z>152))
    s=(Z-(Z2B+12.5+(Y-ANT)*0.15))+noise(3,0.6,6)
    body=crack(body,s,0.8,(Y<ANT+6)&(np.abs(X-XM)<24))
    L2f=np.maximum(body,L2post)
    ang=np.degrees(np.arctan(10.0/(YPW-ANT)))*0.85
    L1m=move(L1,rot('x',ang),(0,0,-0.3),(XM,YPW,Z2T))
    return finish(L2f,L1m,'A1.stl')
def A2():
    s=(Y-(102+(Z-155)*0.12))+noise(21,0.9,6)
    reg=(Y<YPW-2)&(np.abs(X-XM)<26)
    body=crack(L2body,s,1.0,reg)
    ant=frag_mask(body,(s<0)&reg); post=body-ant
    antm=move(ant,np.eye(3),(0,-2.6,-0.5))
    # endplate notches at the gap
    L2f=np.maximum.reduce([antm,post,L2post])
    gap=np.exp(-((Y-101)**2)/6.0)
    L2f=warpz(L2f,-1.6*gap*np.clip((Z-162)/6,0,1)*(np.abs(X-XM)<20))
    L2f=warp(L2f,dz=1.2*gap*np.clip((147-Z)/6,0,1)*(np.abs(X-XM)<20))
    L1m=move(L1,np.eye(3),(0,0,-0.8))
    return finish(L2f,L1m,'A2.stl')
def A3():
    body=wedge(L2body,6.0,4.0,zbase=152)
    zt=Z2T-4.5
    # sagittal split from top down to mid-body
    s1=(X-(XM+2))+noise(31,0.8,5)
    body=crack(body,s1,0.9,(Z>151)&(Y<YPW+1))
    # coronal split
    s2=(Y-(107))+noise(32,0.8,5)
    body=crack(body,s2,0.9,(Z>150)&(np.abs(X-XM)<25))
    # oblique line limiting the fracture zone (incomplete: inferior endplate intact)
    s3=(Z-(151.5+(Y-YPW)*0.10))+noise(33,0.6,6)
    body=crack(body,s3,0.8,(Y>96)&(np.abs(X-XM)<24))
    # retropulsed postero-superior fragment
    rp=frag_mask(body,(s2>0)&(s3>0)&(np.abs(X-XM)<15))
    rest=body-rp
    rpm=move(rp,rot('x',-14),(0,2.4,0),(XM,YPW-1,151.5))
    r2=((X-XM)**2+(Y-100)**2); rest=warpz(rest,-1.5*np.exp(-r2/90.0)*(Z>156))
    L2f=np.maximum.reduce([rest,rpm,L2post])
    L1m=move(L1,rot('x',4),(0,0,-4.6),(XM,YPW,Z2T))
    return finish(L2f,L1m,'A3.stl')
def A4():
    body=wedge(L2body,10.0,7.0)
    # interpedicular widening / lateral splay
    sx=0.07*(X-XM)*np.clip((Y-80)/40,0.4,1.0)
    body=warp(body,dx=sx*(np.abs(X-XM)<30))
    L2p=warp(L2post,dx=np.clip(X-XM,-1,1)*1.3*(Y<138)*(Y>118))
    s1=(X-(XM+1.5))+noise(41,0.8,5); s2=(Y-106)+noise(42,0.8,5)
    body=crack(body,s1,0.9,(Y<YPW+1)); body=crack(body,s2,0.9,(np.abs(X-XM)<26))
    s3=(np.abs(X-XM)-14)+noise(43,0.6,4)
    body=crack(body,s3,0.8,(s2>0)&(Y<YPW+2))
    rp=frag_mask(body,(s2>0)&(s3<0)); rest=body-rp
    rpm=move(rp,rot('x',-7),(0,3.6,0),(XM,YPW,Z2B+3))
    an=frag_mask(rest,s2<0); rest2=rest-an
    anm=move(an,np.eye(3),(0,-1.3,0))
    # comminution lines on anterior cortex
    s4=(Z-(152+(X-XM)*0.25))+noise(44,0.8,5)
    anm=crack(anm,s4,0.8,(Y<ANT+5))
    # vertical lamina fracture (greenstick)
    s5=(X-XM)+noise(45,0.4,4)
    L2p=crack(L2p,s5,0.8,(Y>128)&(Y<142)&(Z>148))
    L2f=np.maximum.reduce([rest2,rpm,anm,L2p])
    L1m=move(L1,rot('x',3),(0,0,-8.2),(XM,YPW,Z2T))
    return finish(L2f,L1m,'A4.stl')
def B1():
    f=np.where(Y<YPW,157.0,157.0-(Y-YPW)*0.45)
    lat=np.clip((np.abs(X-XM)-17)/4,0,1)          # sous les apophyses transverses
    f=f*(1-lat)+145.5*lat
    s=(Z-f)+noise(51,0.6,6)
    G=crack(L2,s,0.9,(Y>ANT+5))
    up=frag_mask(G,s>0); lo=G-up
    lo=ndi.binary_opening(lo>0.5,iterations=3).astype(np.float32); up=ndi.binary_opening(up>0.5,iterations=3).astype(np.float32)
    D=disc(L2,L1)
    hinge=(XM,ANT+2,155)
    R=rot('x',13)
    upm=move(np.maximum(up,D),R,(0,0,0),hinge); L1m=move(L1,R,(0,0,0),hinge)
    return finish(lo,np.maximum(upm,L1m),'B1.stl',D=np.zeros_like(lo))
def B2():
    body=wedge(L2body,8.0,1.5)
    s=(Z-(Z2B+14+(Y-ANT)*0.1))+noise(61,0.6,6)
    body=crack(body,s,0.8,(Y<ANT+6)&(np.abs(X-XM)<24))
    L2f=np.maximum(body,L2post)
    hinge=(XM,ANT+1,175.0)
    L1m=move(L1,rot('x',20),(0,0,-(175.0-164.0)),hinge)
    return finish(L2f,L1m,'B2.stl',maxgap=7.0)
def B3():
    hinge=(XM,YPW,170.6)
    L1r=move(L1,rot('x',-12),(0,0,-0.2),hinge)
    # arrachement du coin antéro-supérieur de L2 (trait partiel)
    s=(Z-(164.5-(Y-ANT)*0.55))+noise(81,0.4,4)
    L2f=crack(L2,s,0.8,(Y<ANT+9)&(np.abs(X-XM)<18)&(Z>160))
    return finish(L2f,L1r,'B3.stl',maxgap=5.0)
def C():
    body=wedge(L2body,4.0,2.5,zbase=150)
    s1=(Y-(103+(X-XM)*0.2))+noise(71,0.8,6)
    body=crack(body,s1,0.9,(Z>150)&(np.abs(X-XM)<26))
    s2=(Z-150.5)+noise(72,0.6,6); body=crack(body,s2,0.8,(Y>90)&(np.abs(X-XM)<24))
    L1m=move(L1,rot('z',7),(3.5,-9.0,-2.6),(XM,104,Z2T))
    L2f=np.maximum(body,L2post)
    # facet fracture: remove L2 bone where the translated L1 sits
    hit=ndi.binary_dilation(L1m>0.5,iterations=3)&(np.broadcast_to(Y,SH)>YPW)
    L2f=L2f*(~hit)
    return finish(L2f,L1m,'C.stl',maxgap=7.0)
for n in sys.argv[1:]: globals()[n]()
