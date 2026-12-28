# whole person: warm core, cool skin and limbs (10-70); the nerves light up (96-120), then the five places to feel: elbow 124, wrist 138, knee 152, ankle 166, face 180; hold to 239
# units: 100 mm, BodyParts3D body coordinates (x>0 = patient's left, y<0 = front), centred by OFF
exec(open(HERE+'/lib.py').read()); OFF=A_([0,.9,-8.2]); r=R3(2)
def bodyfn(P):
    P=np.abs(P*[1,0,0])+P*[0,1,1]; S=smin
    d=_ell(P,(0,-1.02,12.35),(1.55,1.08,1.95)); d=S(d,_cap(P,(0,-.80,13.55),(1.70,-.80,13.35),.46,.46),.40); d=S(d,_ell(P,(0,-1.02,10.7),(1.36,.98,1.7)),.4); d=S(d,_ell(P,(0,-.90,9.05),(1.58,1.02,1.15)),.45); d=S(d,_ell(P,(.72,-1.85,12.75),(.72,.30,.55)),.35)
    d=S(d,_cap(P,(0,-.78,14.35),(0,-.82,13.5),.52,.60),.25); hd=_ell(P,(0,-.90,15.75),(.78,1.0,.92)); hd=S(hd,_ell(P,(0,-1.22,15.0),(.57,.68,.80)),.25); hd=S(hd,_cap(P,(0,-1.86,15.45),(0,-2.06,15.05),.07,.13),.10); hd=S(hd,_ell(P,(.80,-.88,15.2),(.08,.20,.32)),.06); hd=S(hd,_ell(P,(0,-1.86,14.72),(.24,.12,.10)),.08); d=S(d,hd,.16)
    d=S(d,_cap(P,(.84,-.86,8.6),(.80,-.85,4.7),.84,.52),.30); d=S(d,_cap(P,(.80,-.85,4.7),(.78,-.78,.55),.50,.27),.16); d=S(d,_ell(P,(.84,-.55,3.35),(.50,.52,1.05)),.25); d=S(d,_cap(P,(.80,-.60,.22),(1.0,-1.95,.08),.30,.20),.16); d=S(d,_cap(P,(.88,-1.6,.14),(.98,-2.2,.05),.28,.19),.12)
    a=_cap(P,(1.78,-.80,13.30),(2.48,-.80,10.45),.48,.33); a=S(a,_cap(P,(2.48,-.80,10.45),(3.02,-1.0,7.95),.36,.20),.12); a=S(a,_ell(P,(3.16,-1.05,7.25),(.36,.15,.52)),.12)
    for k,(x,l) in enumerate(((3.40,.66),(3.26,.74),(3.11,.68),(2.97,.54))): a=S(a,_cap(P,(x,-1.06,6.95),(x+.07-.02*k,-1.14,6.90-l),.088,.07),.03)
    a=S(a,_cap(P,(3.36,-1.08,7.5),(3.66,-1.22,6.98),.12,.085),.08); return S(d,a,.20)
V,F=sdfmesh(bodyfn,[-4.0,-2.6,-.4],[4.0,.6,17.],.055); N=normals(V,F); sk=vmat('bsk',rough=.42,bump=.18,ns=6,coat=.15,mott=.06); AL=sk.node_tree.nodes['Principled BSDF'].inputs['Alpha']; AL.default_value=.5
base=np.tile(SKD*1.25,(len(V),1))*(1+.06*nz(V,3,4))[:,None]; ax=np.abs(V[:,0])
core=1-sm((np.linalg.norm((V-A_([0,-1.0,11.6]))*A_([1.0,.5,.62]),axis=1)-1.0)/2.6); head=np.exp(-(np.linalg.norm(V-A_([0,-.8,15.7]),axis=1)/.95)**4)*.75; tip_=np.clip(np.maximum(sm((ax-2.2)/1.2),sm((4.6-V[:,2])/4.4)),0,1); tip_=np.maximum(tip_,np.maximum(np.exp(-(np.linalg.norm(V-A_([0,-2.0,15.1]),axis=1)/.28)**2),np.exp(-((ax-.82)**2+(V[:,1]+.88)**2+(V[:,2]-15.2)**2)/.10)))
warm=np.clip(np.maximum(core,head),0,1); therm=mix((.52,.16,.07),(.95,.38,.08),warm); therm=paint(therm,tip_*.95,(.10,.30,.62)); H=cmesh('body',V+OFF,F,base,sk)
G=organ('gut'); hv=glow('hrt',(.72,.03,.025),.35); lv=glow('lvr',(.42,.07,.03),.30)
o=lambda v,f,m:obj(v/100.+OFF,f,m); [o(*G[k],m) for k,m in (('liv',lv),('sto',F_('stm',(.66,.30,.24))))]; D=np.load(ROOT+'/heart/heart_data.npz'); HT=[]
HT.append(o(D['wall_v'].astype(float)+D['C0'],D['wall_f'],hv))
nv=glow('nrv',(.95,.72,.28),.9); hotn=glow('nrh',(1.,.55,.10),2.4); NV=[]
def ner(P,ra=.052,rb=.036):
    from scipy.interpolate import PchipInterpolator as PI
    P=A_(P); s=np.linspace(0,1,len(P)); Q=PI(s,P)(np.linspace(0,1,90))
    for g in (1,-1): NV.append(inst(tubedr(Q*[g,1,1]+OFF,np.linspace(ra,rb,90),nv,8)))
ner([(.30,-.55,13.9),(1.2,-.62,13.4),(1.80,-.70,12.8),(2.12,-.66,11.6),(2.22,-.56,10.45),(2.52,-.92,9.3),(2.86,-1.08,8.0),(2.98,-1.12,7.2),(3.0,-1.14,6.5)])
ner([(1.80,-.75,12.8),(2.18,-.95,11.5),(2.44,-1.06,10.4),(2.72,-1.12,9.2),(3.02,-1.14,7.95),(3.18,-1.16,7.3),(3.28,-1.16,6.5)]); ner([(3.10,-1.16,7.5),(3.36,-1.18,7.35),(3.62,-1.25,7.05)],.036,.028)
ner([(.15,-.30,10.2),(.55,-.30,9.2),(.85,-.40,8.0),(.85,-.45,5.4),(1.20,-.52,4.55),(1.29,-.72,4.18),(1.12,-1.10,3.5),(.96,-1.02,1.4),(.96,-1.22,.62),(1.0,-1.9,.30)])
ner([(.85,-.45,5.4),(.82,-.30,4.2),(.76,-.34,2.4),(.54,-.52,.85),(.52,-.66,.42),(.78,-1.4,.0),(.95,-2.0,-.05)])
for q in ([(.62,-1.62,15.95)],[(.60,-1.70,15.45),(.42,-1.86,15.42)],[(.55,-1.72,15.1),(.34,-1.90,15.05)],[(.50,-1.70,14.8),(.28,-1.90,14.72)],[(.48,-1.55,14.45)]): ner([(.70,-.95,14.95),(.72,-1.12,15.02)]+q,.036,.024)
SITE=[((2.22,-.56,10.45),(0,0,1),124),((3.02,-1.14,7.95),(0,0,1),138),((1.28,-.68,4.28),(0,0,1),152),((.53,-.56,.72),(0,0,1),166),((.71,-1.08,15.0),(0,0,1),180)]; bm=ball(hotn,3,(1,1,2.4)); SB=[(inst(bm,A_(p)*[g,1,1]+OFF),t,k) for k,(p,_,t) in enumerate(SITE) for g in (1,-1)]
world(col=(.22,.18,.20),k=.9,bg=(.020,.014,.022)); cyc.area('k',(-8,-14,10),(0,0,1),6,2600,(1,.95,.9)); cyc.area('r',(9,8,6),(0,0,1),5,2400,(.70,.80,1)); cyc.area('f',(8,-14,-4),(0,0,0),9,900,(.86,.91,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
def frame(f):
    w=ss(f,10,64); c=base*(1-w)+therm*w; setc(H,c); H.data.update(); AL.default_value=.97-.45*ss(f,8,60)-.17*ss(f,92,120); hb=1+.045*math.sin(f*2*np.pi/20.)**3
    for q in NV: q.hide_render=f<92
    P=nv.node_tree.nodes['Principled BSDF']; P.inputs['Emission Strength'].default_value=1.1*ss(f,92,120); P.inputs['Alpha'].default_value=ss(f,92,112)
    for q,t,k in SB: u=ss(f,t,t+12); s=.115*u*(1+.22*math.sin((f-t)*.35)*ss(f,t+10,t+20)); put(q,s=max(s,1e-4),hide=u<=0)
    a=.30*math.sin(2*np.pi*f/240.); kit.look(c_,(33.5*math.sin(a),-33.5*math.cos(a),1.2),(0,0,-1.35))
