# the sick body, clear. Fever (0-46) goes down (46-70); plasma collects round the lungs and in the belly (50-150), hands and feet turn cold (90-140), the liver swells (110-160); recovery: the fluid goes back, the hands are warm (186-239)
_s=open(ROOT+'/films/64/scenes/body.py').read(); _a=_s.index("G=organ('gut')"); exec(_s[:_a].replace("1.25,(len","1.15,(len"))
exec(open(HERE+'/lib.py').read()); G=organ('gut'); Lg=organ('lungs'); D=np.load(ROOT+'/heart/heart_data.npz'); wv=lambda v:A_(v,float)/100.
for k in ('ll','rl','ru','lu','rm'): obj(wv(Lg[k][0])+OFF,Lg[k][1],F_('lng',(.86,.52,.48),rough=.5,bump=.2,coat=.15))
hv=wv(D['wall_v'].astype(float)+D['C0']); hc=hv.mean(0); HT=obj(hv-hc,D['wall_f'],F_('hrt',(.66,.09,.08),rough=.35,coat=.4)); HT.location=tuple(hc+OFF)
lv=wv(G['liv'][0]); lc=lv.max(0)*[0,1,1]+lv.min(0)*[1,0,0]; LV=obj(lv-lc,G['liv'][1],F_('liv',(.44,.12,.08),rough=.35,coat=.35)); LV.location=tuple(lc+OFF); obj(wv(G['sto'][0])+OFF,G['sto'][1],F_('sto',(.82,.50,.42),coat=.3)); obj(wv(G['spl'][0])+OFF,G['spl'][1],F_('spl',(.40,.10,.14),coat=.3))
bw=F_('bwl',(.86,.56,.48),bump=.2,nscale=5,coat=.4); P=[]
for k,z in enumerate(np.linspace(10.05,8.45,7)): w=.82-.10*abs(k-3); s=1 if k%2 else -1; P+=[(-s*w,-1.05,z),(-s*w*.35,-1.28,z+.06),(s*w*.35,-1.25,z-.05),(s*w,-1.05,z-.04)]
Q=sp(P,420); t=np.arange(420); inst(tubedr(Q+OFF,.135+.012*np.sin(t*.9),bw,14)); co=F_('col',(.80,.46,.40),bump=.3,coat=.35); C=sp([(-1.02,-.95,8.75),(-1.10,-.95,9.6),(-1.05,-1.0,10.35),(-.5,-1.45,10.42),(.3,-1.5,10.38),(1.02,-1.05,10.5),(1.12,-.92,9.6),(1.0,-.92,8.8),(.4,-.95,8.3)],260); inst(tubedr(C+OFF,.19+.035*np.sin(np.arange(260)*.7),co,14))
# plasma: water with a flat top that rises
fm=see('plsm',(.96,.70,.20),.50,rough=.08,coat=1.); fm2=see('plsm2',(.96,.70,.20),.40,rough=.08,coat=1.); PL=[]
for k in ('ll','rl','ru','lu','rm'):
    v=wv(Lg[k][0]); f=Lg[k][1]; n=normals(v,f); PL.append((obj(v+.075*n+OFF,f,fm),v+.075*n,11.2,1.75 if k[0]=='r' else 1.35))
v,f=sdfmesh(lambda P:smin(_ell(P,(0,-1.05,9.35),(1.36,.86,1.55)),_ell(P,(0,-1.05,10.3),(1.22,.78,.9)),.3),[-1.6,-2.1,7.6],[1.6,0,11.4],.06); PL.append((obj(v+OFF,f,fm2),v,8.0,2.35))
cold=np.clip(np.maximum(sm((ax-2.75)/.5),sm((1.6-V[:,2])/1.5)),0,1); AL.default_value=.30
world(col=(.22,.18,.20),k=.9,bg=(.020,.014,.022)); cyc.area('k',(-8,-14,10),(0,0,1),6,2400,(1,.95,.9)); cyc.area('r',(9,8,6),(0,0,1),5,2200,(.70,.80,1)); cyc.area('f',(8,-14,-4),(0,0,0),9,850,(.86,.91,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
def cutw(w,L):   # everything above the water line is laid onto the real cross section there, not onto the widest one
    zc=min(float(np.mean(L)),w[:,2].max()-.02); k=np.abs(w[:,2]-zc)<.07; up=w[:,2]>L
    if k.sum()<12 or not up.any(): w[:,2]=np.minimum(w[:,2],L); return w
    c=w[k][:,:2].mean(0); an=lambda q:np.arctan2(q[:,1]-c[1],q[:,0]-c[0]); R=lambda q:np.hypot(q[:,0]-c[0],q[:,1]-c[1]); b=np.linspace(-np.pi,np.pi,37); i=np.digitize(an(w[k]),b)-1; rk=R(w[k]); m=np.array([rk[i==j].max() if (i==j).any() else np.nan for j in range(36)]); g=np.isfinite(m); bc=(b[1:]+b[:-1])/2
    lim=np.interp(an(w[up]),bc[g],m[g],period=2*np.pi); f_=np.minimum(1,lim/(R(w[up])+1e-9)); w[up,:2]=c+(w[up,:2]-c)*f_[:,None]; w[:,2]=np.minimum(w[:,2],L); return w
def frame(f):
    fv=(.55+.45*math.sin(f*.12)**2)*ss(f,0,12)*(1-ss(f,46,70)); cd=ss(f,90,140)*(1-ss(f,190,225)); setc(H,paint(paint(base,warm*fv*.8,(.95,.30,.07)),cold*cd*.92,(.13,.30,.60))); H.data.update()
    u=ss(f,50,150)*(1-ss(f,186,234)); 
    for o,v,z0,h in PL: w=v.copy(); L=z0+h*u+.02*np.sin(v[:,0]*3+f*.15)*(u>0); w=cutw(w,L); setv(o,w+OFF); o.hide_render=u<.01
    per=20-6*cd; b=1+.05*max(0,math.sin(f*2*np.pi/per))**2; HT.scale=(b,)*3; s=1+.11*ss(f,110,160)*(1-ss(f,190,232)); LV.scale=(s,s,s)
    z=ss(f,24,64)*(1-ss(f,182,214)*.75); a=-.16+.32*f/239.; Dd=36*(1-z)+19.5*z; T=lerp((0,0,-.4),(0,0,2.75),z); kit.look(c_,(Dd*math.sin(a),-Dd*math.cos(a),T[2]+1.2),tuple(T))
