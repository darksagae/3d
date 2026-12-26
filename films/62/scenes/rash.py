# palm of the hand and sole of the foot, the spots of the second stage come (15-120). 0..160
exec(open(HERE+'/lib.py').read()); r=R3(11)
def cap(p,a,b,ra,rb): p=p-A_(a); d=A_(b)-A_(a); t=np.clip((p@d)/(d@d),0,1); return np.linalg.norm(p-t[:,None]*d,axis=1)-(ra+(rb-ra)*t)
def sm2(L,k): L=np.stack(L); return -k*np.log(np.exp(-L/k).sum(0))
def part(D,x0,z0,name,cr,tw,cx,cz,seed):
    NX,NZ=520,760; X=np.linspace(*cx,NX); Z=np.linspace(*cz,NZ); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); P=np.column_stack([Xg.ravel(),Zg.ravel()]); d,mx=D(P); de=np.clip(-d,0,None); H=mx*np.sqrt(np.clip(1-(1-np.clip(de/mx,0,1))**2,0,1)); cv=np.zeros(len(P)); 
    for pts,w,h in cr:
        pts=A_(pts,float); t=np.linspace(0,1,60); from scipy.interpolate import CubicSpline as CS; q=CS(np.linspace(0,1,len(pts)),pts)(t); dd=cKDTree(q).query(P)[0]; cv=np.maximum(cv,h*np.exp(-(dd/w)**2))
    n=nz(P,1.6,seed); n2=nz(P,14,seed+1); H=H-.07*cv+.005*n2+.03*n; g=grid(NX,NZ); g=g[(d<0)[g].all(1)][:,::-1]; base=mix((.60,.36,.26),(.86,.60,.47),np.clip(.62+.30*n+.25*(de/mx-.4),0,1))*(1+.04*n2)[:,None]; base=paint(base,np.clip(1-de/.13,0,1)*.75,(.34,.19,.13)); base=paint(base,cv*.75,(.42,.22,.16)); e=empty((x0,0,z0)); o=cmesh(name,np.column_stack([P[:,0],-H,P[:,1]]),g,base,vmat('hand',rough=.52,bump=.22,ns=13,coat=.12)); o.parent=e; e.rotation_euler=(0,tw,0)
    S=[]; q=R3(seed+5)
    for _ in range(4000):
        p=A_([q.uniform(*cx),q.uniform(*cz)]); w=q.uniform(.085,.165); i=int(np.argmin(np.abs(X-p[0])))*NZ+int(np.argmin(np.abs(Z-p[1])))
        if d[i]>-.13 or any(np.hypot(*(p-s[0]))<s[1]+w+.10 for s in S): continue
        S.append((p,w,q.uniform(0,1)))
        if len(S)>=30: break
    M=[]
    for p,w,t in S: dd=np.hypot(P[:,0]-p[0],P[:,1]-p[1])*(1+.12*nz(P,5,int(t*99))); M.append((np.clip((w-dd)/.035,0,1),np.clip(1-np.abs(dd-w)/.035,0,1),t))
    return e,o,base,P,H,M
fg=[((-.62,1.0),(-.86,2.62),.27,.20),((-.18,1.15),(-.22,3.05),.28,.205),((.27,1.10),(.40,2.86),.27,.20),((.66,.85),(.98,2.25),.24,.17)]
def hand(P): L=[cap(P,(-.38,.75),(.42,.70),.55,.52),cap(P,(-.35,-.35),(.30,-.30),.60,.54),cap(P,(0,-.9),(0,-3.6),.62,.60),cap(P,(-.55,-.45),(-1.52,.85),.44,.22)]+[cap(P,a,b,ra,rb) for a,b,ra,rb in fg]; w=np.stack(L); mx=np.interp(P[:,1],[-1,.2,1.1,1.8],[.42,.40,.30,.22]); return sm2(L,.075),mx
cr=[([(-.92,.62),(-.35,.42),(-.18,-.35),(-.28,-1.0)],.030,1.),([(-.95,.72),(-.2,.42),(.55,.05)],.028,.9),([(.86,.62),(.25,.62),(-.32,1.02)],.028,.9),([(-.45,-1.02),(0,-1.08),(.45,-1.02)],.025,.8)]
for a,b,ra,rb in fg:
    a,b=A_(a),A_(b); dv=(b-a)/np.linalg.norm(b-a); pe=A_([dv[1],-dv[0]])
    for t in (.10,.42,.70): c_=a+(b-a)*t; cr.append(([c_-pe*.27,c_+dv*.02,c_+pe*.27],.022,.8))
toe=[((-.56,2.42),.30),((-.13,2.62),.205),((.20,2.52),.195),((.51,2.34),.185),((.80,2.08),.175)]
def foot(P): L=[cap(P,(-.26,1.45),(.42,1.22),.66,.58),cap(P,(.20,1.0),(.16,-1.5),.62,.56),cap(P,(.04,-1.75),(.04,-2.05),.66,.64)]+[cap(P,(c[0]*.86,c[1]-.45),c,rr*.80,rr) for c,rr in toe]; return sm2(L,.07),np.interp(P[:,1],[-2.0,-.7,.5,1.3,2.1],[.48,.30,.30,.44,.22])
cf=[([(-.75,1.95),(0,2.10),(.85,1.72)],.035,.9),([(-.45,.75),(-.22,.1),(-.18,-.8)],.05,.35)]
HA=part(hand,-1.30,1.18,'pal',cr,.05,(-2.0,1.5),(-3.6,3.5),3); FT=part(foot,1.50,.62,'sol',cf,-.08,(-1.3,1.4),(-3.0,3.1),7)
view=std((.4,-13.0,1.0),(.05,0,.45),fs=6.)
def frame(f):
    k=2*np.pi*f/160
    for j,(e,o,base,P,H,M) in enumerate((HA,FT)):
        c=base.copy(); h=H.copy()
        for m,ri,t in M: g=ss(f,14+70*t,44+70*t); c=paint(c,m*g*.88,(.44,.13,.10)); c=paint(c,ri*g*.55,(.80,.62,.50)); h=h+.030*m*g
        setc(o,np.clip(c,0,1)); setv(o,np.column_stack([P[:,0],-h,P[:,1]])); e.rotation_euler=(0,(.05,-.08)[j],(.10 if j==0 else -.08)*math.sin(k))
