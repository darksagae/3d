# spinal cord cut across, back side up. 0-50 signals from the feet enter through the back roots; 50-150 membranes inflame, the back columns lose their fibres, turn pale and sink; signals stop. 0..160
exec(open(HERE+'/lib.py').read()); r=R3(8); from scipy.interpolate import CubicSpline as CS; CZ=.55
A0,B0=2.45,1.95; NU,NA_=120,481; u=np.linspace(0,1,NU); a=np.linspace(0,2*np.pi,NA_); U,A=[q.ravel() for q in np.meshgrid(u,a,indexing='ij')]
def rim(A): b=1-.10*np.exp(-((A-np.pi/2)/.10)**2)-.30*np.exp(-((A-1.5*np.pi)/.075)**2); return A0*np.cos(A)*b,B0*np.sin(A)*b
RX,RZ=rim(A); x,z=U*RX,U*RZ; q=np.column_stack([x,z]); n=nz(q,1.5,3); fi=nz(q,26,4); ax_=np.abs(x)
def cap(p,a,b,ra,rb): p=p-A_(a); d=A_(b)-A_(a); t=np.clip((p@d)/(d@d),0,1); return np.linalg.norm(p-t[:,None]*d,axis=1)-(ra+(rb-ra)*t)
pp=np.column_stack([ax_,z]); gd=np.minimum(cap(pp,(.62,.05),(1.38,1.12),.24,.13),np.minimum(cap(pp,(.68,-.10),(1.02,-.62),.30,.46),cap(pp,(0,.0),(.7,.0),.12,.18)))+.02*n
wh=mix((.95,.86,.74),(.99,.94,.84),np.clip(.5+.5*n,0,1)); wh=paint(wh,(fi>.55)*.75,(.74,.52,.40)); wh=paint(wh,(fi>1.2)*.6,(.40,.24,.22)); gm=mix((.80,.56,.56),(.88,.66,.64),np.clip(.5+.5*n,0,1)); gm=paint(gm,(nz(q,13,8)>1.25),(.40,.18,.42)); c0=np.where((gd<0)[:,None],gm,wh); c0=paint(c0,np.abs(gd)<.025,(.90,.66,.62)); c0=paint(c0,np.hypot(x/.10,z/.07)<1,(.30,.08,.10)); c0=paint(c0,(ax_<.018)*(z>.10),(.78,.56,.48)); c0=paint(c0,U>.975,(.90,.62,.56))
pc=sm(np.clip((gd-.02)/.05,0,1))*(z>.10)*sm(np.clip((np.interp(z,[.1,.5,1.1,1.9],[.10,.62,1.05,1.0])-ax_)/.07,0,1)); sick=mix((.90,.84,.80),(.97,.94,.92),np.clip(.5+.8*fi,0,1)); sick=paint(sick,(fi>1.55)*.5,(.60,.44,.42))
CO=cmesh('cd',np.zeros((len(U),3)),grid(NU,NA_),c0,vmat('cdm',rough=.40,bump=.10,ns=8,coat=.35)); yb=np.linspace(0,5,14); Yb,Ab=[q_.ravel() for q_ in np.meshgrid(yb,a,indexing='ij')]; bx,bz=rim(Ab); BO=obj(np.zeros((len(Yb),3)),grid(14,NA_)[:,::-1],F_('cds',(.94,.80,.70),bump=.25,coat=.45))
pia=F_('pia',(.80,.12,.10),coat=.45); 
for s,x0,z0,w in ((0,0,-1.62,.10),(-1,-.55,1.86,.05),(1,.55,1.86,.05)): inst(tubedr(A_([[x0,-.03,z0-.04*(s==0)],[x0,.5,z0],[x0,3,z0]]),w,pia,12),(0,0,CZ))
dm=F_('dur',(.86,.76,.72),bump=.35,coat=.2); ad=np.linspace(0,2*np.pi,161); inst(tubedr(np.column_stack([3.42*np.cos(ad),0*ad+.25,2.92*np.sin(ad)]),.10,dm,10),(0,0,CZ)); V=np.array([[(3.42)*math.cos(t),y,2.92*math.sin(t)] for y in np.linspace(.25,5,10) for t in ad]); o=obj(V+[0,0,CZ],grid(10,161)[:,::-1],dm)
nm=F_('nrv',(.96,.86,.66),bump=.3,nscale=8,coat=.35); DR,VRT=[],[]
for s in (-1,1):
    pd=CS(np.linspace(0,1,5),A_([[1.30*s,-.02,1.50],[1.75*s,-.12,1.70],[2.25*s,-.16,1.35],[2.72*s,-.18,.62],[3.6*s,-.18,-.35]]))(np.linspace(0,1,60)); pv=CS(np.linspace(0,1,4),A_([[1.25*s,-.02,-1.42],[1.75*s,-.10,-1.42],[2.55*s,-.14,-.80],[3.6*s,-.16,-.55]]))(np.linspace(0,1,60)); rd=.15+.17*np.exp(-((np.linspace(0,1,60)-.70)/.12)**2); DR.append((pd,rd,inst(tubedr(pd,rd,nm,14).copy(),(0,0,CZ)))); VRT.append(inst(tubedr(pv,.14,nm,14),(0,0,CZ)))
D0=[A_([v.co[:] for v in o.data.vertices]) for *_,o in DR]; sl=glow('imp',(1.,.90,.45),3.2); sb=ball(sl,3,(.075,.075,.075)); PU=[(inst(sb),i%2,i/14.,r.uniform(-1,1,2)) for i in range(28)]
lc=[cellm(lymphocyte(.13,i,l=3)) for i in (6,7)]; pcx=[cellm(plasma(.145,i,l=3)) for i in (3,4)]; LY=[]
for i in range(60): t=r.uniform(.12,np.pi-.12) if i<44 else r.uniform(np.pi,2*np.pi); k=r.uniform(.25,.80); X1=A_([(A0+(3.42-A0)*k)*math.cos(t),(B0+(2.92-B0)*k)*math.sin(t)]); LY.append((copy((lc if i%3 else pcx)[i%2]),X1,46+r.uniform(0,70),r.uniform(0,6)))
view=std((.5,-13.0,1.9),(0,0,.45),fs=3.)
def frame(f):
    g=ss(f,48,146); c=c0*(1-pc*g)[:,None]+sick*(pc*g)[:,None]; setc(CO,np.clip(c,0,1)); k=1-.115*g*np.exp(-((A-np.pi/2)/.55)**2)*U**2; setv(CO,np.column_stack([x*k,.10*g*pc,z*k+CZ])); kb=1-.115*g*np.exp(-((Ab-np.pi/2)/.55)**2); setv(BO,np.column_stack([bx*kb,Yb+.004,bz*kb+CZ]))
    for (p,rd,o),V in zip(DR,D0): C=np.repeat(p,15,0); w=np.repeat(np.linspace(0,1,60),15)[:,None]; setv(o,C+(V-C)*(1-.52*g*(1-.45*w)))
    for o,s,u_,v in PU:
        k=(f/52.+u_)%1; b=f-52*k; p,_,_=DR[s]; sg=-1 if s==0 else 1; on=(u_*7.13)%1>ss(b,40,112)
        if k<.62: q=p[int((1-k/.62)*59)]+A_([0,-.20-.08*(rd[int((1-k/.62)*59)]>.2),0]); s_=ss(k,0,.06)
        else: w=(k-.62)/.38; e=A_([sg*(.22+.30*abs(v[0])),-.10,.75+.55*v[1]]); q=(p[0]+A_([0,-.20,0]))*(1-w)+e*w; s_=1-ss(w,.75,1)
        put(o,q+A_([0,0,CZ]),s=max(float(s_),1e-3),hide=not on)
    for e,p,t0,ph in LY: w=ss(f,t0,t0+26); put(e,(p[0]*(1+.12*(1-w)),-.10,p[1]*(1+.12*(1-w))+CZ),(0,ph+.1*math.sin(f*.06+ph),0),max(w,1e-3)); hide(e,w<=.01)
