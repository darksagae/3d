# the boy's body, clear. The virus light leaves the bite on the leg and climbs the nerve (24-104) into the spinal cord (104-136), lights the brain (134-172), then runs out to the salivary glands and saliva (176-226)
_s=open(ROOT+'/films/64/scenes/body.py').read(); _a=_s.index("G=organ('gut')"); _b=_s.index("SITE=["); exec(_s[:_a].replace("exec(open(HERE+'/lib.py').read())","exec(open(HERE+'/lib.py').read())").replace("1.25,(len","1.15,(len")); 
from scipy.interpolate import PchipInterpolator as PI
nv=glow('nrv',(.80,.62,.30),.22); NV=[]
def path(P,n=120): P=A_(P); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; return PI(d/d[-1],P)(np.linspace(0,1,n))
def ner(P,ra=.045,rb=.03,both=True):
    Q=path(P)
    for g in ((1,-1) if both else (1,)): NV.append(inst(tubedr(Q*[g,1,1]+OFF,np.linspace(ra,rb,len(Q)),nv,8)))
    return Q
B=organ('brain'); br_m=None; BO=[]
for k in B:
    if any(q in k for q in ('ven',)): continue
    v=A_(B[k][0],float)/100.; v=v+OFF; 
    base_=np.tile(A_([.78,.52,.46]),(len(v),1))*(1-.16*np.clip(nz(v,3,4),0,1))[:,None]; BO.append((cmesh('br_'+k,v,B[k][1],base_,vmat('brm',rough=.4,bump=.1,ns=6,coat=.35,mott=.08)),v,base_))
allv=np.vstack([v for _,v,_ in BO]); stem=A_([0,(allv[:,1].mean()),allv[:,2].min()])
cp=[(0,-.72,14.75),(0,-.62,14.0),(0,-.60,13.2),(0,-.42,12.2),(0,-.38,11.2),(0,-.52,10.4)]; CQ=path(cp); inst(tubedr(CQ+OFF,.13-.03*np.linspace(0,1,120),glow('cordg',(.82,.66,.42),.25),14)); [inst(tubed(path([(0,-.52+.02*k,10.45),(.05*g*k,-.45,9.8),(.12*g*k+.05*g,-.34,9.2)],20)+OFF,.018,nv,6)) for k in range(4) for g in (1,-1)]
LEG=[(.15,-.40,10.3),(.55,-.34,9.2),(.85,-.40,8.0),(.85,-.45,5.4),(.84,-.36,4.2),(.80,-.38,3.1)]; LQ=ner(LEG,.06,.045); ner([(.80,-.38,3.1),(.60,-.50,1.0),(.75,-1.3,.1)],.04,.025); ner([(.05,-.55,13.9),(1.2,-.62,13.4),(1.80,-.72,12.8),(2.2,-.8,11.5),(2.40,-.95,10.4),(2.8,-1.05,9.0),(3.05,-1.10,7.7),(3.15,-1.12,6.7)],.05,.03)
for z in np.linspace(12.9,10.9,8): ner([(.05,-.42,z),(.8,-.10,z-.15),(1.35,-.65,z-.45),(1.0,-1.6,z-.75)],.018,.010)
SAL=[path([(.12,-.75,14.95),(.45,-.72,15.05),(.70,-.92,14.98)],50),path([(.10,-.80,14.85),(.30,-.95,14.5),(.34,-1.32,14.42)],50)]; gm=F_('glan',(.86,.62,.46),bump=.5,nscale=9,coat=.3); GL=[]
for q,s in zip(SAL,((.10,.20,.27),(.15,.21,.12))):
    for g in (1,-1): NV.append(inst(tubed(q*[g,1,1]+OFF,.016,nv,6))); GL.append(inst(ball(gm,3,s,b=.18,fr=6),q[-1]*A_([g,1,1])+OFF))
hot=glow('hotv',(1.,.16,.05),3.2); vb=ball(hot,2); PT=[]; r=R3(3)
bite=A_([.80*1.32,-.95,3.05]); BQ=path([bite,(.95,-.62,3.15),(.81,-.40,3.35)],30); PP=np.vstack([BQ,LQ[::-1][4:],CQ[::-1]]); dl=np.r_[0,np.cumsum(np.linalg.norm(np.diff(PP,axis=0),axis=1))]; PP=np.column_stack([np.interp(np.linspace(0,dl[-1],500),dl,PP[:,i]) for i in range(3)])
IC=int(np.argmin(np.abs(PP[:,2]-10.45)+9*(np.abs(PP[:,0])>.3))); WM=inst(ball(F_('wnd',(.42,.02,.02),coat=.5),3,(.16,.07,.24),b=.2),bite+OFF); PV=[(inst(vb),r.uniform(),r.normal(0,1,3)) for _ in range(90)]; SV=[(inst(vb),k%2,1 if k%4<2 else -1,r.uniform(),r.normal(0,1,3)) for k in range(64)]; DR=[(inst(ball(see('spit',(.85,.90,.95),.45,rough=.05,coat=1.),2)),r.uniform(),r.normal(0,1,3)) for _ in range(14)]
trail=[None]; setc(H,base); AL.default_value=.30
world(col=(.22,.18,.20),k=.9,bg=(.020,.014,.022)); cyc.area('k',(-8,-14,10),(0,0,1),6,2400,(1,.95,.9)); cyc.area('r',(9,8,6),(0,0,1),5,2400,(.70,.80,1)); cyc.area('f',(8,-14,-4),(0,0,0),9,800,(.86,.91,1)); c_=kit.camera(50); c_.data.dof.use_dof=False
tl=glow('trl',(1.,.22,.06),1.5)
def frame(f):
    u=float(np.clip(.02+.30*(f-24)/50.,0,1)) if f<74 else .32+.68*((f-74)/62.); u=float(np.clip(u,0,1)) if f>=24 else 0.
    if trail[0]: bpy.data.objects.remove(trail[0]); trail[0]=None
    n=int(u*499)
    if n>4: trail[0]=inst(tubedr(PP[:n+1]+OFF,np.where(np.arange(n+1)<IC,.066,.066+.095*np.clip((np.arange(n+1)-IC)/14.,0,1)),tl,12))
    for o,q,v in PV: w=u-.10*q*(.4+u) ; ok=f>10 and (w>0 or f<40); i=int(np.clip(w,0,1)*499); p=PP[i]+(.05+.10*(f<30))*v*A_([1,1,1]); put(o,p+OFF,s=.040+.02*q,hide=not ok or (u>=1 and f>150 and q>.4))
    b=ss(f,132,174)
    for o,v,c0 in BO:
        if b>0: d=np.linalg.norm(v-(CQ[0]+OFF),axis=1); m=1-sm((d-2.7*b)/.5); setc(o,paint(c0,m*.85*(.75+.25*nz(v,4,3)),(.85,.09,.03)))
        else: setc(o,c0)
        o.data.update()
    s=ss(f,176,210)
    for o,k,g,q,v in SV: Q=SAL[k]; w=(f-176)/34.-q*.7; i=int(np.clip(w,0,1)*49); e=Q[i]*A_([g,1,1]); at=1 if w>=1 else 0; put(o,e+v*A_([.06,.08,.09])*at+.012*v+OFF,s=.030,hide=w<=0)
    for o,q,v in DR: w=(f-204-14*q)/22.; put(o,A_([.07*v[0],-2.02-.05*abs(v[1]),14.72-.55*max(0,w)**1.4])+OFF,s=.05+.02*q,hide=not 0<w<1.0)
    z=ss(f,120,170); a=.34*math.sin(2*np.pi*f/240.+.2); D=33.5*(1-z)+15.5*z; T=A_([0,0,-1.35])*(1-z)+A_([0,0,4.35])*z; kit.look(c_,(D*math.sin(a+.10*z),-D*math.cos(a),T[2]+2.5*(1-z)+1.2*z),tuple(T))
