# brain cut in the middle (front on the left), pituitary, and the gland below, in true positions. 0-70 balance; 70-140 too much hormone, TSH stops; 140-240 too little hormone, TSH pours down
exec(open(HERE+'/lib.py').read()); r=R3(4); K=1/34.; YC=-103.; ZC=1492.; S_=lambda V:np.column_stack([(A_(V)[:,1]-YC)*K,-A_(V)[:,0]*K,(A_(V)[:,2]-ZC)*K]); S1=lambda p:S_(A_([p]))[0]
B=organ('brain'); gm=F_('gm',(.86,.62,.56),bump=.45,nscale=3,coat=.25); wm=F_('wmm',(.95,.86,.74),bump=.2,coat=.2); cb=F_('cbl',(.80,.54,.46),bump=.5,nscale=9,coat=.2); st_=F_('stm',(.92,.80,.68),bump=.2,coat=.25); XS=-1.0; MID=['cbl','pons','med','mid','BP51']
for k,(V,F) in B.items():
    if k in MID+['wm']: continue
    if V[:,0].mean()<0: obj(S_(V),F,gm if k not in('72977','BP50') else wm)
for k in MID+['wm']:
    V,F=B[k]; V2,F2=clipmesh(V,F,0,XS,-1); m=cb if k=='cbl' else wm if k in('BP51','wm') else st_; obj(S_(V2),F2,m)
    if k=='wm': continue
    lo,hi=V.min(0)-1,V.max(0)+1; X,Z,H=capface([(V,F)],0,XS,(lo[1],hi[1]),(lo[2],hi[2]),(260,220)); Xg,Zg=np.meshgrid(X,Z,indexing='ij'); q=np.column_stack([Xg.ravel(),Zg.ravel()]); g=grid(260,220); M=H[0].ravel(); g=g[M[g].all(1)]
    if k=='cbl': c0=q[M].mean(0); a=np.arctan2(q[:,1]-c0[1],q[:,0]-c0[0]-6); rr=np.hypot(*(q-c0).T); c=mix((.97,.90,.80),(.84,.56,.50),np.clip((np.abs(np.sin(a*11+.7*np.sin(rr*.35)))-.16)*4,0,1)*np.clip((rr-5)/6,0,1))
    else: n=nz(q,.25,3); c=np.tile(A_([.97,.88,.76]),(len(q),1))*(1+.05*n)[:,None]
    cmesh('cap'+k,S_(np.column_stack([np.full(len(q),XS+.2),q])),g,c,vmat('capm',rough=.4,bump=.1,coat=.3))
hp=F_('hyp',(.94,.62,.34),bump=.2,coat=.35); pt=F_('pit',(.95,.42,.38),bump=.25,coat=.5); PH=S1([-1.,-117.,1553.]); PP=S1([0,-121.,1533.]); inst(ball(hp,4,(.30,.20,.20),b=.05),PH+[0,-.06,0]); u=np.linspace(0,1,30)[:,None]; inst(tubedr(PH*(1-u)+PP*u+A_([0,-.08,0]),np.linspace(.10,.045,30),hp,14)); 
PA=PP+A_([-.02,-.08,0]); PO=inst(ball(pt,4,(.25,.22,.19),b=.04),PA); inst(ball(F_('pip',(.96,.76,.62),coat=.4),4,(.13,.17,.15),b=.04),PA+[.21,.02,.0]); q=np.linspace(-1.15,1.15,30); bon=F_('sel',(.92,.84,.70),bump=.3); inst(tubedr(PA+np.column_stack([.36*np.sin(q*1.15),0*q+.05,-.33*np.cos(q*1.15)+.02]),.065,bon,10))
TV,TF=organ('lungs')['tra']; TV[:,2]=np.where(TV[:,2]<1335,1335-(1335-TV[:,2])*2.,TV[:,2]); ct=A_([0,-98,0]); TV=TV+(TV-ct)*A_([1,1,0])*(.045*np.sin(TV[:,2]*1.25)*(TV[:,1]<-86))[:,None]; obj(S_(TV),TF,F_('trc',(.88,.76,.68),bump=.25,coat=.3))
(LV,LF),RG=larynx(); ca=F_('crt',(.86,.80,.72),bump=.25,nscale=3,coat=.3); [obj(S_(LV),f_,ca) for f_ in LF]; tube(S_(RG),3.4*K,ca,12); z=np.linspace(0,1,30); tube(S_(np.column_stack([0*z,-101+0*z,1416+46*z])),11.5*K,F_('memx',(.74,.40,.38)),24)
GV,GF,GN=thyroid(); lob=np.abs(nz(GV,.16,4)); TH=cmesh('thy',S_(GV),GF,mix((.62,.17,.15),(.78,.32,.26),np.clip(lob,0,1)),vmat('thm',rough=.36,bump=.3,ns=3,coat=.5)); GP=S1([23,-102,1396]); GC=S1([0,-100,1396])
from scipy.interpolate import CubicSpline as CS
def pth(p): p=A_(p,float); return CS(np.linspace(0,1,len(p)),p)(np.linspace(0,1,120))
cw=see('fcw',(.84,.20,.16),.30,rough=.3,coat=.4); cv_=see('fcv',(.34,.36,.72),.32,rough=.3,coat=.4)
DN=pth([PA+[-.10,-.20,-.10],S1([20,-96,1512]),S1([31,-88,1470]),S1([32,-86,1432]),GP+[.16,-.22,.50],GP+[0,-.20,.1]]); UP=pth([GP+[.30,-.16,.05],S1([40,-72,1420]),S1([42,-66,1470]),S1([30,-84,1515]),PA+[.32,-.30,-.24],PA+[.12,-.26,0]]); tube(DN[4:-6],.115,cv_,14); tube(UP[4:-6],.115,cw,14)
tm=blob(F_('tsh',(.24,.66,.86),coat=.4,rough=.3),5,.075,4); TS=[(inst(tm),r.uniform(),r.normal(0,1,3),i) for i in range(46)]; h4=hormd(4,.036); HO=[(horm(h4),r.uniform(),r.normal(0,1,3),i) for i in range(46)]
on=lambda P,u:P[min(119,int(np.clip(u,0,1)*119))]
inst(ball(F_('thl',(.90,.72,.60),bump=.25,coat=.25),5,(.50,.22,.36),b=.05,fr=2),S1([-5,-93,1570.]))
view=std((.75,-14.4,.5),(.62,0,.25),lens=50,fs=6.)
hr=lambda b:.36+.64*ss(b,62,84)*(1-ss(b,128,142))-.30*ss(b,136,150); tr=lambda b:.36*(1-ss(b,92,106))*(1 if b<140 else 0)+(1.0*ss(b,160,184) if b>=140 else 0)
gl=pt.node_tree.nodes['Principled BSDF']; gl.inputs['Emission Color'].default_value=(1.,.35,.20,1)
def frame(f):
    a=tr(f); gl.inputs['Emission Strength'].default_value=.10+.9*a*(.8+.2*math.sin(f*.5)); PO.scale=(1+.10*a,)*3; s=1+.05*(hr(f)-.36)+.0; TH.scale=(s,)*3; TH.location=tuple(GC*(1-s))
    for o,u,v,i in TS: k=(f/60.+u)%1; b=f-60*k; put(o,on(DN,k)+.045*v,v+f*.03,s=ss(k,0,.06)*(1-ss(k,.93,1))+1e-3,hide=not (i*.618)%1<tr(b))
    for o,u,v,i in HO: k=(f/60.+u)%1; b=f-60*k; put(o,on(UP,k)+.045*v,v+f*.03,s=ss(k,0,.06)*(1-ss(k,.93,1))+1e-3); hide(o,not (i*.618)%1<hr(b))
