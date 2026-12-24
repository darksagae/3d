# nerve to the foot. 0-50 signals climb from the skin; 50-140 the longest fibres die back from the toes; 145-175 a nail enters the sole and no signal goes up; the short fibres to the leg still work. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(15); ZS=-.55
def sk(x,z,d): n=nz(np.column_stack([x,z]),5,3); c=np.tile(A_([.92,.66,.56]),(len(x),1))*(1+.05*n)[:,None]; c=paint(c,(np.sin(z*7+.9*np.sin(x*1.7)+.5*n)>.72)*.5,(.98,.82,.72)); b=-1.95+.12*np.sin(x*5.2); c=paint(c,z<b,(.80,.48,.40)); c=paint(c,(z<b)*(z>b-.10),(.52,.26,.30)); c=paint(c,z<-2.55+.03*np.sin(x*9),(.95,.82,.68)); return paint(c,(z<-2.55)*(np.abs(np.sin(z*26+n))<.2)*.5,(.80,.64,.50))
NX=.0; section((-5.5,5.5),lambda x,y:0*x+ZS+.06*np.sin(x*1.3),-3.15,sk,y=-1.0,nx=700,nz_=300,back=3.2,topcol=(.94,.74,.52))
my=F_('mye',(.93,.88,.72),bump=.2,coat=.35); ax=F_('axo',(.86,.62,.30),coat=.3); gr=F_('dea',(.42,.37,.36),bump=.45,rough=.7); FB=[]
def path(pts): t=np.linspace(0,1,260); c=CS(np.linspace(0,1,len(pts)),A_(pts,float))(t); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(c,axis=0),axis=1))]; L=s[-1]; q=np.linspace(0,L,int(L/.04)); return np.column_stack([np.interp(q,s,c[:,k]) for k in range(3)]),L
from scipy.interpolate import CubicSpline as CS
long_=[(-1.05,-.55,-2.3),(-.68,-.9,-1.35),(-.30,-.6,-.55),(.10,-.95,.35),(.48,-.6,1.2),(.88,-.9,2.15)]; short=[(-1.4,-.2,-3.6,1.),(1.25,-.25,3.7,1.5),(-.9,.1,-3.8,3.1),(.7,.1,3.9,3.4)]
for i,(x,y,xe) in enumerate(long_): FB.append((path([[x,y,8.4],[x*1.02,y,5],[x*.98+.05,y,2.6],[x*1.2,y-.15,1.0],[xe*.8,-1.15,-.3],[xe,-1.10,-1.35],[xe+.05,-1.06,-1.80]]),True,i))
for i,(x,y,xe,zz) in enumerate(short): FB.append((path([[x,y,8.4],[x,y,6.4],[x*1.05,y,zz+2.2],[(x+xe)*.42,y-.2,zz+.8],[xe,y-.3,zz],[xe*1.6,y-.3,zz-.4]]),False,i+6))
seg=.62; FI=[]
for (P,L),lg,i in FB:
    S_=[]
    for a in np.arange(0,L-(.75 if lg else .1),seg):
        k0,k1=int((a+.03)/.04),int((a+seg-.05)/.04); q=P[k0:k1]
        if len(q)<4: continue
        c=q.mean(0); t=np.linspace(-1,1,len(q)); rad=.125*(1-np.abs(t)**6*.45); S_.append((inst(tubedr(q-c,rad,my,12),c),inst(tubedr((q-c)*A_([.9,.9,.97]),rad*.72*(1+.25*nz(q,9,i)),gr,12),c),a+seg/2,c,r.normal(0,1,3)))
    AX=[(inst(tubedr(P[k:k+9],.055,ax,8)),(k+4)*.04) for k in range(0,len(P)-8,8)]; FI.append((P,L,lg,i,S_,AX))
sl=glow('imp',(1.,.90,.45),3.2); sb=ball(sl,3,(.135,.135,.20)); PU=[(inst(sb),j,u) for j in range(len(FI)) for u in (0.,.5)]
VS=[]; vm=F_('vsn',(.76,.10,.08),coat=.45); vw=see('vwn',(.92,.72,.60),.42,coat=.2)
for k in range(2): z=np.linspace(8,1.1,120); q=np.column_stack([(-.1+1.55*np.sin(z*.8+k*2.6)*.75),-1.28+.18*np.cos(z*.8+k*2.6),z]); VS.append([(inst(tubedr(q,.105*g,vm,12)),g) for g in (1,.7,.42)]+[(inst(tubedr(q,.13+.05*g,vw,12)),-g) for g in (0,1,2)])
nl=F_('nail',(.50,.50,.54),rough=.35,bump=.15,coat=.5); nl.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=.85; NZ=[[.62,-1.18,0],[.62,-1.18,.05],[.62,-1.18,.35],[.62,-1.18,3.6]]; NA=inst(tubedr(np.column_stack([0*np.linspace(0,1,30)+.62,0*np.linspace(0,1,30)-1.18,np.linspace(0,-4.2,30)]),np.clip(np.linspace(0,1.6,30),.02,.13),nl,14))
view=std((.5,-13.0,2.4),(.0,0,.75),fs=3.)
def frame(f):
    for P,L,lg,i,S_,AX in FI:
        cut=L-(L-4.6-.25*(i%3))*ss(f,50+i*5,120+i*6) if lg else L+1   # everything beyond this length is dead
        for a,b,s_,c,w in S_: d=ss(s_-cut,-.35,.35)if lg else 0; g=ss(f,96+i*5,172+i*5)*ss(s_-cut,.2,1.2) if lg else 0; put(a,s=1-.999*d if d>.01 else 1,hide=d>.6); put(b,c+A_([.05*w[0],-.02,.05*w[2]])*g,(.0,.25*w[1]*g,0),s=1-.45*g,hide=d<=.6)
        for o,s_ in AX: o.hide_render=s_>cut+.2
    for o,j,u in PU:
        P,L,lg,i,S_,AX=FI[j]; cut=L-(L-4.6-.25*(i%3))*ss(f,50+i*5,120+i*6) if lg else L+1; k=(f/50.+u+i*.13)%1; b=f-50*k; s_=L*(1-k)-.05; ok=(not lg) or b<44+i*5; m=min(len(P)-2,max(1,int(s_/.04))); t=P[m+1]-P[m-1]; t/=np.linalg.norm(t); put(o,P[m]+A_([0,-.03,0]),(math.atan2(-t[1],t[2])*0,math.atan2(t[0],t[2]),0),hide=not ok)
    n=ss(f,30,120)
    for V in VS:
        for o,g in V: o.hide_render=not ((g>0 and g==(1 if n<.33 else .7 if n<.75 else .42)) or (g<=0 and -g==(0 if n<.33 else 1 if n<.75 else 2)))
    put(NA,(0,0,-3.6+2.35*ss(f,146,170)),hide=f<140)
