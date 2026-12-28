# the road of a meal: glassy stomach and duodenum with food inside, liver, gallbladder and bile duct, pancreas, small bowel, colon. loop 0..119
exec(open(HERE+'/lib.py').read()); O=organ('gut'); C0=A_([0,-125.,1112]); K=1/33.; r=R3(4); view=std((.3,-17.6,2.6),(0,0,-.95),fs=30)
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
S_=lambda k:((O[k][0]-C0)*K,O[k][1])
def tris(F): return F if F.shape[1]==3 else np.vstack([F[:,[0,1,2]],F[:,[0,2,3]]])
def spine(V,F,start,nb=14):   # middle line of a tube-like organ, by walking distance over its skin
    k=cKDTree(V); T=tris(F); E=np.vstack([T[:,[0,1]],T[:,[1,2]],T[:,[2,0]]]); u,iv=np.unique(np.round(V,4),axis=0,return_inverse=True); iv=np.ravel(iv); E=iv[E]; w=np.linalg.norm(u[E[:,0]]-u[E[:,1]],axis=1)+1e-6; G=coo_matrix((w,(E[:,0],E[:,1])),shape=(len(u),)*2); s=np.argmin(np.linalg.norm(u-start,axis=1)); d=dijkstra(G,directed=False,indices=s); ok=np.isfinite(d); q=np.linspace(0,np.percentile(d[ok],99),nb+1); P=[];R=[]
    for a,b in zip(q[:-1],q[1:]):
        m=ok&(d>=a)&(d<b)
        if m.sum()>5: c=u[m].mean(0); P.append(c); R.append(np.linalg.norm(u[m]-c,axis=1).mean())
    return A_(P),A_(R)
SV,SF=S_('sto'); DV,DF=S_('duo'); LV,LF=S_('liv')
top=SV[np.argmax(SV[:,2]-.6*np.abs(SV[:,0]-1.0))]; pyl=SV[np.argmin(SV[:,0])]; e1=DV[np.linalg.norm(DV-pyl,axis=1).argmin()]
P1,R1=spine(SV,SF,top,12); P2,R2=spine(DV,DF,e1,14)
def bowel():
    P=[]; 
    for k in range(6):
        t=np.linspace(1,-1,26)*(1 if k%2==0 else -1); wd=2.15-.06*abs(k-2); z=-2.65-.70*k; P.append(np.column_stack([wd*t,1.0+.55*np.sin(t*4+k*2.1)+.25*(k%2),z+.26*np.sin(t*5.5+k*1.7)]))
    P=np.vstack([P2[-1:]+[[.10,.15,-.1]]]+P+[[[-2.6,1.0,-5.9],[-3.2,.7,-5.75]]])
    for _ in range(5): P[1:-1]=(P[:-2]+2*P[1:-1]+P[2:])/4
    return P
P3=bowel(); tt=np.linspace(0,1,1500); BC=CubicSpline(np.linspace(0,1,len(P3)),P3)(tt)
wall=see('sto_',(.88,.50,.44),.30,rough=.25,coat=.6); wd=see('duo_',(.90,.60,.48),.42,rough=.25,coat=.6); wb=see('bow_',(.90,.62,.54),.46,rough=.3,coat=.5)
obj(SV,SF,wall); obj(DV,DF,wd); inst(tubedr(BC,.36+.022*np.sin(tt*260)+.02*np.sin(tt*37),wb,18))
oe=np.column_stack([np.linspace(0,1,40)]*3); top_=P1[0]; OE=CubicSpline([0,.5,1],A_([[.15,1.0,8.6],[.32,.9,5.0],[top[0]-.15,top[1]+.1,top[2]-.15]]))(np.linspace(0,1,60)); inst(tubedr(OE,.24+0*OE[:,0],wall,16))
inst(data(LV,LF,see('liv_',(.56,.17,.11),.50,rough=.35,coat=.5)))
# gallbladder, ducts, pancreas
gm=F_('gb',(.34,.52,.22),rough=.3,coat=.6,bump=.15); t=np.linspace(0,1,40); G0=A_([-1.45,-.75,-.55]); G1=A_([-.98,.05,.62]); gp=G0+(G1-G0)*t[:,None]; inst(tubedr(gp,.045+.29*np.where(t<.33,np.sqrt(np.clip(1-((t-.33)/.33)**2,0,1)),(1-np.clip((t-.33)/.67,0,1))**1.4),gm,16)); pap=P2[len(P2)//2]+A_([.16,-.05,.05])
CB=CubicSpline([0,.35,.7,1],np.vstack([G1,[-.70,.10,.45],[-.62,.15,-.6],pap]))(np.linspace(0,1,80)); inst(tubedr(CB,.075+0*CB[:,0],gm,10)); HD=CubicSpline([0,1],np.vstack([[-.55,.1,1.9],CB[28]]))(np.linspace(0,1,30)); inst(tubedr(HD,.065+0*HD[:,0],gm,10))
pm=F_('panc',(.88,.66,.36),bump=.6,nscale=5,coat=.3,mottled=.25); PC=CubicSpline([0,.25,.6,1],np.vstack([pap+A_([.28,.25,-.05]),[.15,.55,-.55],[1.3,.85,.0],[2.55,1.0,.45]]))(np.linspace(0,1,260)); u=np.linspace(0,1,260); inst(tubedr(PC,(.40*(1-u)**.6*1.1+.17)*np.sqrt(np.clip(1-(2*u-1)**12,0,1))*(1+.10*np.sin(u*95)+.06*np.sin(u*57)),pm,20))
# colon frame
u=np.linspace(0,1,1200); CP=CubicSpline([0,.10,.32,.42,.60,.70,.90,1],A_([[-3.15,.9,-6.6],[-3.25,.7,-5.6],[-3.25,.9,-2.6],[-2.6,.9,-1.95],[1.9,.6,-2.0],[3.0,1.3,-1.4],[3.35,1.4,-4.6],[2.7,1.6,-6.9]]))(u); inst(tubedr(CP,.40*(1+.13*np.abs(np.sin(u*62))-.06),F_('col',(.74,.42,.36),bump=.35,nscale=3,coat=.35),18))
bw=F_('bwall',(.42,.13,.12),rough=.75,bump=.25,nscale=1.2,mottled=.35,coat=0.); a=np.linspace(-1.25,1.25,90)*np.pi/2; w=np.linspace(-1.2,1.2,120)*np.pi/2; Ug,Wg=np.meshgrid(a,w,indexing='ij'); obj(np.stack([6.2*np.sin(Ug),-1.2+5.0*np.cos(Ug)*np.cos(Wg*.75),-1.0+9.5*np.sin(Wg*.8)],-1).reshape(-1,3),grid(90,120),bw)
# food: whole pieces above, broken down below
PT=np.vstack([OE[::6],P1[1:],P2[1:-1],BC[::25]]); RR=np.r_[np.full(len(OE[::6]),.10),R1[1:]*.55,R2[1:-1]*.42,np.full(len(BC[::25]),.17)]; sg=np.r_[0,np.cumsum(np.linalg.norm(np.diff(PT,axis=0),axis=1))]; NP=900; q=np.linspace(0,sg[-1],NP); PT=np.column_stack([np.interp(q,sg,PT[:,i]) for i in range(3)]); RR=np.interp(q,sg,RR); q=q/q[-1]; stend=(sg[len(OE[::6])+len(P1)-2])/sg[-1]
FM=[F_('ff%d'%i,c,rough=.5,bump=.4,coat=.3) for i,c in enumerate(((.94,.82,.38),(.56,.22,.14),(.92,.86,.74),(.80,.56,.26)))]; FO=[]
for i in range(300): m=FM[i%4]; FO.append((inst(ball(m,3,(1,.8,.9),b=.12,seed=i%9)),r.uniform(),r.normal(0,.55,3),r.uniform(0,6,3),r.uniform(.7,1.2)))
gd=ball(glow('bi',(.50,.74,.22),.25),2); pj=ball(glow('pj',(.80,.92,.98),.2),2); PD=np.vstack([PC[180::-6],[pap]]); BI=[(inst(gd),i/12.) for i in range(12)]; PJ=[(inst(pj),i/12.) for i in range(12)]
at=lambda P,k:P[int(k*(len(P)-1))]*(1-(k*(len(P)-1))%1)+P[min(int(k*(len(P)-1))+1,len(P)-1)]*((k*(len(P)-1))%1)
def frame(f):
    for o,u,n,rt,z in FO:
        k=(u+f/120.)%1
        k=k**1.25; p=at(PT,k); R_=float(np.interp(k,np.linspace(0,1,NP),RR)); br=float(ss(k,stend*.75,stend*1.6)); n_=n/max(1,np.linalg.norm(n)); s=(.115*(1-br)+.05*br)*z*(1-.75*ss(k,.55,1.)); put(o,p+n_*R_,rt+A_([0,6.283*f/120,0]),s=s*min(1,20*k,12*(1-k))+1e-3)
    for L,P in ((BI,np.vstack([gp[20:],CB])),(PJ,PD)):
        for o,u in L: k=(u+f/120.*2)%1; put(o,at(P,k)+A_([0,-.13,0]),s=.055*min(1,10*k,10*(1-k))+1e-3)
