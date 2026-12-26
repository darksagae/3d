# DNA: one damage is cut out and repaired, a second one is missed; then the strands part, are copied, and the mistake becomes permanent. 0..240
r=R3(4); view=std((.6,-11.6,1.0),(0,0,0)); N=64; DX=.215; XB=(np.arange(N)-N/2+.5)*DX; TW=2*np.pi/10.5; RR=.88; PH=2.35
ma=F_('sa',(.20,.40,.68),rough=.38,bump=.15,coat=.35); mb=F_('sb',(.78,.50,.20),rough=.38,bump=.15,coat=.35); mn=F_('sn',(.62,.66,.70),rough=.38,bump=.15,coat=.35)
BC=[F_('b%d'%i,c,rough=.4,bump=.12,coat=.25) for i,c in enumerate(((.80,.30,.30),(.32,.62,.42),(.88,.72,.30),(.46,.38,.72)))]; hb=[tubed([[0,0,0],[0,0,.5],[0,0,1]],.075,m,10) for m in BC]; seq=r.integers(0,4,N); K1,K2=int(N*.40),int(N*.62); seq[K1]=2; seq[K2]=2; pr=lambda q:q^1
bad=glow('bad',(1.,.16,.10),1.6); mu=tubed([[0,0,0],[0,0,.5],[0,0,1]],.095,glow('mu',(1.,.22,.14),1.0),10); lump=blob(bad,5,.24,3,l=3); L1,L2=inst(lump),inst(lump)
A=[inst(hb[s]) for s in seq]; B=[inst(hb[pr(s)]) for s in seq]; A2=[inst(hb[s]) if i!=K2 else inst(mu) for i,s in enumerate(seq)]; B2=[inst(hb[pr(s)]) if i!=K2 else inst(mu) for i,s in enumerate(seq)]; MK=inst(mu)
enz=blob(F_('ogg',(.42,.64,.54),bump=.3,coat=.3),15,.62,3,sp=.62,l=4); E=inst(enz); hel=blob(F_('hel',(.66,.46,.62),bump=.3,coat=.3),18,.70,6,sp=.62,l=4); HL=inst(hel); pol=blob(F_('pol',(.50,.56,.74),bump=.3,coat=.3),15,.62,9,sp=.62,l=4); PO=[inst(pol) for _ in range(2)]
rad=[(inst(beads([[0,0,0],[.10,0,.04]],[.075,.05],glow('rad',(1.,.62,.16),1.3),l=2)),i) for i in range(12)]; TB=[]
def rod(o,p,q,s=1.,h=False): d=q-p; put(o,p,A_(Vector(d).to_track_quat('Z','Y').to_euler()),(s,s,max(1e-3,np.linalg.norm(d))),hide=h)
def frame(f):
    for o in TB: bpy.data.objects.remove(o)
    TB.clear(); fk=-8.5+17.5*ss(f,132,232)**.9; u=lambda x:sm((fk-x)/2.6); sp=lambda x:1.62*u(x); ph0=f*.010
    def S(x,k,dz):    # backbone point of strand k (0,1), dz: which daughter
        a=x/DX*TW+ph0+(0 if k==0 else PH); return np.stack([x,RR*np.cos(a),RR*np.sin(a)+dz],-1)
    xs=np.linspace(XB[0]-.5,XB[-1]+.5,420); gap=ss(f,58,68)*(1-ss(f,92,104)) ; 
    PA=S(xs,0,sp(xs)); PB=S(xs,1,-sp(xs))
    def cut(P,m,lo,hi):
        i=np.where((xs<lo)|(xs>hi))[0]
        for run in np.split(i,np.where(np.diff(i)>1)[0]+1):
            if len(run)>3: TB.append(tube(P[run],.135,m,12))
    g=gap*.36; cut(PA,ma,XB[K1]-g if gap>0 else 99,XB[K1]+g if gap>0 else 99); TB.append(tube(PB,.135,mb,12))
    done=np.where(xs<fk-2.0)[0]
    if len(done)>4: TB.append(tube(S(xs[done],1,sp(xs[done])),.135,mn,12)); TB.append(tube(S(xs[done],0,-sp(xs[done])),.135,mn,12))
    for i,x in enumerate(XB):
        a,b=S(x,0,sp(x)),S(x,1,-sp(x)); ca,cb=A_([x,0,sp(x)]),A_([x,0,-sp(x)]); mid=(S(x,0,0)+S(x,1,0))/2; o_=mid-A_([x,0,0]); w=ss(fk-2.0-x,0,.7); ma_,mb_=ca+o_,cb+o_
        ga=1-gap if i==K1 else 1.; rod(A[i],a,a+(ma_-a)*max(ga,.02),h=ga<.05); rod(B[i],b,mb_)
        a2=S(x,1,sp(x)); b2=S(x,0,-sp(x)); rod(A2[i] if 0 else B2[i],a2,a2+(ma_-a2)*max(w,.02),h=w<=.02); rod(A2[i],b2,b2+(mb_-b2)*max(w,.02),h=w<=.02 or (i==K2)); 
        if i==K2: rod(MK,b2,b2+(mb_-b2)*max(w,.02),h=True)
        if i==K2: rod(A2[i],b2,b2+(mb_-b2)*max(w,.02),h=True)
    # in the lower daughter position K2 keeps the right pair (drawn with the normal rod)
    x=XB[K2]; w=ss(fk-2.0-x,0,.7); b2=S(x,0,-sp(x)); mid=(S(x,0,0)+S(x,1,0))/2-A_([x,0,0]); rod(OKP,b2,b2+(A_([x,0,-sp(x)])+mid-b2)*max(w,.02),h=w<=.02)
    hit=ss(f,16,24); p1=S(XB[K1],0,0); p2=S(XB[K2],0,sp(XB[K2])); out=ss(f,60,86); put(L1,p1*.0+(p1+A_([0,-.05,0])*1)+A_([-.6,-1.4,2.6])*out,(f*.03*out,0,0),s=max(1e-3,hit*(1-ss(f,74,92))),hide=hit<=0 or f>=92); put(L2,p2+A_([0,-.05,0]),(0,0,0),s=max(1e-3,hit*.95),hide=hit<=0)
    for o,i in rad: t=(f-1.3*i)/20.; tg=p1 if i%2 else S(XB[K2],0,0); s0=tg+A_([1.5+.3*i,-2.,5.5]); put(o,s0+(tg-s0)*min(max(t,0),1),(i,i*2,0),hide=t<0 or t>=1)
    e=ss(f,30,54); l=ss(f,104,130); put(E,A_([XB[K1],.25,.0])+A_([-5.5,-.5,-1.5])*(1-e)+A_([-6.,.5,2.5])*l,(0,.2*math.sin(f*.12),f*.01),s=1.05,hide=l>=1)
    put(HL,(fk+.35,.15,0),(f*.06,0,0),s=.95); 
    for j,o in enumerate(PO): x=fk-1.75; put(o,(x,.30,(1.62*float(u(x)))*(1 if j==0 else -1)),(f*.05,0,j),s=.82)
OKP=inst(hb[seq[K2]])
