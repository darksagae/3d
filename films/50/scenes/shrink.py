# brain cells beside a capillary full of sugar. 0-110 water (blue) leaves, the cells shrink; 120-150 treatment: the sugar falls; 135-239 water comes back, and the cells swell beyond their first size
exec(open(HERE+'/lib.py').read()); r=R3(18); nm=F_('neu',(.56,.60,.78),bump=.25,nscale=5,coat=.3); CC=[((-1.35,0,2.35),1.28,3,(.5,2.1,3.5,5.2)),((1.85,.15,.55),1.12,5,(.2,1.5,2.7,4.4)),((-1.9,.3,-1.25),.92,9,(.9,2.6,3.8)),((1.55,.6,4.3),.86,12,(1.0,2.4,3.9,5.5))]; NN=[]
for p,s,sd_,az in CC:
    e=empty(p); q=R3(sd_); c=Cell(1.0,sd_,mem=nm,cyt=F_('ncy',(.76,.78,.92),rough=.5),nuc=((0,.05,.36,.36,0),),nucm=F_('nnu',(.40,.44,.70)),gran=((F_('nis',(.42,.44,.72)),26,.04,.07),(F_('mit',(.60,.22,.18)),10,.05,.07)),feet=[((math.cos(a),0,math.sin(a)),.45,.05) for a in az],rough=.04,par=e,l=5); BRN=[]
    for a in az:
        def br(P0,d,L,R,dep):
            pts=[P0]
            for _ in range(12): d=d+q.normal(0,.13,3)*A_([1,.4,1]); d/=np.linalg.norm(d); pts.append(pts[-1]+d*L/12)
            inst(tubedr(A_(pts),np.linspace(R,R*.5,13),nm,9),par=e)
            if dep: [br(pts[-1],d+q.normal(0,.5,3)*A_([1,.5,1]),L*.75,R*.5,dep-1) for _ in range(2)]
        d=A_([math.cos(a),0,math.sin(a)]); br(d*.50,d,2.2,.23,1)
    e.scale=(s,)*3; crn=[(o,V,1-.0*V[:,0]) for o,V in c.M]; NN.append((e,c,A_(p),s,sd_))
T=Tube(x=(-6,6),z=-3.45,y=-.35,wall=.10,n=2,Rc=.40,seed=2,sp=3.2,q=.45); gm=glucd(.062); GL=[(inst(gm),r.uniform(),r.normal(0,1,3),i) for i in range(110)]
wm=ball(F_('wat',(.40,.68,.98),rough=.12,coat=.7),2,(.062,.062,.085)); WA=[(inst(wm),i%4,r.uniform(0,2*np.pi),r.uniform(),r.normal(0,1,3)) for i in range(150)]
view=std((.5,-13.0,1.9),(.05,0,.60),fs=2.8)
def frame(f):
    T.set(lambda x:.80+.03*np.sin(x*1.1),f,T=46); lv=1-.78*ss(f,118,160)
    for o,u,v,i in GL: k=(f/110.+u)%1; b=f-110*k; put(o,(-6+12*k,-.75+.15*v[0],-3.45+.30*np.clip(v[2],-1.8,1.8)),v+f*.04,s=1,hide=(i*.618)%1>1-.80*ss(b+110*k*.6,112,160))
    sh=ss(f,15,112)*(1-ss(f,138,176)); sw=ss(f,168,236)
    for e,c,p,s,sd_ in NN:
        def fn(V): d=V/(np.linalg.norm(V,axis=1)[:,None]+1e-6); return V*(1-.27*sh+.26*sw)*(1+sh*.075*nz(d,4.2,sd_)[:,None])
        c.deform(fn)
        for g in c.G: g[0].scale=(float(g[2]*(1-.18*sh+.05*sw)),)*3
    for i,(o,j,a,u,v) in enumerate(WA):
        k=(f/56.+u)%1; b=f-56*k; out=8<b<96; inn=128<b<236; e,c,p,s,_=NN[j]; n=A_([math.cos(a),0,math.sin(a)]); a0=p+n*s*.62+A_([0,-.62*s,0]); a1=p+n*s*1.42+A_([0,-.75,0]); gx=A_([p[0]*.8+1.3*math.cos(a),-1.15,-3.2+.2*v[2]]); q1=ss(k,0,.38); q2=ss(k,.38,.92); P=(a0*(1-q1)+a1*q1) if k<.38 else a1*(1-q2)+gx*q2
        if inn: k2=1-k; q1=ss(k2,0,.38); q2=ss(k2,.38,.92); P=(a0*(1-q1)+a1*q1) if k2<.38 else a1*(1-q2)+gx*q2
        put(o,P+.04*np.sin(f*.1+v*3),(v[0],v[1],0),s=ss(k,0,.08)*(1-ss(k,.92,1))+1e-3,hide=not(out or inn))
