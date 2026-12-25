# liver cells beside a small blood channel; their enzymes (blue, orange) stay inside, until the cells are hurt and the enzymes leak into the blood. 0..220
r=R3(15); view=std((.8,-14.0,1.9),(0,0,.1),fs=2.2); mm=F_('hm',(.62,.32,.26),bump=.35); cc=F_('hc',(.86,.60,.50),rough=.55,coat=.1); nk=F_('hn',(.38,.15,.36),bump=.3); gm=F_('hg',(.74,.40,.22),coat=.3); TV=Tube(x=(-8,8),z=2.75,y=.1,n=20,Rc=.27,sp=1.9,q=.8,wall=.10,seed=3); collagen(26,(-8,8),(2.4,4.5),(-6.5,6.5),4)
HC=[]
for j,z in enumerate((-.05,-2.55,-5.0)):
    for i in range(-2,3): x=i*2.3+(j%2)*1.15; HC.append((Cell(1.28,10+i+j*7,mem=mm,cyt=cc,nucm=nk,nuc=((.02*i,-.05,.32,.31,0),)+(((.42,.25,.22,.21,0),) if (i+j)%3==0 else ()),gran=((gm,20,.04,.065),),l=5 if j<2 else 4,rough=.045,squash=(.96,.8,.98)),x,z,i,j))
HC+= [(Cell(1.28,60+i,mem=mm,cyt=cc,nucm=nk,nuc=((0,0,.32,.31,0),),gran=((gm,14,.04,.065),),l=4,rough=.05,squash=(.96,.8,.98)),i*2.3+.6,5.25,i,9) for i in range(-2,3)]
en=[blob(F_('alt',(.20,.44,.78),bump=.15,coat=.45),5,.13,2,l=2),blob(F_('ast',(.95,.52,.14),bump=.15,coat=.45),5,.13,4,l=2)]; HU=[k for k,(c,x,z,i,j) in enumerate(HC) if j<2 and abs(x)<3.6]
EN=[(inst(en[n%2]),k,r.uniform(0,2*np.pi),.45+.45*r.uniform(),r.uniform(),r.uniform(0,6,3)) for k in HU for n in range(26)]
vi=beads(ico(1)[0]*.12,.045,F_('vir',(.72,.16,.24),bump=.1,coat=.4),l=1); VI=[(inst(vi),r.uniform(),r.uniform(0,2*np.pi),r.uniform(.3,.9),HU[i%len(HU)],r.uniform(0,6,3)) for i in range(48)]
BL=[(t,r.uniform(.6,1.)) for t in (.3,1.2,2.0,2.9,3.8,4.6,5.5)]
def frame(f):
    TV.set(lambda x:.92+.03*np.sin(x*1.2),f,T=24); hurt=ss(f,76,170)
    for k,(c,x,z,i,j) in enumerate(HC):
        h=hurt*(1 if k in HU else 0)*(1 if j==0 else .55); c.at((x,0,z),(0,.02*math.sin(f*.04+i+j),0),sc=1+.05*h)
        if k in HU:
            def fn(V,h=h,s=k):
                a=np.arctan2(V[:,2],V[:,0])%(2*np.pi); rr=np.hypot(V[:,0],V[:,2])/1.28; b=0
                for t,u in BL: da=np.abs((a-t-.3*s+np.pi)%(2*np.pi)-np.pi); b=b+.17*u*np.exp(-(da/.15)**4)*h
                q=V.copy(); q[:,0]*=1+b*np.clip(rr,0,1)**6; q[:,2]*=1+b*np.clip(rr,0,1)**6; return q
            c.deform(fn)
    for o,k,a,q,u,ph in EN:
        c,x,z,i,j=HC[k]; w=a+.004*f*(1 if u>.5 else -1); p=A_([x+1.12*q*math.cos(w),-.52,z+1.12*q*math.sin(w)])+.03*np.sin(f*.07+ph); t0=100+88*u; lim=.72 if j==0 else .30
        if u<lim and f>t0:
            t=(f-t0)/60.; m=A_([x+.9*math.cos(a)*.8+(1.15 if j else 0)*.9*(1 if math.cos(a)>0 else -1),-.85,1.45]); e=A_([m[0]+.6,-.62,2.45+.62*math.sin(ph[0])]); v=min(t,1); p=p+(m-p)*ss(v,0,.55); p=p+(e-p)*ss(v,.50,1.); p[0]+=.075*max(0,f-t0-52)
        put(o,p,ph+f*.02,s=1.05,hide=abs(p[0])>5.6)
    for o,u,a,q,k,ph in VI:
        c,x,z,i,j=HC[k]; t0=4+44*u; w=ss(f,t0,t0+44); s0=A_([-5.5+3*u,-.7,2.75+.5*math.sin(a)]); m=A_([x+.5*math.cos(a),-.95,1.6]); e=A_([x+1.0*q*math.cos(a),-.60,z+1.0*q*math.sin(a)]); p=s0+(m-s0)*ss(w,0,.5); p=p+(e-p)*ss(w,.45,1.); put(o,p+.03*np.sin(f*.08+ph),ph+f*.02,s=ss(w,0,.1)*(1.-.5*ss(f,170,210))+1e-3,hide=w<=0)
