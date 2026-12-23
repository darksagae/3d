# reverse transcriptase reads RNA (red) and writes DNA (blue, gold). 0..160. DRUG=1: a false block stops it at half way
exec(open(HERE+'/lib.py').read()); DR=bool(os.environ.get('DRUG')); r=R3(5); N=64; L=11.5; xs_=np.linspace(-L/2,L/2,N); b1=ball(RN(),3,(.115,)*3); bl=[ball(DN1(),3,(.105,)*3),ball(F_('d2',(.80,.52,.16)),3,(.105,)*3)]; bd=tubed([[0,0,0],[0,0,.5],[0,0,1]],.03,F_('d3',(.78,.74,.70)),6); bad=ball(glow('nrti',(.92,.10,.36),.7),3,(.17,)*3); rr=.40; tw=.42
RA=[inst(b1) for _ in range(N)]; DA=[inst(bl[(i*7//3)%2]) for i in range(N)]; BD=[inst(bd) for _ in range(N)]; FR=[(inst(bl[i%2]),r.uniform(-4,4),r.uniform(-1.5,1.5),r.uniform(-4.2,4.2),r.uniform(0,6,3)) for i in range(46)]
E=empty(); q=R3(9); P=[]; 
for i in range(46): a=r.uniform(-2.2,2.2); d=A_([r.normal(0,.62),math.cos(a)*1.0+.25,math.sin(a)*1.15]); P.append(d+r.normal(0,.12,3))
v3_,f3_=ico(4); inst(beads(P,r.uniform(.30,.48,46),RT(),l=3),par=E); bd2=inst(bad); FB=[(inst(bad),r.uniform(-4,4),r.uniform(-1.5,1.),r.uniform(-4,4),r.uniform(0,6,3)) for _ in range(9 if DR else 0)]; view=std((.6,-11.8,1.8),(0,0,0)); C5=blob(F_('nn',(.96,.70,.16),coat=.4),5,.20,3)
def frame(f):
    g=min(f/150.*1.02,.50 if DR else 1.02); X=-L/2+.4+L*g*.96; put(E,(X+.10*math.sin(f*.5)*(g<.5 or not DR),.10,0),(.05*math.sin(f*.4),0,0)); rot_=f*.03
    for i in range(N):
        x=xs_[i]; w=1/(1+math.exp((x-X)/.35)); a=tw*i-rot_; hy,hz=rr*math.cos(a),rr*math.sin(a); sy,sz=.12*math.sin(i*.6+f*.05),.22*math.sin(i*.35+f*.04); put(RA[i],(x,hy*w+sy*(1-w),hz*w+sz*(1-w))); on=x<X-.05; put(DA[i],(x,rr*math.cos(a+2.6),rr*math.sin(a+2.6)),hide=not on); p,q_=A_([hy,hz]),A_([rr*math.cos(a+2.6),rr*math.sin(a+2.6)]); d=q_-p; put(BD[i],(x,p[0],p[1]),(math.atan2(-d[0],d[1]),0,0),(1,1,float(np.linalg.norm(d))),hide=not on)
    for i,(o,x,y,z,ph) in enumerate(FR): k=((f+i*11)%60)/60.; go_=i%3==0 and (not DR or f<72); p=A_([x+.2*math.sin(f*.05+ph[0]),y,z+.2*math.cos(f*.04+ph[1])]); put(o,p*(1-k**2)+A_([X+.3,-.5,.2])*k**2 if go_ else p)
    for o,x,y,z,ph in FB: put(o,(x+.2*math.sin(f*.05+ph[0]),y-.4,z+.2*math.cos(f*.04+ph[1])))
    k=ss(f,50,74); put(bd2,A_([2.6,-1.4,2.9])*(1-k)+A_([X+.15,-.62,.30])*k,hide=not DR)
