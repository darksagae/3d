# the school of the T cells: young cells touch teachers that show pieces of the body. One holds on too strongly and dies, most fit nothing and fade, a few leave through a vessel. Last, one dangerous cell escapes and a regulatory cell holds it. 0..240
exec(open(HERE+'/lib.py').read()); r=R3(5)
tm=F_('epm',(.90,.70,.46),bump=.35,nscale=5); tcy=F_('epc',(.98,.86,.66),rough=.55,bump=.3,coat=.1); TE=[((-1.75,2.75),1.02,3),((1.75,1.55),1.05,8),((-1.55,-.75),1.0,14)]; TT=[]; pepc=[(.30,.62,.95),(.95,.80,.30),(.95,.42,.70),(.45,.85,.50)]
flags={}
def show(par,R,a,k): 
    o=flag(2,pepc[k%4],par); o.location=(R*math.cos(a),-.33*R,R*math.sin(a)); o.rotation_euler=(0,np.pi/2-a,0); o.scale=(.82,)*3
for (x,z),R,sd in TE:
    q=R3(sd); A=np.arange(6)*np.pi/3+q.uniform(-.15,.15,6)+.35; c=Cell(R,sd,mem=tm,cyt=tcy,nuc=((0,.0,.36,.32,.4),),feet=[((math.cos(a),0,math.sin(a)),.42,.05) for a in A],rough=.05,nuccol=(.46,.24,.40),gran=((F_('dg',(.80,.42,.30)),12,.035,.06),)); c.at((x,.1,z))
    for i,a in enumerate(A): u=np.linspace(0,1,40); th=a+q.uniform(-.4,.4)*u; P=np.column_stack([np.cos(th),.35*u,np.sin(th)])*(R*1.15+2.0*u)[:,None]; inst(tubedr(P,R*(.19*(1-u)**1.2+.035),tm,10),par=c.e)
    for i,a in enumerate(np.arange(12)*np.pi/6+.08):
        if min(abs((a-b+np.pi)%(2*np.pi)-np.pi) for b in A)>.20: show(c.e,R*1.02,a,i)
    TT.append((A_([x,.1,z]),R))
yb=[lymphocyte(.40,20+i,col=(.52,.62,.78),l=4) for i in range(15)]; rg=lambda c_:beads([[-.05,0,0],[.05,0,0],[-.06,0,.12],[.06,0,.12]],[.05,.05,.062,.062],glow(f'rec{c_}',c_,.35),l=2)
RC=[(.98,.80,.22),(.98,.80,.22),(.95,.24,.16)]
def dress(c,R,col): m=rg(col); [inst(m,A_([math.cos(a),-.33,math.sin(a)])*R,(0,np.pi/2-a,0),.46,par=c.e) for a in np.arange(10)*2*np.pi/10]
# kinds: 'bad' holds on and dies; 'none' fits nothing and shrinks away; 'good' touches lightly and leaves; 'esc' is dangerous but slips out
PL=[('bad',(-3.9,.9),(TT[0],-.95),20),('good',(.1,4.6),(TT[0],.15),8),('none',(3.6,4.2),(TT[1],1.75),0),('none',(-3.6,4.9),None,0),('bad',(3.9,-.2),(TT[1],-1.0),62),('good',(-.1,-2.2),(TT[2],-.35),70),('none',(.2,.6),None,0),('none',(3.2,-1.0),None,0),('esc',(-3.7,-2.6),(TT[2],-2.2),104),('none',(-.4,3.9),None,0),('none',(-3.6,1.0),None,0),('none',(.6,-1.2),None,0),('none',(2.2,3.9),None,0),('good',(.4,1.2),(TT[1],-2.5),36),('none',(-3.3,-1.9),None,0)]
for c,p in zip(yb,PL): dress(c,.40,RC[2] if p[0] in('bad','esc') else RC[0] if p[0]=='good' else (.50,.52,.56))
VZ=-3.55; T=Tube(x=(-6,6),z=VZ,y=-.35,wall=.10,n=10,Rc=.30,sp=2.6,q=.7,seed=3); TRG=lymphocyte(.50,31,col=(.40,.62,.92)); dress(TRG,.50,(.30,.60,1.)); cr=ball(glow('ckr',(.30,.60,1.),.8),2); CR=[(inst(cr),r.uniform(),r.normal(0,1,3)) for _ in range(34)]
bb=ball(F_('blb',(.62,.72,.86),coat=.2),2,b=.05); BB=[[(inst(bb),r.uniform(0,6.28),r.uniform(.08,.16),r.uniform(.4,1.)) for _ in range(7)] for _ in PL]; collagen(34,(-8,8),(1.6,4.6),(-6.6,6.6),4); fd=r.uniform(40,170,len(PL)); MC=macrophage(.72,9)
view=std((.4,-13.0,1.1),(0,0,-.05))
def frame(f):
    a=2*np.pi*f/120; Rv=.55; T.set(lambda x:Rv+.02*np.sin(x*1.6),f,T=44); pos={}
    for i,(c,(kd,st,tgt,t0)) in enumerate(zip(yb,PL)):
        s=A_([st[0],-.35,st[1]]); w=.10*A_([math.sin(a+i*1.7),0,math.cos(a+i*2.3)]); sc=1.; h=False
        if kd=='none':
            t1=fd[i] if i!=2 else 70; d=ss(f,t1,t1+40); p=s+w+A_([0,0,-.2*d]); sc=1-.55*d-.42*ss(f,t1+28,t1+60); h=f>t1+60; dd=(d,ss(f,t1+20,t1+62))
        else:
            (tc,R),an=tgt; e_=tc+A_([math.cos(an),0,math.sin(an)])*(R*1.02+.40+.26); e_[1]=-.33*R+.02; k=ss(f,t0,t0+30); p=(s+w)*(1-k)+e_*k; dd=(0,0)
            if kd=='bad': d=ss(f,t0+52,t0+84); h=f>t0+108; sc=1-.42*d-.55*ss(f,t0+80,t0+108); dd=(d,ss(f,t0+66,t0+110))
            else:
                l=ss(f,t0+40,t0+88); v=A_([-.4+.5*i*.3,-.60,VZ+.1]); p=p*(1-l)+v*l; g=max(0,f-t0-80)
                if kd=='good': p=p+A_([.040*g,0,.04*math.sin(f*.08)]); h=p[0]>5
                else: hold=1.05; p=A_([min(p[0]+.03*g,hold),p[1],p[2]+.03*math.sin(f*.08)]) if l>=1 else p
        c.at(p,(0,.3*math.sin(a+i),0),sc=max(sc,.02)); hide(c.e,h); pos[i]=p
        for o,an_,rr,v_ in BB[i]: q=.40*(.75+.4*dd[0]+v_*dd[1]); put(o,p+A_([q*math.cos(an_),-.22,q*math.sin(an_)]),s=rr*dd[0]*(1-dd[1])+1e-4,hide=dd[0]<=.02 or dd[1]>.98)
    k=ss(f,166,206); e_=A_([1.05+1.0,-.62,VZ+.06]); TRG.at(A_([5.6,-.62,VZ+.3])*(1-k)+e_*k+A_([0,0,.03*math.cos(a)]),(0,2*(1-k),0))
    for o,u,v in CR: g=(f-202)/30.-u*.8; q=g%1; put(o,e_+A_([-.55,-.30,0])+A_([-.55*q,-.1*q,.30*v[2]*q]),s=.045*min(1,8*q,5*(1-q))+1e-4,hide=g<0)
    MC.at((3.35-.5*ss(f,90,200),1.0,-1.35),(0,.1*math.sin(a),0))
