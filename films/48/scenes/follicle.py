# one follicle cut open, with its capillaries. no MODE 0..240: iodide goes in (0-130), hormone comes back and leaves (125-240). MODE=graves 0..240: antibodies hold the TSH receptor (0-60), cells tall, pool eaten, hormone pours out; 130-240 carbimazole blocks the peroxidase, store runs down
exec(open(HERE+'/lib.py').read()); GR=os.environ.get('MODE')=='graves'; r=R3(8); CZ=.75; R0=2.36; F=Fol((0,0,CZ),R0,20,seed=3); HV=lambda f:.62+(.46*ss(f,45,115)*(1-.55*ss(f,185,239)) if GR else 0.)
for i,(x,z,R) in enumerate(((-3.55,4.7,1.7),(3.7,4.9,1.8),(.1,5.75,1.6),(-3.6,-3.5,1.8),(3.65,-3.35,1.7),(.1,-4.35,1.55))): g=Fol((x,.6,z),R,14,seed=20+i,l=4,ph=.2*i); g.set(.46)
cw=see('fcw',(.84,.20,.16),.25,rough=.3,coat=.4); PA=[]
def arc(a0,a1,R=2.86): a=np.linspace(a0,a1,120); return np.column_stack([R*np.cos(a),0*a-.05,CZ+R*np.sin(a)])
WA=[(np.radians(125),np.radians(236)),(np.radians(55),np.radians(-56))]
for a,b in WA: P=arc(a,b); d0,d1=P[0]-P[4],P[-1]-P[-5]; P=np.vstack([P[0]+d0*np.linspace(26,1,24)[:,None],P,P[-1]+d1*np.linspace(1,26,24)[:,None]]); PA.append(P); tube(P,.27,cw,20)
rb=rbcd(.215); RB=[(inst(rb),w,u,r.uniform(0,6,3)) for w in (0,1) for u in np.arange(9)/9]
def on(P,u): x=np.clip(u,0,1)*(len(P)-1); i=min(int(x),len(P)-2); return P[i]+(P[i+1]-P[i])*(x-i)
ACT=[i for i in range(20) if any(abs((F.th[i]-t+np.pi)%(2*np.pi)-np.pi)<.95 for t in (np.pi,0))]
nis=F_('nis',(.18,.44,.70),coat=.35); tpo=F_('tpo',(.22,.58,.46),coat=.35); rcm=F_('tsr',(.60,.42,.80),coat=.35); nd=beads([[s*.09,0,z] for s in (-1,1) for z in (-.09,.09)],.075,nis); td=blob(tpo,6,.13,2); rd=beads([[0,0,-.10],[0,0,.03],[-.07,0,.13],[.07,0,.13],[-.10,0,.23],[.10,0,.23]],.062,rcm)
def pol(a,rr,y=-.55): return A_([rr*math.cos(a),y,CZ+rr*math.sin(a)])
NI=[(inst(nd,pol(F.th[i]+.05,R0-.02),(0,np.pi/2-F.th[i],0)),i) for i in ACT]; TP=[(inst(td),i) for i in ACT]; TR=[(inst(rd,pol(F.th[i]-.10,R0+.04),(0,np.pi/2-F.th[i],0)),i) for i in ACT]
im=iod(.05); IO=[(inst(im),ACT[k%len(ACT)],r.uniform(),r.normal(0,1,3)) for k in range(70 if GR else 60)]; tg=F_('tgl',(.99,.88,.62),coat=.3); tgd=beads(A_([[-1.6,0,.2],[-.8,0,-.3],[0,0,.25],[.8,0,-.25],[1.6,0,.2]])*.12,.085,tg)
TG=[]; 
for k in range(26): a=r.uniform(0,2*np.pi); q=r.uniform(.02,1)**.5*1.42; e=empty((q*math.cos(a),-.52,CZ+q*math.sin(a))); inst(tgd,par=e); B=[inst(im,A_([x,-.07,z])*1.,s=.9,par=e) for x,z in ((-.19,.11),(-.02,-.12),(.10,.13),(.20,-.10))]; TG.append((e,B,r.uniform(0,6),q,a,r.uniform()))
h4,h3=hormd(4,.05),hormd(3,.05); HO=[(horm(h3 if k%6==5 else h4),ACT[(k*7)%len(ACT)],r.uniform(),r.normal(0,1,3)) for k in range(64 if GR else 34)]
dr=ball(F_('drp',(.99,.74,.30),rough=.2,coat=.6),3,(.10,)*3); DR=[(inst(dr),ACT[(k*5)%len(ACT)],r.uniform()) for k in range(26)]
ab=F_('igg',(.92,.34,.26),coat=.35); AB=[(igg(ab,.42),i,r.normal(0,1,3)) for i in ACT] if GR else []; cb=blob(F_('cbz',(.70,.86,.20),coat=.4),5,.115,8); CB=[(inst(cb),i,r.uniform(-1,1,3)) for i in ACT] if GR else []
view=std((.5,-13.0,1.9),(.0,0,.55),fs=2.6)
inr=lambda b:(.75+.25*ss(b,60,110)) if GR else ss(b,4,40)*(1-.75*ss(b,140,185)); outr=lambda b:(.18+.82*ss(b,50,105))*(1-.80*ss(b,186,236)) if GR else ss(b,122,165); blk=lambda b:ss(b,152,166) if GR else 0
def frame(f):
    h=HV(f); sc=ss(f,60,120)*(1-.6*ss(f,185,239)) if GR else 0; F.set(h,sc)
    for o,w,u,rt in RB: k=(u+f/170.)%1; put(o,on(PA[w],k),rt+k*9)
    for o,i in TP: put(o,pol(F.th[i],R0-h*.97),(f*.0,0,i))
    for o,i,u,v in IO:
        T=100.; k=(f/T+u)%1; b=f-T*k; vis=((u*7.7+i*.31)%1)<inr(b); w=0 if math.cos(F.th[i])<0 else 1; blocked=blk(b+T*.62)>.5; P=PA[w]; a=F.th[i]+.05; j=np.argmin(np.linalg.norm(P-pol(a,2.86,-.05),axis=1))/(len(P)-1); s_=1.
        if k<.34: p=on(P,j-.55*(1-k/.34))+.12*v*A_([1,.5,1])*.8
        elif k<.62: q=(k-.34)/.28; p=pol(a+(F.th[i]-a)*q,(2.80)*(1-q)+(R0-h*.93)*q,-.62)
        elif blocked: p=pol(F.th[i]+.10*v[0],R0-h*(.80-.25*abs(v[1])*.5),-.62); s_=1-ss(k,.9,1)
        else: q=ss(k,.62,1); p=pol(F.th[i]*(1)+.25*v[0]*q,(R0-h*.93)*(1-q)+(.7+.35*v[1]*.5)*q,-.62); s_=1-ss(k,.88,1)
        put(o,p,s=s_+1e-3,hide=not vis or f<0)
    fill=(1-.45*ss(f,186,239)) if GR else ss(f,20,125)*(1-.2*ss(f,150,239))
    for n,(e,B,ph,q,a,u) in enumerate(TG):
        rm=(R0-h)/1.74; e.location=(q*rm*math.cos(a)+.04*math.sin(f*.05+ph),-.52,CZ+q*rm*math.sin(a)+.04*math.cos(f*.06+ph)); e.rotation_euler=(0,ph+.25*math.sin(f*.04+ph),0); g=1 if not GR else 1-ss(f,186+45*u,200+45*u)*(1 if u<.55 else 0); e.scale=(max(g,1e-3),)*3
        for j,b in enumerate(B): z=(fill*4.6-j-.6*u); put(b,s=max(1e-3,min(1,z)),hide=z<=0 or g<.02)
    for o,i,u in DR:
        T=64.; k=(f/T+u)%1; b=f-T*k; vis=(i*.37+u*3.1)%1<outr(b+20); q=ss(k,.05,.8); put(o,pol(F.th[i]-.07,(R0-h*1.08)*(1-q)+(R0-h*.42)*q,-.60),s=ss(k,0,.15)*(1-ss(k,.75,1))+1e-3,hide=not vis or (not GR and f<100))
    for o,i,u,v in HO:
        T=84.; k=(f/T+u)%1; b=f-T*k; vis=(i*.61+u*5.3)%1<outr(b); w=0 if math.cos(F.th[i])<0 else 1; P=PA[w]; a=F.th[i]-.06; j=np.argmin(np.linalg.norm(P-pol(a,2.86,-.05),axis=1))/(len(P)-1); q=ss(k,0,.42); p=pol(a,(R0-h*.42)*(1-q)+2.82*q,-.62+.3*q) if k<.42 else on(P,j+.72*((k-.42)/.58))+A_([.08*v[0],-.30,.08*v[2]]); put(o,p,(0,v[0]*3+f*.04,0),s=ss(k,0,.08)+1e-3); hide(o,not vis or (not GR and f<100) or (j+.72*(k-.42)/.58)>.995)
    for o,i,v in AB: t0=2+(i*7%11)*3.; u=ss(f,t0,t0+34); a=F.th[i]-.10; w=1 if math.cos(a)>0 else -1; p1=pol(a,R0+.40,-.62); p0=A_([w*3.9,-1.2,CZ+3.*math.sin(a)+.6*v[0]]); an=np.pi/2-a; put(o,p0*(1-u)+p1*u,(0,an+(1-u)*v[1]*2,0))
    for o,i,v in CB: t0=134+(i*5%9)*2.; u=ss(f,t0,t0+26); w=1 if math.cos(F.th[i])>0 else -1; put(o,A_([w*4.2,-1.1,CZ+2.4*v[0]])*(1-u)+pol(F.th[i],R0-h*1.0,-.72)*u,(f*.05*(1-u),0,i),hide=f<t0)
