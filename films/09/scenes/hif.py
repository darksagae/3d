# how a kidney cell feels oxygen (0-200). first half: oxygen is there, every new HIF (orange) is marked green and goes into the shredder. from 96 the oxygen is gone: HIF survives, enters the nucleus, sits on the DNA, and golden erythropoietin messages leave
exec(open(HERE+'/lib.py').read()); r=R3(6); cl_=lambda t:min(1.,max(0.,t)); ST=lambda t:t*t*(3-2*t)
NZ=-4.35; NR=4.15; nu=F_('nenv',(.52,.34,.66),bump=.3,nscale=6,coat=.3); bk=F_('nbk',(.13,.055,.17),bump=.3,nscale=2,mottled=.3); PA_=math.pi/2+.02; GP=.115
for rr in (NR,NR-.17):
    for a,b in ((PA_+GP,PA_+1.25),(PA_-1.25,PA_-GP)): t=np.linspace(a,b,90); tube(np.column_stack([rr*np.cos(t),0*t-.25,NZ+rr*np.sin(t)]),.055,nu,10)
v,fc=ico(5); inst(data(v*A_([NR-.1,1.1,NR-.1]),fc,bk),(0,1.35,NZ)); PZ=NZ+NR-.09
pm=F_('pore',(.36,.24,.50),bump=.3,nscale=6,coat=.3)
for s in (-1,1): inst(beads([[0,0,.16],[s*.02,0,0],[0,0,-.16],[0,.25,.1],[0,.25,-.1]],[.13,.14,.13,.12,.12],pm),(PA_*0+s*.52-.08,-.25,PZ))
# DNA inside the nucleus, with the place where HIF sits
DO=dna(7.2,.30,5.2); [setattr(o,'location',(0,-.35,-2.35)) for o in DO]
hm=F_('hfa',(.95,.50,.16),bump=.3,nscale=6,coat=.35); hb_=F_('hfb',(.34,.52,.74),bump=.3,nscale=6,coat=.35); HA=blob(hm,9,.27,4,.62); HB_=blob(hb_,9,.25,8,.6); PT=[inst(HB_,(x,-.55,-1.93)) for x in (-1.05,.55)]
tg=F_('vhl',(.24,.66,.34),bump=.25,nscale=6,coat=.35); TG=beads([[0,0,.0],[.12,0,.10],[.22,.02,.22],[.33,0,.33]],[.095,.085,.085,.085],tg,l=2)
# the shredder: a barrel of rings
sh=F_('pro',(.60,.62,.70),bump=.3,nscale=6,coat=.3); sh2=F_('pro2',(.50,.42,.62),bump=.3,nscale=6,coat=.3); BP=A_([1.95,-.05,1.85]); be=empty(BP); be.rotation_euler=(0,.35,0)
for k,(z,R_,m) in enumerate(((.78,.40,sh2),(.45,.47,sh),(.15,.50,sh),(-.15,.50,sh),(-.45,.47,sh),(-.78,.40,sh2))): me=ball(m,3,(.225,.225,.18),b=.05); [inst(me,(R_*math.cos(a+.2*k),R_*math.sin(a+.2*k),z),par=be) for a in np.arange(7)*2*np.pi/7]
RB_=inst(beads([[0,0,0],[.02,0,.36]],[.34,.25],F_('rib',(.56,.44,.36),bump=.5,nscale=9)),(-2.35,.2,2.55)); fr=ball(hm,2,(.055,)*3)
H1=[(inst(HA),inst(TG),t0,[(inst(fr),r.normal(0,1,3)) for _ in range(9)]) for t0 in (-26,6,38)]; H2=[(inst(HA),t0,x) for t0,x in ((84,-1.05),(100,.55))]
o2=O2(.085); OX=[]
for i in range(46): OX.append((inst(o2),A_([r.uniform(-3,3),r.uniform(-.9,.6),r.uniform(.6,5.2)]),r.uniform(0,6,3),r.uniform(0,40)))
OT=[inst(o2) for _ in H1]; em_=glow('epm',(.98,.66,.14),.25); u_=np.linspace(-1,1,26); MS=[(inst(tubed(np.column_stack([.34*u_,.05*np.sin(u_*9),.07*np.sin(u_*7+i)]),.034,em_,8)),134+i*11,[-1.05,.55][i%2],r.uniform(-1,1)) for i in range(8)]
view=std((.4,-12.0,1.5),(0,0,.40),fs=1.6)
P0,P1,P2_,P3=A_([-2.2,-.35,2.35]),A_([-.35,-.5,1.75]),BP+A_([-.42,-.35,1.25]),BP+A_([-.2,.0,.45])
def frame(f):
    gone=lambda t0:ss(f,58+t0,84+t0)
    for o,p,ph,d in OX: k=gone(d*.7); put(o,p+.14*A_([math.sin(f*.05+ph[0]),0,math.cos(f*.045+ph[1])])+A_([0,-.4*k,3.2*k*k]),ph+f*.03,s=(1-k)+1e-3,hide=k>.98)
    for (o,t,t0,FR),ot in zip(H1,OT):
        d=f-t0; a=ST(cl_(d/28.)); b=ST(cl_((d-44)/24.)); c=ST(cl_((d-68)/16.)); p=P0*(1-a)+P1*a; p=p*(1-b)+P2_*b; p=p*(1-c)+P3*c; s=ST(cl_(d/9.))*(1-ST(cl_((d-78)/10.))); w=.05*A_([math.sin(d*.12),0,math.cos(d*.1)])*(1-b); rt=(.02*d,.03*d*(1-b),0); put(o,p+w,rt,s+1e-3,hide=d<0 or s<.01)
        k=ST(cl_((d-30)/9.)); put(t,p+w+A_([.16,-.20,.16])*1.+A_([0,0,1.1])*(1-k),(0,0,0),(k*s)+1e-3,hide=d<30 or s<.01)
        g=ST(cl_((d-16)/13.)); q=A_([.5,-.7,4.9])*(1-g)+(p+w+A_([.14,-.30,.1]))*g; h=ST(cl_((d-31)/5.)); put(ot,q,(d*.06*(1-g),0,.5),(1-h)*ST(cl_((d-16)/3.))+1e-3,hide=d<16 or h>.98)
        for fo_,v in FR: e_=cl_((d-84)/40.); n=v/np.linalg.norm(v); put(fo_,BP+A_([.33,-.1,-.98])+A_([.35*n[0],-.2,-.45+.3*n[2]])*e_*1.6,s=ST(cl_((d-84)/5.))*(1-ST(cl_((e_-.6)/.4)))+1e-3,hide=d<84 or e_>.99)
    for o,t0,x in H2:
        d=f-t0; a=ST(cl_(d/22.)); b=ST(cl_((d-22)/20.)); c=ST(cl_((d-42)/16.)); g=ST(cl_((d-58)/18.)); W0=A_([-.08,-.55,PZ+.75]); W1_=A_([-.08,-.55,PZ-.55]); W2=A_([x+.30,-.72,-1.90]); p=P0*(1-a)+P1*a; p=p*(1-b)+W0*b; p=p*(1-c)+W1_*c; p=p*(1-g)+W2*g; put(o,p,(.02*d*(1-g),.03*d*(1-g),0),ST(cl_(d/9.))+1e-3,hide=d<0)
    for o,t0,x,q in MS:
        d=f-t0; a=ST(cl_(d/20.)); b=ST(cl_((d-20)/16.)); c=cl_((d-36)/44.); A=A_([x+.6,-.7,-2.35]); B=A_([-.08,-.55,PZ-.45]); C=A_([-.08,-.55,PZ+.45]); E=A_([1.2*q-.3,-.6,3.2]); p=A*(1-a)+B*a; p=p*(1-b)+C*b; p=p*(1-c)+E*c; put(o,p,(0,1.4*b*(1-.6*c)+.3*math.sin(d*.05),0),ST(cl_(d/8.))*(1-ST(cl_((c-.86)/.14)))+1e-3,hide=d<0 or c>.99)
