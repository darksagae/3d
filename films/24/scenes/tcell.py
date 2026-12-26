# above: a killer T cell finds a tumour cell and kills it. Below: a tumour cell shows PD-L1 (red), the T cell falls asleep; antibodies (gold) cover the switch and it wakes. 0..240
r=R3(2); collagen(90,(-8,8),(2.0,5),(-6.6,6.6),4); view=std((.6,-13.4,1.2),(0,0,.1),fs=2.)
tm=dict(mem=F_('tm',(.46,.26,.48),bump=.45,nscale=5),cyt=F_('tc',(.68,.46,.64),rough=.55,coat=.1),nucm=F_('tn',(.24,.06,.28),bump=.4,nscale=5,mottled=.4)); gm=F_('gzg',(.95,.42,.18),coat=.5)
def T_(s): return Cell(1.0,s,mem=F_('tk',(.34,.50,.72),bump=.35,nscale=6),cyt=F_('tkc',(.52,.68,.86),rough=.55,coat=.1),nuc=((-.16,.02,.56,.56,0),),nucm=F_('tkn',(.20,.16,.40),bump=.4),l=5,rough=.06)
ZA,ZB=2.35,-2.15; XT=-1.15; TA,TB=Cell(1.35,3,nuc=((-.12,.05,.50,.46,.3),),l=5,rough=.08,**tm),Cell(1.35,8,nuc=((-.12,.05,.50,.46,.9),),l=5,rough=.08,**tm); KA,KB=T_(5),T_(6)
mhc=beads([[0,0,0],[.11,0,0],[.20,0,.06],[.20,0,-.06]],[.055,.06,.075,.075],F_('mhc',(.74,.66,.56),coat=.3),l=2); pep=ball(glow('pep',(1.,.84,.24),1.3),2); tcr=beads([[0,0,0],[-.12,0,0],[-.22,0,.07],[-.22,0,-.07]],[.05,.055,.07,.07],F_('tcr',(.22,.46,.72),coat=.3),l=2)
pdl=beads([[0,0,0],[.12,0,0],[.24,0,.02]],[.06,.075,.10],F_('pdl',(.86,.12,.12),coat=.4),l=3); pd1=beads([[0,0,0],[-.11,0,0],[-.22,0,0]],[.055,.07,.095],F_('pd1',(.44,.28,.74),coat=.4),l=3); ab=beads([[0,0,0],[.0,0,.09],[.0,0,.18],[-.09,0,-.08],[-.17,0,-.16],[.09,0,-.08],[.17,0,-.16]],[.08,.075,.085,.07,.085,.07,.085],F_('ab',(.96,.72,.20),bump=.1,coat=.5),l=2)
def rim(cz,xc,R,sd,n,sp): A=np.linspace(-sp,sp,n); return [(xc+sd*R*math.cos(a),cz+R*math.sin(a),a) for a in A]
MA=[(inst(mhc),inst(pep,s=.055),a) for a in np.linspace(-.9,.9,7)]; MB=[(inst(mhc),inst(pep,s=.055),a) for a in np.linspace(-.8,.8,4)]; PLB=[(inst(pdl),a) for a in np.linspace(-1.0,1.0,7)]; RA=[(inst(tcr),a) for a in np.linspace(-.75,.75,6)]; RBc=[(inst(tcr),a) for a in np.linspace(-.6,.6,4)]; P1=[(inst(pd1),a) for a in np.linspace(-.9,.9,7)]; AB=[(inst(ab),a,r.uniform(),r.uniform(0,6,3)) for a in np.linspace(-.9,.9,7)]
gz=ball(gm,3); hot=ball(glow('gz2',(1.,.40,.16),1.2),2); GR=[(k,inst(gz),inst(hot),r.uniform(0,2*np.pi),r.uniform(.70,.90),r.uniform(),r.uniform(-.45,.45)) for k in (0,1) for _ in range(22)]
FR=[(k,Cell(.42+.12*r.uniform(),30+i+20*k,nuc=((0,0,.42,.38,i),),l=4,mem=tm['mem'],cyt=tm['cyt'],nucm=F_('pyk',(.16,.03,.16),bump=.2)),i*2.4,.25+.85*math.sqrt((i+.5)/11),r.uniform()) for k in (0,1) for i in range(11)]
def place(o,c,R,sd,a,off=0,flip=False,**k): put(o,(c[0]+sd*(R+off)*math.cos(a),c[1],c[2]+(R+off)*math.sin(a)),(0,-sd*a+(0 if not flip else 0),0),**k)
def frame(f):
    for k,(TU,KI,zc,t_in,fire) in enumerate(((TA,KA,ZA,(4,40),52),(TB,KB,ZB,(34,72),204))):
        a=ss(f,*t_in); die=ss(f,fire+16,fire+36); c=A_([XT,0,zc+.03*math.sin(f*.06+k)]); TU.at(c,(0,.05*math.sin(f*.05+k),0),sc=max(1e-3,(1-.22*die)*(1-ss(f,fire+26,fire+42)))); hide(TU.e,f>=fire+42)
        gone=ss(f,120,165) if k==0 else 0; slp=ss(f,92,120)*(1-ss(f,182,200)) if k==1 else 0; kc=A_([XT+1.35+1.0+.36+4.0*(1-a)+.10*slp+4.5*gone,0,zc+(1-a)*.8+(.03*math.sin(f*.08+k) if slp<.5 else 0)-.12*slp]); KI.at(kc,(0,.06*math.sin(f*.06)*(1-slp)+.15*slp,0)); act=ss(f,fire-12,fire+4)*(1-ss(f,fire+36,fire+56)); KI.e.scale=(1+.05*act-.05*slp,1,1+.03*act-.09*slp)
        vis=1-ss(f,fire+10,fire+24)
        for (o,p,an) in (MA if k==0 else MB): place(o,c+A_([0,-.40,0]),1.28,1,an,s=max(1e-3,vis),hide=vis<=0); place(p,c+A_([0,-.40,0]),1.54,1,an,s=.055*vis+1e-3,hide=vis<=0)
        for o,an in (RA if k==0 else RBc): put(o,(kc[0]-.96*math.cos(an),kc[1]-.36,kc[2]+.96*math.sin(an)),(0,an,0))
        if k==1:
            up=ss(f,60,92)
            for i,(o,an) in enumerate(PLB): place(o,c+A_([0,-.46,0]),1.26,1,an,s=max(1e-3,1.15*up*vis),hide=up*vis<=0)
            for o,an in P1: put(o,(kc[0]-.95*math.cos(an),kc[1]-.44,kc[2]+.95*math.sin(an)+.06),(0,an,0),s=1.1)
            for i,(o,an,u,rt) in enumerate(AB): g=ss(f,138+16*u,166+16*u); tg=A_([kc[0]-1.22*math.cos(an),-.66,kc[2]+1.22*math.sin(an)+.06]); s0=tg+A_([1.2+1.5*u,-.6,4.6+1.2*u]); put(o,s0+(tg-s0)*g+A_([.15*math.sin(g*6+u*5),0,0])*(1-g),rt*(1-g)+A_([0,1.57+an,0])*g,s=1.05,hide=g<=0)
        for kk,o,h,ph,q,u,yy in GR:
            if kk!=k: continue
            gather=ss(f,fire-22,fire-2); t0=fire+14*u; fl=ss(f,t0,t0+12); home=kc+A_([q*.80*math.cos(ph),-.40,q*.80*math.sin(ph)]); near=kc+A_([-.72,-.42,yy]); p=home+(near-home)*gather; put(o,p,s=.075*(1-fl)+1e-3,hide=fl>=1); tgt=c+A_([.55-.7*u,-.62,yy*1.2]); put(h,near+(tgt-near)*fl,s=.055*(1-ss(f,t0+16,t0+30))+1e-3,hide=fl<=0 or f>=t0+30)
        for kk,cc,an,q,u in FR:
            if kk!=k: continue
            g=ss(f,fire+20+8*u,fire+36+6*u); dr=ss(f,fire+36,fire+130); q_=q*(.75+.25*g+.30*dr); cc.at(c+A_([q_*math.cos(an),-.2*u,q_*math.sin(an)]),(0,u*6+f*.006,0),sc=max(1e-3,g*(1-.45*dr))); hide(cc.e,g<=.02)
