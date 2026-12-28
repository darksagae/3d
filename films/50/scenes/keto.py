# no insulin: the fat cell empties, fatty acids go to a liver cell, its mitochondrion cuts them, ketones fill the blood. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(7)
AD=Cell(1.75,3,mem=F_('adm',(.90,.62,.34),bump=.25),cyt=F_('adc',(.99,.84,.42),rough=.25,bump=.12,coat=.4),nuc=(),rough=.02); an=inst(ball(F_('nu',(.34,.12,.30)),3,(.13,.10,.42)),(0,0,0)); AP=A_([-1.45,.3,3.45])
HC=Cell(2.35,6,mem=F_('hm',(.66,.30,.22),bump=.4,nscale=4),cyt=F_('hc',(.90,.60,.48),rough=.55,bump=.25,coat=.1),nuc=((-.52,.30,.25,.24,0),),gran=(),rough=.03); HP=A_([.35,.1,-.35]); HC.at(HP); YF=HP[1]+HC.cut
MS=[(mito(1.12,.54,1),A_([.55,YF-.10,-.35]),-.18),(mito(.62,.29,2),A_([-.75,YF-.05,-1.45]),.5),(mito(.55,.26,3),A_([1.35,YF-.05,.95]),.4),(mito(.5,.24,4),A_([-1.35,YF-.05,-.65]),1.2)]
for m,p,a in MS: m.location=p; m.rotation_euler=(0,a,0)
T=Tube(x=(-6,6),z=-3.55,y=-.35,wall=.10,n=2,Rc=.42,seed=2,sp=3.4,q=.45)
fm=fattyd(.055); FA=[(inst(fm),r.uniform(),r.normal(0,1,3),r.choice(4,p=[.52,.16,.16,.16])) for _ in range(44)]; km=ketd(.062); K_=[(inst(km),r.uniform(),r.normal(0,1,3),r.choice(4,p=[.52,.16,.16,.16])) for _ in range(90)]
tube(A_([AP+[.35,-.2,-1.2],AP+[.75,-1.0,-1.55],AP+[1.15,-1.05,-1.95],AP+[1.35,-.8,-2.5]]),.27,see('cw',(.86,.24,.20),.30,coat=.4),20)
view=std((.5,-13.4,1.2),(.05,0,.25),fs=3.); rate=lambda b:.10+.90*ss(b,16,80)
def frame(f):
    T.set(lambda x:.95+.04*np.sin(x*1.1),f,T=50); g=1-.36*ss(f,30,200); AD.at(AP,sc=g); an.location=AP+A_([-1.70*g,-.62*g,.1]); 
    for i,(o,u,v,m) in enumerate(FA):
        k=(f/84.+u)%1; b=f-84*k; on=b>-84 and (i*.618)%1<rate(b); a=AP+A_([.7*g*v[0]*.7,-.75*g-.12,.6*g*v[2]*.7]); e_=AP+A_([.9*g+.25*v[1]*.4,-1.0,-1.55*g]); t_=MS[m][1]+A_([.28*v[0]*(1 if m==0 else .5),-.22,.12*v[2]]); q=ss(k,0,.36); z=ss(k,.36,.92); p=(a*(1-q)+e_*q)*(1-z)+t_*z+A_([0,-.25*math.sin(np.pi*z),0]); put(o,p,(0,v[0]*2+f*.03,v[1]),s=ss(k,0,.08)*(1-.98*ss(k,.90,1))+1e-3,hide=not on)
    for i,(o,u,v,m) in enumerate(K_):
        k=(f/96.+u)%1; b=f-96*k; on=(i*.618)%1<rate(b-30)*(1 if b>10 else 0); a=MS[m][1]+A_([.4*v[0]*(1 if m==0 else .5),-.25,.18*v[2]]); e_=A_([a[0]*.7+.5*v[1],-1.3,-3.50+.36*np.clip(v[2],-1.4,1.4)]); q=ss(k,.0,.60); p=a*(1-q)+e_*q+A_([5.6*max(0,k-.5)**1.3,-.15*math.sin(np.pi*q),0]); put(o,p,v+f*.05,s=ss(k,0,.10)+1e-3,hide=not on)
