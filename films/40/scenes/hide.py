# inside the macrophage. 0..119 loop: rods sit in their bubble, lysosomes come near and are sent away; 120..205 the rods multiply slowly; 205..240 the cell tears and spills them
exec(open(HERE+'/lib.py').read()); r=R3(8); R=2.72; C0=A_([0,0,.55]); lg=((F_('mg',(.52,.30,.50)),46,.016,.034),)
C=Cell(R,3,mem=F_('mc',(.60,.34,.52),bump=.4,nscale=5),cyt=F_('cy',(.78,.55,.63),rough=.55,bump=.3,coat=.1,nscale=3),nuc=((-.46,-.42,.34,.27,.4),),gran=lg,feet=(((.8,-.1,.6),.16,.05),((-.7,0,.7),.14,.05),((.6,0,-.8),.14,.05)),l=6); C.at(C0); YC=C.cut
bk=obj(A_([[-12,5,-14],[12,5,-14],[12,5,14],[-12,5,14]],float),A_([[0,1,2,3]]),F_('bk',(.46,.19,.18),bump=.6,nscale=1.2,mottled=.4,coat=0,rough=.9))
# the bubble: a bowl sunk into the cut face, with a bright rim
PC=C0+A_([.42,YC-.16,.38]); v,f_=ico(5); k=v[:,1]>-.02; bw=F_('bow',(.98,.84,.60),bump=.25,nscale=4,coat=.6,mottled=.12); nr_=26; U_=np.linspace(0,1,nr_); A3=np.linspace(0,2*np.pi,121); Ug,Ag=np.meshgrid(U_,A3,indexing='ij'); d3=np.column_stack([np.cos(Ag.ravel()),0*Ag.ravel(),np.sin(Ag.ravel())]); b0=d3*(1+.04*nz(d3,3,4))[:,None]*Ug.ravel()[:,None]; b0[:,1]=-.03+.05*(1-Ug.ravel()**2); BW=obj(b0,grid(nr_,121)[:,::-1],bw); an=np.linspace(0,2*np.pi,121); rv=np.column_stack([np.cos(an),0*an-.02,np.sin(an)]); rv=rv*(1+.04*nz(rv/np.linalg.norm(rv,axis=1)[:,None],3,4))[:,None]; b9=np.linspace(0,2*np.pi,9); RI=obj(np.zeros((121*9,3)),grid(121,9),F_('ri',(.98,.88,.70),coat=.5))
# lysosomes: dark bags with enzymes
lm=F_('lys',(.30,.10,.34),bump=.35,nscale=5,coat=.5); ld=ball(F_('enz',(.95,.70,.20),coat=.4),2,(.045,)*3); LY=[]
for i,(a,d) in enumerate(((.5,1.75),(1.55,1.7),(2.6,1.8),(3.75,1.75),(5.3,1.8),(6.0,1.85),(4.5,1.95))):
    e=empty(); inst(ball(lm,4,(.27,.15,.25),b=.06,seed=i),par=e); [inst(ld,(.17*q*math.cos(t),-.14,.16*q*math.sin(t)),par=e) for q,t in zip(r.uniform(.2,1,9),r.uniform(0,6.28,9))]; LY.append((e,a,d,i*17.))
sg=ball(glow('sig',(1.,.36,.52),.5),2,(.036,)*3); SG=[(inst(sg),r.uniform(0,6.28),r.uniform(),r.uniform(0,6.28)) for _ in range(54)]
# rods: positions on a loose bundle; each generation comes from a mother
RP=[(A_([-.10,-.10,.12]),.25,-99,None),(A_([.14,-.14,-.10]),-.55,-99,None),(A_([.02,-.05,-.36]),.9,-99,None)]
gen=[(124,3),(150,6),(176,12)]; k_=3
for t0,n in gen:
    base=list(range(len(RP)))[:n]
    for b in base: q=r.normal(0,1,3); q[1]=0; q/=np.linalg.norm(q); g=len(RP); RP.append((None,r.uniform(-1.5,1.5),t0+r.uniform(0,10),b,q,r.uniform(.30,.52)))
ro=tbrod(.30,.052,.05); RO=[inst(ro) for _ in RP]; FR=r.normal(0,1,(len(RP),3)); view=std((.4,-12.6,1.8),(0,0,.45),fs=20.)
FG=[(inst(blob(F_('frg',(.74,.50,.60),bump=.4),7,.16,i,sp=.7)),r.uniform(0,6.28),r.uniform(2.3,3.4),r.uniform(206,214)) for i in range(26)]
def frame(f):
    cy=2*np.pi*f/60.; gr=ss(f,120,200); br=ss(f,205,226); W=.86+.62*gr
    def tear(V): n=np.linalg.norm(V,axis=1)[:,None]+1e-6; d=V/n; a=np.arctan2(d[:,2],d[:,0]); g=sum(np.exp(-((np.angle(np.exp(1j*(a-t))))/.17)**2) for t in (.55,1.5,2.35,3.3,4.2,5.05,5.85)); return V*(1+.05*gr+.012*np.sin(cy+a*2)-br*(.16+.40*g*np.clip(n[:,0]/R-.35,0,1)))[:,None]
    C.deform(lambda V:tear(V))
    pp=PC+A_([.03*math.sin(cy),0,.03*math.cos(cy)]); rad=W*(1-.97*ss(f,205,220)); setv(BW,b0*A_([rad,1,rad])+pp); q=rv*A_([rad,1,rad]); BW.hide_render=RI.hide_render=f>=220; setv(RI,(q[:,None]+pp+(.040*(1-.9*br))*(np.cos(b9)[None,:,None]*rv[:,None]+np.sin(b9)[None,:,None]*A_([0,1,0])[None,None])).reshape(-1,3))
    for e,a,d,ph in LY: k=(.5-.5*math.cos(2*np.pi*(f+ph)/60.))**1.5; near=W+.36; D=(d+.42*gr)*(1-k)+(near+.02)*k; a2=a+.10*math.sin(cy+ph); D=min(D,2.25)+2.2*br; put(e,A_([PC[0]+D*math.cos(a2)*(1-.0),PC[1]-.05,PC[2]+D*math.sin(a2)*.94]),(0,.3*math.sin(cy+ph),0)); hide(e,abs(e.location.x-C0[0])>3.6*(1+br))
    for o,a,u,ph in SG: k=(u+f/60.)%1; d=.25+(W+.42)*k; put(o,PC+A_([d*math.cos(a+.3*math.sin(k*4+ph)),-.16,d*math.sin(a+.3*math.sin(k*4+ph))]),s=max(min(k*6,(1-k)*5,1)*(1-br),1e-3))
    Q=[]
    for i,(o,h) in enumerate(zip(RO,RP)):
        if h[0] is not None: p=h[0]*(1+.9*gr); s=1.
        else: u=ss(f,h[2],h[2]+26); m=Q[h[3]]; p=m+h[4]*h[5]*u*(1+.25*gr); s=.35+.65*u; n=math.hypot(p[0],p[2]); lim=W*.80; p=p*A_([min(1,lim/(n+1e-6)),1,min(1,lim/(n+1e-6))]) if n>lim else p
        Q.append(p); sp=br*A_([p[0],0,p[2]])*2.0+br*FR[i]*A_([.5,.1,.5]); put(o,PC+p+sp+A_([.015*math.sin(cy+i),-.10-.004*i,.015*math.cos(cy+i*2)]),(0,h[1]+.06*math.sin(cy+i)+br*FR[i][1],0),s=s,hide=h[0] is None and f<h[2])
    for o,a,d,t0 in FG: u=ss(f,t0,t0+30); put(o,C0+A_([math.cos(a),0,math.sin(a)])*(1.9+(d-1.6)*u)+A_([0,YC,0]),(a+u*2,u,0),s=max(min(1,(f-t0)/6.),1e-3),hide=f<=t0)
