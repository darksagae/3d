# a clotting factor in the liver: an enzyme with vitamin K adds small claws. 0-70. Calcium sits in the claws and holds it on the membrane. 70-120. A second one without claws floats past. 85-160
exec(open(HERE+'/lib2.py').read()); r=R3(5); view=std((.3,-13.4,1.6),(0,0,-.35),fs=2.8); M=Mem(col=(.80,.50,.42)); M.go(lambda x,y:-2.35+0*x); fm=F_('fac',(.46,.58,.80),bump=.3,nscale=6,coat=.4); tl=F_('fact',(.62,.72,.88),bump=.2,coat=.4)
def factor():
    e=empty(); q=R3(4); P=np.vstack([fib(16)*A_([.62,.5,.52])+A_([0,0,.95]),A_([[0,0,.30],[.05,0,.05]])]); inst(beads(P,np.r_[q.uniform(.26,.34,16),.20,.18],fm,l=3),par=e); Q=A_([[-.95+.21*i,0,-.18-.10*math.sin(i*.9)] for i in range(10)]); inst(beads(Q,.135,tl,l=2),par=e); return e,Q
A,QA=factor(); B,QB=factor(); cm=F_('claw',(.90,.34,.30),coat=.5); cl=beads(A_([[0,0,-.05],[-.06,0,-.15],[.06,0,-.15],[-.075,0,-.22],[.075,0,-.22]]),A_([.05,.045,.045,.042,.042]),cm,l=2); CL=[inst(cl,tuple(q+A_([0,-.03,-.10])),par=A) for q in QA[:9]]
en=Jaw(F_('ggcx',(.58,.40,.66),bump=.3,nscale=6,coat=.35),.85,3); vk=beads(A_([[-.30,0,0],[-.18,0,.10],[-.18,0,-.10],[-.04,0,.05],[-.04,0,-.05],[.10,0,.02],[.22,0,-.03],[.34,0,.02],[.46,0,-.03]]),A_([.085]*5+[.055]*4),F_('vk',(.98,.80,.22),coat=.6),l=2); VK=[(inst(vk),i/5.,r.uniform(0,6)) for i in range(5)]
ca=ball(F_('ca',(.97,.95,.88),rough=.2,coat=.8,mottled=.04),3); CA=[(inst(ca),r.uniform(-3.6,3.6),r.uniform(-1.9,3.2),r.uniform(0,6,2),i) for i in range(34)]; RB=LoopRed(3,(-6,6),(1.6,2.8),(1.0,3.6),.7,160,9)
def frame(f):
    RB.go(f); up=ss(f,66,86); dn=ss(f,86,112); pa=A_([.25,-.9,1.10+.05*math.sin(f*.1)])*(1-dn)+A_([-.35,-.95,-1.55])*dn; put(A,pa,(0,.10*math.sin(f*.07)*(1-dn),0)); k=min(max((f-10)/54.,0),1)
    for i,o in enumerate(CL): o.scale=(ss(k,i/9.,i/9.+.09)+1e-3,)*3
    j=min(8.,k*9); xj=QA[0][0]+.21*j; bite=.5+.5*math.sin(f*1.05) if 8<f<66 else 0; en.at(pa+A_([xj,-.10,-.78-1.4*up]) if f<90 else (0,0,-30),(0,-np.pi/2,0),bite,sc=1-ss(f,72,86)+1e-3)
    for o,u,ph in VK: q=f/34.+u; kk=q%1; put(o,A_([-3.8+(3.8+pa[0]+xj)*kk,-1.1,-1.1+1.2*kk*(1-kk)+.55*kk]),(0,ph+3*kk,0),s=min(1,7*kk,7*(1-kk))*(1-ss(f,54,68))+1e-3)
    for o,x,z,ph,i in CA:
        p=A_([x+.12*math.sin(f*.05+ph[0]),-.8,z+.12*math.cos(f*.045+ph[1])])
        if i<9: g=ss(f,66+1.5*i,82+1.5*i); p=p*(1-g)+(pa+QA[i]+A_([0,-.05,-.34]))*g
        put(o,p,s=.095)
    kb=ss(f,84,96); xb=4.9-9.6*max(0,(f-84)/76.); put(B,(xb,-.7,1.55-.55*math.sin(np.pi*min(1,max(0,(f-84)/76.)))),(0,.35*math.sin(f*.06),0),s=.95,hide=f<84)
