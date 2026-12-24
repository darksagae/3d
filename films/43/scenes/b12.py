# last part of the ileum. B12 (deep red) alone slips off the receptor (0-40); with intrinsic factor (gold) it fits, the wall folds in and takes it (40-150). Bile salts (green) are taken back at the sides all the time. 0..200
exec(open(HERE+'/lib.py').read()); r=R3(6); view=std((.5,-12.6,2.2),(0,0,-.40),fs=2.6); M_=Mem(x=(-5.4,5.5),h=.155,r=.080,col=(.86,.52,.42)); RB=.86; HX=.0; HY=-1.0; ZC=.62
bm=F_('b12',(.72,.05,.12),coat=.6,bump=.1); B=lambda s=1.:beads(A_([[.0,0,0]]+[[.15*math.cos(a),0,.15*math.sin(a)] for a in np.arange(4)*np.pi/2+.4]+[[.10,.14,-.05],[.0,.24,-.10]])*s,A_([.10,.095,.095,.095,.095,.07,.07])*s,bm,l=3)
im=F_('if',(.92,.68,.22),bump=.3,nscale=6,coat=.4); q=np.linspace(.75,5.53,9); IF=beads(np.column_stack([.33*np.sin(q),0*q+.03,.33*np.cos(q)]),.15,im)
rm=F_('cub',(.34,.44,.78),bump=.3,nscale=6,coat=.35); RC=beads(A_([[0,0,-.55],[0,0,-.30],[0,0,-.02],[-.12,0,.16],[-.30,0,.28],[-.38,0,.46],[.12,0,.16],[.30,0,.28],[.38,0,.46]]),[.14,.13,.14,.13,.13,.12,.13,.13,.12],rm)
b0=inst(B()); CX=[]     # lone B12, and three complexes
for i in range(3): e=empty(); inst(IF,par=e,r=(0,np.pi,0)); inst(B(),par=e); CX.append(e)
REC=[(inst(RC),x,y) for x,y in ((0.,-1.0),(-.62,-.75),(.62,-.78),(2.6,.6),(-2.7,.9),(.9,1.9))]
hm=ball(F_('hd(0.86, 0.52, 0.42)',(.86,.52,.42),rough=.38,bump=.12,nscale=8,mottled=.12,coat=.25),2); VE=[(inst(hm),d,u) for d,u in zip(fib(420),R3(5).uniform(0,1,420)) if d[1]>-.30]
tm=F_('asbt',(.46,.62,.40),bump=.3,coat=.35); tr=beads([[.15*math.cos(a),.15*math.sin(a),z] for a in np.arange(7)*2*np.pi/7 for z in (-.44,-.22,0,.12)],.085,tm); BT=[(inst(tr),x,y) for x,y in ((-2.35,-1.0),(2.35,-1.0),(-3.7,.4))]; bs=bilesalt(1.); BS=[(inst(bs),i,u) for i in range(3) for u in (0,.25,.5,.75)]
mi=[inst(ball(F_('mit',(.56,.20,.18)),4,(.62,.34,.32),b=.06,fr=6,seed=i),p,(0,a,0)) for i,(p,a) in enumerate((((-2.5,1.2,-3.1),.3),((2.6,.9,-2.8),-.5),((1.9,1.3,-5.),.2),((-2.1,.8,-5.3),-.3)))]
def frame(f):
    w=ss(f,66,112); pin=ss(f,106,118); dn=ss(f,112,150); cz=ZC-1.95*w-.7*dn
    a=ss(f,2,18); o=ss(f,24,42); put(b0,A_([-1.8,-1.3,3.6])*(1-a)+A_([-.02,-1.15,.62])*a+A_([-2.4,-.4,1.6])*o+A_([0,0,.10*math.sin(f*.5)*(1-o)*a]),(0,3*a-2*o,0),s=1.35,hide=o>.99)
    c=A_([HX,HY,cz])
    for i,e in enumerate(CX):
        a=ss(f,30+6*i,62+3*i); off=A_([[0,-.08,.02],[-.42,.28,.10],[.42,.25,.10]][i]); st=A_([[.6,-1.4,4.4],[-3.6,-.9,3.6],[2.8,-.9,3.6]][i]); g=ss(f,152+4*i,190+3*i); p=st*(1-a)+(c+off+A_([0,0,-.12]))*a+A_([[0,-.2,-1.3],[-1.1,-.3,-.9],[1.1,-.3,-1.0]][i])*g; put(e,p,(0,(1-a)*2.5+g*1.2,0),s=1.12)
    def zf(x,y):
        q=np.sqrt((x-HX)**2+(y-HY)**2); z=0*x; dep=max(0,RB-cz)*(1-pin) if w>0 else 0
        if dep<=.25: return z,np.zeros((len(x),2))
        a0=min(np.pi*.93,math.acos(max(-1,min(1,cz/RB))) if abs(cz)<RB else np.pi*.93); A=a0*(q/1.45); ins=q<1.45; rr=RB*np.sin(A); zz=cz-RB*np.cos(A); rim=RB*math.sin(a0); zt=min(0,cz-RB*math.cos(a0)); u=(q-1.45)/1.05; out=(q>=1.45)&(q<2.5); rn=np.where(ins,rr,np.where(out,rim+(2.5-rim)*u,q)); z=np.where(ins,zz,np.where(out,zt*(1-sm(u)),0)); k=np.where(q>1e-6,rn/np.maximum(q,1e-6),1); g=ss(f,66,74); k=1+(k-1)*g; return z*g*(1-pin),np.column_stack([(x-HX)*(k-1),(y-HY)*(k-1)])*(1-pin)
    M_.go(zf,lambda x,y,q:(np.sqrt((x-HX)**2+(y-HY)**2)<1.4)&(f>=106)&(f<112+10*q[:,1]))
    for o,d,u in VE: k=ss(f,104,108)*(1-ss(f,140+16*u,148+16*u)); put(o,c+d*RB,s=.085*k+1e-4,hide=k<=.01)
    for i,(o,x,y) in enumerate(REC):
        if i<3:
            z,D=zf(A_([x]),A_([y])); g=ss(f,104,112); base=A_([x+D[0,0],y+D[0,1],z[0]]); vs=c+A_([[0,-.1,-.62],[-.60,.1,-.35],[.60,.1,-.35]][i]); put(o,(base if f<106 else vs)-A_([0,0,.0]),(0,(0,.55,-.55)[i]*w,0),s=1-.75*0,hide=f>=150) 
            if f>=136: put(o,vs,(0,(0,.55,-.55)[i],0),s=max(1-ss(f,136,150),1e-3),hide=f>=150)
            back=ss(f,150,172); 
            if f>=150: put(o,(x,y,0),(0,0,0),s=max(back,1e-3),hide=back<=.01)
        else: put(o,(x,y,0))
    for o,i,u in BS: k=(f/50.+u)%1; _,x,y=BT[i]; put(o,(x+.3*(1-k)*math.sin(7*u+4*k),y-.16,2.1-4.4*k),(0,np.pi/2+.4*math.sin(6*k),0),s=min(1,6*k,6*(1-k))+1e-3)
    for o,x,y in BT: put(o,(x,y,0))
