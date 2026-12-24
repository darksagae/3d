# marrow test at the back of the hip bone, tissue cut open: the needle passes skin, fat, muscle and hard bone (0-52), liquid marrow is drawn up (58-108), then a thin core of bone is cut (112-150) and lifted out (156-200)
exec(open(HERE+'/lib.py').read()); r=R3(5); ZS=3.55; Y0=-1.3; dF,dM,dB,dR=.32,1.55,2.55,3.05; X0=.0
def layers(x,z,d):
    P=np.column_stack([x,z]); n=nz(P,3,3); n2=nz(P,9,4); d=d+.05*np.sin(x*1.3)*(d>.1); c=np.tile(A_([.60,.36,.26]),(len(x),1)); c=paint(c,d>.07,(.86,.62,.52)); c=c*(1+.04*n2)[:,None]
    fat=A_([.95,.80,.46])*(1+.05*n[:,None]); lob=np.abs(np.sin(x*4+1.3*n))*np.abs(np.sin(z*5+1.1*n2)); c=paint(c,d>dF,fat); c=paint(c,(d>dF)*(lob<.10)*.7,(.86,.62,.36)); mus=A_([.62,.17,.15])*(1+.10*np.sin(z*30+1.5*n)[:,None]); c=paint(c,d>dM,mus); c=paint(c,(d>dM)*(np.abs(d-dM)<.045),(.90,.80,.74))
    c=paint(c,d>dB,A_([.93,.85,.70])*(1+.035*np.sin(z*34+n))[:,None]); wv=.55*n; t=np.minimum(np.abs(np.sin(x*2.6+z*1.1+wv)),np.abs(np.sin(z*2.9-x*.8+1.2*wv+1))); red=A_([.56,.07,.06])*(1+.14*n2)[:,None]; red=paint(red,(nz(P,7,9)>1.15)*.8,(.92,.72,.34)); sp=red*(1-sm((.30-t)/.12)[:,None])+A_([.93,.83,.64])[None]*sm((.30-t)/.12)[:,None]; c=paint(c,d>dR,sp); return c
BASE=[None]
def colf(x,z,d): BASE[0]=(x,z,layers(x,z,d)); return BASE[0][2]
topc=lambda x,y,z:np.tile(A_([.46,.25,.17]),(len(x),1))*(1+.05*nz(np.column_stack([x,y]),6,2))[:,None]
O1,O2_=section((-6.3,6.3),lambda x,y:ZS+.04*np.sin(x*.9)+.02*np.sin(y*2),-7.5,colf,y=Y0,topf=topc,nx=620,nz_=560)
stl=F_('steel',(.66,.68,.72),rough=.22,bump=.02,mottled=.02,coat=.6); stl.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=1.; RO,RI,LN=.27,.215,9.5
a=np.linspace(-.10*np.pi,1.10*np.pi,40); z=np.linspace(0,LN,30); A,Z=np.meshgrid(a,z,indexing='ij'); bev=lambda A:.30*(1-np.sin(A).clip(0,1))*0
ne=empty(); G=grid(40,30)
for rr in (RO,RI): inst(data(np.stack([rr*np.cos(A),rr*np.sin(A),Z],-1).reshape(-1,3),G if rr==RO else G[:,::-1],stl),par=ne)
for aa in (a[0],a[-1]): q=A_([[RI*np.cos(aa),RI*np.sin(aa)],[RO*np.cos(aa),RO*np.sin(aa)]]); inst(data([[*q[0],0],[*q[1],0],[*q[1],LN],[*q[0],LN]],[[0,1,2,3]],stl),par=ne)
inst(data(np.vstack([np.column_stack([rr*np.cos(a),rr*np.sin(a),0*a]) for rr in (RI,RO)]),np.column_stack([np.arange(39),np.arange(39)+1,np.arange(39)+41,np.arange(39)+40]),stl),par=ne)
sty=inst(tubedr([[0,0,-.34],[0,0,-.05],[0,0,.0],[0,0,LN]],[.01,.19,.205,.205],F_('sty',(.42,.45,.50),rough=.25,bump=.02,mottled=.02,coat=.6),24),par=ne)
cols=[(.56,.44,.70),(.42,.48,.78),(.74,.26,.24),(.80,.60,.64)]; CB=[ball(F_(f'nb{i}',c,bump=.3),2,b=.05) for i,c in enumerate(cols)]+[rbcd(1.)]; Q=[(inst(CB[r.choice(5,p=[.13,.12,.13,.12,.5])]),r.uniform(0,2*np.pi),r.uniform()**.5,i/170.,r.uniform(.045,.065),r.uniform(0,6,3),r.normal(0,1,2)) for i in range(170)]
cz_=np.linspace(0,1.75,60); ca=np.linspace(0,np.pi,26); CA,CZ=np.meshgrid(ca,cz_,indexing='ij'); CR=.195; CV=np.stack([CR*np.cos(CA),-CR*np.sin(CA),CZ],-1).reshape(-1,3); TZ=ZS-dR-.55; Tz2=TZ-1.75; cc_=layers(CV[:,0]*2.4,CV[:,2]*2.4-3.4,0*CV[:,0]+9); core=cmesh('core',CV,grid(26,60),np.clip(cc_,0,1),vmat('cv',rough=.45,bump=.4,ns=9,coat=.3)); core.parent=ne
dk=obj([[-RI,.02,0],[RI,.02,0],[RI,.02,LN],[-RI,.02,LN]],[[0,1,2,3]],F_('dk',(.05,.03,.035),rough=.9,coat=0)); dk.parent=ne
view=std((.9,-13.4,2.6),(.05,0,.35),fs=2.2)
def frame(f):
    tip=np.interp(ss(f,2,52),[0,1],[ZS+1.0,TZ]); deep=ss(f,112,150); up=ss(f,158,200); zt=tip+(Tz2-TZ)*deep+3.05*up; put(ne,(X0,Y0-.03,zt),(0,0,.5*math.sin(f*.5)*deep*(1-deep)*4*.35))
    out=ss(f,53,66); sty.location=(0,0,9.*out); sty.hide_render=out>.99
    s=ss(f,62,110)
    for o,a_,q,u,sz,ph,v in Q:   # marrow is pulled from around the tip and climbs inside the needle
        t=(f-60-u*34)/26.; zz=5.4*(1-u)**1.0+.12
        if t<=0 or f>140: put(o,hide=t<=0 or f>140); 
        if t<=0: continue
        g=min(1,t); g=g*g*(3-2*g); a0=A_([.55*v[0]*.8,-.16,-.18-.42*abs(v[1])]); m=A_([.03*v[0],-.05,.02]); b=A_([RI*.8*q*math.cos(a_),-abs(.10*q*math.sin(a_)),zz]); e=min(1,g/.4); w=max(0,(g-.4)/.6); p=(a0*(1-e)+m*e)*(1-w)+b*w; lift=6.5*ss(f,108,124); put(o,A_([X0,Y0-.03,zt])+p+A_([0,0,lift*w]),ph+f*.03*(1-g),s=sz*min(1,t*5),hide=zt+p[2]+lift*w>8.5)
    core.scale=(1,1,max(1e-3,deep)); core.hide_render=deep<.01
    x,z,c=BASE[0]; w=(np.abs(x-X0)<RO*1.02); dd=ZS-z; tr=w*(z>zt)*1.; low=min(zt,Tz2) if deep>=1 else zt; hole=w*(z>(Tz2 if deep>=1 else zt)); c=paint(c,hole*(sm((RO*1.02-np.abs(x-X0))/.05)),(.20,.02,.02)); setc(O1,np.clip(c,0,1))
