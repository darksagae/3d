# a village seen from a hill. MODE=open: nobody is vaccinated, one sick child (red), measles runs from person to person. MODE=closed: 95 of 100 are protected (golden shell); the virus meets closed doors and dies out, and the newborn stays well. 0..230
exec(open(HERE+'/lib.py').read()); CL=os.environ.get('MODE','open')=='closed'; r=R3(8)
gx,gy=np.meshgrid(np.linspace(-14,14,260),np.linspace(-13,20,300),indexing='ij'); q=np.column_stack([gx.ravel(),gy.ravel()]); n1=nz(q,.5,3); n2=nz(q,3,5); H_=.12*n1.reshape(gx.shape); c=np.tile(A_([.42,.25,.16]),(len(q),1))*(1+.08*n2[:,None]); c=paint(c,np.clip((n1-.05)*2.2,0,1),(.20,.30,.13)); cmesh('gnd',np.stack([gx,gy,H_],-1).reshape(-1,3),grid(260,300),np.clip(c,0,1),vmat('sec',rough=.8,bump=.35,ns=5,coat=0))
from scipy.interpolate import RegularGridInterpolator as RGI; gz_=RGI((np.linspace(-14,14,260),np.linspace(-13,20,300)),H_); gh=lambda x,y:float(gz_((np.clip(x,-13.9,13.9),np.clip(y,-12.9,19.9))))
# round houses with cone roofs
t=np.linspace(0,2*np.pi,40); wl=F_('wal',(.72,.50,.34),bump=.3,rough=.8,coat=0); rf=F_('roof',(.62,.50,.26),bump=.5,nscale=12,rough=.85,coat=0); dr=F_('dor',(.10,.05,.04)); WM=tubedr([[0,0,0],[0,0,.5],[0,0,1.0]],[.78,.78,.78],wl,30); RMh=tubedr([[0,0,.90],[0,0,1.0],[0,0,1.95]],[1.08,1.04,.02],rf,34); HS=[(-3.1,7.2),(.2,8.3),(3.3,6.9),(-4.2,2.2),(4.3,1.5),(-3.6,-2.9),(4.0,-3.4),(-.2,3.3)]
for x,y in HS: e=empty((x,y,gh(x,y)-.05)); inst(WM,par=e); inst(RMh,par=e); inst(ball(dr,3,(.24,.10,.40)),(.0,-.74,.36),par=e)
# one hundred people: simple figures
def pal(n):
    m=F_('per'+n,(1,1,1),rough=.6,bump=.1,coat=.1); T_=m.node_tree; P=T_.nodes['Principled BSDF']; Ls=[l for l in T_.links if l.to_socket==P.inputs['Base Color']]; oi=T_.nodes.new('ShaderNodeObjectInfo'); mx=T_.nodes.new('ShaderNodeMixRGB'); mx.blend_type='MULTIPLY'; mx.inputs[0].default_value=1
    if Ls: T_.links.new(Ls[0].from_socket,mx.inputs[1])
    T_.links.new(oi.outputs['Color'],mx.inputs[2]); T_.links.new(mx.outputs[0],P.inputs['Base Color']); return m
pm=pal('a'); zb=np.linspace(0,1,24); body=tubedr(np.column_stack([0*zb,0*zb,zb*.78]),.17*np.sqrt(np.clip(1-(1.02-zb*0-1)**2,0,1))*(1-.25*zb)*np.where(zb>.9,np.sqrt(np.clip(1-((zb-.9)/.1)**2,.02,1)),1),pm,16); head=ball(pm,3,(.125,.125,.145)); arm=tubedr([[.13,0,.66],[.22,-.03,.48],[.20,-.10,.30]],[.045,.042,.035],pm,8)
CLO=[(.28,.42,.66),(.70,.62,.36),(.34,.56,.44),(.62,.40,.58),(.80,.76,.70),(.42,.34,.56)]; SKN=(.36,.20,.13); PP=[]; tries=0
while len(PP)<100 and tries<40000:
    tries+=1; x=r.uniform(-4.3,4.3); y=r.uniform(-7.6,8.6)
    if abs(x)>2.5+.17*(y+7.6): continue
    if all(np.hypot(x-h[0],y-h[1])>1.35 for h in HS) and all(np.hypot(x-p[0],y-p[1])>.62 for p in PP): PP.append((x,y))
PP=A_(PP); N_=len(PP); i0=int(np.argmin(np.hypot(PP[:,0]-.1,PP[:,1]+3.2))); PE=[]
for i,(x,y) in enumerate(PP):
    s=.98 if r.uniform()>.38 else .68; e=empty((x,y,gh(x,y)-.02)); e.rotation_euler=(0,0,r.uniform(-.7,.7)); s=.68 if i==i0 else s; e.scale=(s,)*3; b=inst(body,par=e); h=inst(head,(0,0,.92),par=e); A1=inst(arm,par=e); A2=inst(arm,(0,0,0),(0,0,np.pi),par=e); A2.scale=(1,-1,1); PE.append((e,b,h,A1,A2,CLO[i%6],s))
# the sickness: who infects whom
D=np.hypot(PP[:,None,0]-PP[None,:,0],PP[:,None,1]-PP[None,:,1]); TI=np.full(N_,9999.); TI[i0]=0.; FL=[]
un=[]
if CL:   # five without protection: the sick child, a newborn in its mother's arms, and three others far apart
    un=[i0]; 
    for tx,ty in ((-1.5,-6.),(1.9,.2),(-1.6,6.0),(2.2,-6.3)): un.append(int(np.argmin(np.hypot(PP[:,0]-tx,PP[:,1]-ty)+99*np.isin(np.arange(N_),un))))
    for k,j in enumerate(np.argsort(D[i0])[1:15]): FL.append((i0,int(j),16+7*k,22.))
    REC=(120,190)
else:
    done={i0}; gen=[i0]; tt=0.
    for g,(nx_,t0,dt) in enumerate(((13,14,40),(6,78,44),(4,142,42),(4,196,18))):
        new=[]
        for a_ in gen:
            c_=[int(j) for j in np.argsort(D[a_]) if int(j) not in done][:nx_ if g==0 else 5]
            for k,j in enumerate(c_): 
                if D[a_,j]>4.5 and g>0: continue
                ts=t0+dt*r.uniform(); done.add(j); new.append(j); FL.append((a_,j,ts,20.)); TI[j]=ts+20
        gen=new
sh=ball(see('shl',(.98,.80,.32),.26,rough=.15,coat=.8),4,(.36,.36,.68)); SHL=[(inst(sh),i) for i in range(N_) if CL and i not in un]; vb=ball(glow('vir',(.98,.26,.20),.9),2); VB=[(inst(vb),a_,b_,t_+1.8*k,d_,r.normal(0,1,3)) for a_,b_,t_,d_ in FL for k in range(3)]
nb=[]
if CL: x,y=PP[un[1]]; e=PE[un[1]][0]; nb=[inst(ball(F_('wrap',(.94,.92,.86),bump=.2),3,(.17,.10,.10)),(.02,-.20,.56),(0,.3,0),par=e),inst(ball(F_('bhd',(.40,.23,.15)),3,(.07,.07,.075)),(-.15,-.21,.60),par=e)]
RED=A_([.95,.16,.10]); view=std((.4,-15.5,9.6),(0,.4,-.2),fs=30) if True else 0
def frame(f):
    for i,(e,b,h,a1,a2,cl,s) in enumerate(PE):
        k=ss(f,TI[i],TI[i]+10); k=k if TI[i]>0 else 1.; k*=(1-ss(f,*REC)) if CL else 1; cb=A_(cl)*(1-k)+RED*k; ch=A_(SKN)*(1-.65*k)+RED*.65*k
        for o in (b,a1,a2): o.color=(*cb,1)
        h.color=(*ch,1); e.rotation_euler[1]=.03*math.sin(2*np.pi*f/120+i)
    for o,i in SHL: x,y=PP[i]; s=PE[i][6]; put(o,(x,y,gh(x,y)+.50*s),s=s*(1+.02*math.sin(f*.1+i)))
    for o,a_,b_,t0,d,v in VB:
        g=(f-t0)/d; q=min(max(g,0),1); A=A_([*PP[a_],.60]); B=A_([*PP[b_],.55]); stop=1.; sd=CL and b_ not in un
        if sd: L_=np.linalg.norm(B-A); stop=max(.2,1-.42/L_)
        if g<=stop or not sd: p=A*(1-q)+B*q+A_([0,0,.55*math.sin(np.pi*q)])
        else: p0=A*(1-stop)+B*stop+A_([0,0,.55*math.sin(np.pi*stop)]); w=(g-stop); p=p0+(A-B)/np.linalg.norm(A-B)*1.1*w+A_([0,0,.5*w-1.2*w*w])
        z0=gh(*PP[a_]); sz=min(1,8*q)*(1-(ss(g,stop+.25,stop+.8) if sd else ss(g,.85,1))); put(o,p+A_([0,0,z0])+.07*v,s=.085*max(sz,0)+1e-4,hide=g<=0 or sz<.02)
