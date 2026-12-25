# foot in diabetes: the head of a foot bone (above), the sole of the foot, a stone in the shoe (below). Each step presses the same place; hard skin grows; the tissue breaks under it; the hole opens and germs reach the bone. 0..240
view=std((1.2,-14.2,1.6),(0,0,.15),fs=2.2); r=R3(5); NX,NU=560,330; X=np.linspace(-5.4,5.4,NX); U=np.linspace(0,1,NU); Xg,Ug=np.meshgrid(X,U,indexing='ij'); xf,uf=Xg.ravel(),Ug.ravel(); m=vmat('ts',rough=.5,bump=.25,ns=5,coat=.18); mb=vmat('bn',rough=.6,bump=.45,ns=7,coat=.05); mf=vmat('fo',rough=.85,bump=.5,ns=12,coat=0)
zb=lambda x:4.0-2.35*np.exp(-(x/1.45)**4)+.05*np.sin(3*x)
def zs(x,p): return -2.6+.55*p*np.exp(-(x/2.6)**2)+.50*p*np.exp(-(x/.55)**2)+.03*np.sin(2*x)
G=grid(NX,NU); n1=nz(np.column_stack([xf*1.,uf*4]),4,3); n2=nz(np.column_stack([xf,uf*4]),12,5); T0=(zb(xf)-zs(xf,0)); zr=zb(xf)-T0*uf
# resting colours: muscle (striped bundles), fat lobules, dermis, epidermis (brown skin)
c0=np.tile(A_([.60,.13,.11]),(len(xf),1))*(1+.10*n1[:,None]); st=np.sin(zr*13+1.1*np.sin(xf*1.1)+.5*n1); c0=paint(c0,(st>.62)*.65,(.94,.80,.62)); c0=paint(c0,(st<-.8)*.3,(.78,.50,.26))
fz=sm((uf-.44-.025*np.sin(xf*2))/.02); q=np.column_stack([r.uniform(-5.6,5.6,300),r.uniform(-3.2,2.4,300)]); dd,_=cKDTree(q).query(np.column_stack([xf,zr]),k=2); c0=paint(c0,fz,(.94,.76,.36)); c0=paint(c0,fz*(1-sm((dd[:,1]-dd[:,0])/.07)),(.78,.50,.24))
dz=sm((uf-.72-.012*np.sin(xf*3))/.015); wv=np.sin(uf*95+2.2*np.sin(xf*1.7)+1.1*n1); c0=paint(c0,dz,(.80,.50,.40)); c0=paint(c0,dz*(wv>.55)*.5,(.90,.66,.54)); c0=paint(c0,dz*(wv<-.75)*.4,(.62,.32,.26)); jn=.925+.014*np.sin(3.1*xf)+.007*np.sin(7*xf); ez=uf>jn; c0=paint(c0,ez*1.,(.70,.40,.31)); c0=paint(c0,ez*(np.sin(xf*17+np.floor(uf*70)*2.1)*np.sin(uf*220)>.7),(.36,.15,.20)); c0=paint(c0,ez*(1-sm((uf-jn-.004)/.012)),(.24,.10,.07)); c0=paint(c0,(uf>.982)*1.,(.40,.24,.16))
TS=cmesh('ts',np.zeros((NX*NU,3)),G,c0,m)
# bone with spongy inside
zt_=np.linspace(0,1,200); Xb,Vb=np.meshgrid(X,zt_,indexing='ij'); Zb=zb(Xb)+(7.2-zb(Xb))*Vb; q=np.column_stack([r.uniform(-5.8,5.8,420),r.uniform(1.4,7.4,420)]); dd,_=cKDTree(q).query(np.column_stack([Xb.ravel(),Zb.ravel()]),k=2); w=1-sm((dd[:,1]-dd[:,0]-.05)/.05); dep=(Zb-zb(Xb)).ravel(); cb=np.tile(A_([.52,.14,.10]),(Xb.size,1)); cb=paint(cb,np.maximum(w,1-sm((dep-.30)/.12)),(.90,.82,.66)); cmesh('bn',np.stack([Xb,0*Xb-1.36+.05*(1-w.reshape(Xb.shape))*(dep.reshape(Xb.shape)>.35),Zb],-1).reshape(-1,3),grid(NX,200)[:,::-1],cb,mb)
FO=None; Vm=np.linspace(0,1,150); Xm,Mm=np.meshgrid(X,Vm,indexing='ij'); q=np.column_stack([r.uniform(-5.6,5.6,900),r.uniform(0,1.,900)*3.6]); dd,_=cKDTree(q).query(np.column_stack([Xm.ravel(),Mm.ravel()*3.6]),k=1); cf=np.tile(A_([.42,.52,.62]),(Xm.size,1)); cf=paint(cf,dd<.075,(.13,.10,.08)); cf=paint(cf,Mm.ravel()<.045,(.46,.34,.24)); FO=cmesh('fo',np.zeros((Xm.size,3)),grid(NX,150),cf,mf)
ST=inst(ball(F_('stone',(.50,.48,.46),rough=.7,bump=.6,coat=.05),4,(.46,.40,.40),b=.12,fr=2)); nvm,nvd=F_('nv',(.95,.82,.36),bump=.2,coat=.4),F_('nvd',(.40,.38,.36),bump=.5,coat=0); NV=[(x0,[None]) for x0 in (-3.9,-2.4,-.9,.9,2.4,3.9)]; gm=F_('rod',(.32,.48,.22),bump=.1,coat=.5); rd=rodd(.13,.05,gm); GB=[(inst(rd),r.uniform(-1,1),r.uniform(),r.uniform(0,6,3)) for _ in range(70)]
def frame(f):
    p=.12+.88*(.5-.5*math.cos(2*np.pi*f/40.))**1.6; zS=zs(X,p); th=zb(X)-zS; ca=ss(f,18,104); cal=(uf>.925-.20*ca*np.exp(-(xf/1.15)**4)); c=paint(c0,cal*(uf<=.985)*ca*np.exp(-(xf/1.35)**4),A_([.86,.72,.46])[None]*(1+.06*np.sin(uf*260)[:,None])); hb=ss(f,92,146); bl=(1-sm((np.hypot(xf/1.05,(uf-.70)/.10)-hb)/.25))*(hb>0); c=paint(c,bl*.9,(.34,.03,.04)); n_=ss(f,176,232); c=paint(c,(1-sm((np.abs(xf)-1.2+.6*uf)/.4))*n_*.55,(.55,.42,.16)); inn=0*xf; g=0*xf
    # hole: opens at the skin (150), reaches fat (175), then muscle and bone (215)
    cu=1-1.03*ss(f,140,222); cw=np.maximum(.42+.55*(1-uf),.1)*(ss(f,138,166)*.8+.2*ss(f,166,222))*(1+.10*n2+.10*n1); hol=(1-sm((np.abs(xf)-cw)/.14))*sm((uf-cu)/.05)*(f>138); rim=(1-sm((np.abs(xf)-cw-.22)/.2))*sm((uf-cu+.05)/.05)*(f>138)
    c=paint(c,rim*(1-hol)*.5,(.62,.14,.10)); fl=np.tile(A_([.46,.07,.06]),(len(xf),1))*(1+.2*n2[:,None]); fl=paint(fl,(n1+.6*n2>.7)*.8,(.80,.70,.40)); fl=paint(fl,(n1<-1.0)*.8,(.10,.05,.04)); c=paint(c,hol,fl)
    Z=(zb(X)[:,None]-th[:,None]*U[None]).ravel(); Y=-1.3+1.5*hol+.03*n1*inn; setv(TS,np.column_stack([xf,Y,Z])); setc(TS,c); TS.data.update()
    zm=(zS-.05)[:,None]+(-6.6-zS[:,None])*Vm[None]; setv(FO,np.column_stack([Xm.ravel(),np.full(Xm.size,-1.33),zm.ravel()]))
    put(ST,(0,-1.05,float(zs(np.array(0.),p))-.42),(.3,.2,.1))
    for x0,h in NV:
        for o in h:
            if o: bpy.data.objects.remove(o)
        h.clear(); u=np.linspace(.50,.90,30); xx=x0+.16*np.sin(u*17+x0); z=np.interp(xx,X,zb(X))-np.interp(xx,X,th)*u; dd_=ss(f,2,46); keep=np.abs(xx)>(1.0*ss(f,140,170)+.0); 
        if keep.sum()<5: continue
        R=(.055*(1-.45*dd_)*(1+.55*dd_*np.sin(u*110)))[keep]; h.append(inst(tubedr(np.column_stack([xx,-1.36+0*u,z])[keep],np.maximum(R,.008),nvd if f>=24 else nvm,8)))
    for o,a_,u,ph in GB: t0=150+46*u; k=ss(f,t0,t0+40); ztop=float(zs(np.array(0.),p)); e=float(zb(np.array(0.)))+.02-.9*u*(u>.5); q=A_([a_*(.35+.35*k),-.2+.25*math.sin(ph[0]),ztop+(e-ztop)*k-.05]); put(o,q+.03*np.sin(f*.09+ph),ph+f*.02,s=min(1,k*6)+1e-3,hide=k<=0)
