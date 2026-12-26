# a thin skin graft is laid on a clean red wound; vessels grow up into it, it turns from pale to healthy, and joins the edges. 0..220
os.environ['MODE']='wide'; exec(open(HERE+'/scenes/block.py').read())
for q in SO: hide(q[0],True)
for q in WA: hide(q[0],True)
TH=.40; gx=np.linspace(-2.50,2.50,220); gy=np.linspace(-1.33,1.95,70); Gx,Gy=np.meshgrid(gx,gy,indexing='ij'); inb=lambda x,y:np.sqrt(np.clip(1-(np.clip(y+1.3,0,None)/3.3)**2,0,1))*2.52; Gx=Gx/2.50*inb(0,Gy); gm_=vmat('gr',rough=.5,bump=.3,ns=6,coat=.12); GT=cmesh('gt',np.zeros((Gx.size,3)),grid(220,70)[:,::-1],np.ones((Gx.size,3)),gm_); hv=np.linspace(0,1,40); Fx,Fh=np.meshgrid(gx/2.5*2.52,hv,indexing='ij'); GF=cmesh('gf',np.zeros((Fx.size,3)),grid(220,40),np.ones((Fx.size,3)),gm_); nt_=nz(np.column_stack([Gx.ravel(),Gy.ravel()]),4,3); nf=nz(np.column_stack([Fx.ravel(),Fh.ravel()*2]),6,4); vm=F_('cap',(.78,.06,.05),coat=.5); VT=[]; QX=np.linspace(-2.2,2.2,15)
fw=F_('forc',(.66,.69,.73),rough=.2,bump=.01,mottled=.02,coat=.3)
def frame(f):
    P.update(w=2.62,D=3.4,soil=0.,kind=1.,fill=.885,ep=0.,pale=.0,pull=0.)
    if S[0] is None: S[:]=section((-5.6,5.6),zt,-4.2,col,topf=topc,nx=640,nz_=380,ny=90,back=6.5); vessels()
    dn=ss(f,4,54); live=ss(f,112,196); h=(1-dn)*3.4; dr=lambda x:h+(1-dn)*(.55*np.cos(x*.9)+.18*np.sin(x*2.2+f*.08))-(1-dn)*.5; zb_=lambda x,y:np.asarray(S0(x,y))-TH+dr(x)+.02*nz(np.column_stack([np.ravel(x),np.ravel(y)]),3,5).reshape(np.shape(x)); Zt=zb_(Gx,Gy)+TH+.02; setv(GT,np.column_stack([Gx.ravel(),Gy.ravel(),Zt.ravel()]))
    pl=A_([.40,.31,.25]); ok=BR*1.35; ct=(pl*(1-live)+ok*live)[None]*(1+.06*nt_[:,None]); setc(GT,np.clip(ct,0,1)); GT.data.update(); y0=np.full(Fx.shape,-1.33); zb0=zb_(Fx,y0); setv(GF,np.column_stack([Fx.ravel(),y0.ravel(),(zb0+(TH+.02)*Fh).ravel()])); uh=Fh.ravel(); c=np.tile(A_([.84,.70,.62])*(1-live)+A_([.84,.50,.42])*live,(len(uh),1))*(1+.05*nf[:,None]); ep_=uh>.62+.05*np.sin(Fx.ravel()*9); c=paint(c,ep_*1.,A_([.66,.50,.42])*(1-live)+A_([.66,.37,.29])*live); c=paint(c,ep_*(uh<.70+.05*np.sin(Fx.ravel()*9)),(.24,.10,.07)); c=paint(c,uh>.93,pl*(1-live)+ok*live); setc(GF,np.clip(c,0,1)); GF.data.update()
    for o in VT: bpy.data.objects.remove(o)
    VT.clear()
    for i,x in enumerate(QX):
        g=ss(f,70+34*((i*7)%15)/15.,128+34*((i*7)%15)/15.)
        if g>.03: t=np.linspace(0,g,30); s=float(S0(x,-1.3)); VT.append(inst(tubedr(np.column_stack([x+.13*np.sin(t*7+i)*t,-1.36+0*t,s-1.25+t*1.05]),.045*np.clip((g-t)/.10+.3,0,1),vm,8)))
