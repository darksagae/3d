# inside the liver cell. Core meets the nucleus (0-40), DNA slips in, the gap is repaired (60-90), wrapped as a small chromosome (90-130);
# then RNA leaves, new cores form, copy RNA back to DNA, take a coat and go; empty coats too. 0..240
# DRUG=1: starts running; the drug jams the copying machine, whole viruses stop, ring and empty coats stay. 0..200
exec(open(HERE+'/lib.py').read()); DR=bool(os.environ.get('DRUG')); view=std((.4,-13.2,.9),(0,0,-.60)); r=R3(4); NC=A_([0,.0,1.65]); RN_=2.55; PO=A_([.25,-.75,-.80])   # pore at the lower edge of the nucleus
nm=F_('nenv',(.46,.30,.52),bump=.35,nscale=5,coat=.25); ni=F_('nins',(.26,.15,.30),rough=.65,bump=.5,nscale=4,mottled=.35,coat=.05); v,f_=ico(5); V=v*RN_*(1+.02*nz(v,3,2))[:,None]*A_([1.06,.8,.98]); k=v[:,1]>-.12; G=f_[k[f_].all(1)]; inst(data(V+NC,G,nm)); inst(data(V*.955+NC,G[:,::-1],ni)); a=np.linspace(0,2*np.pi,200)
gapp=np.abs((a-np.radians(275)+np.pi)%(2*np.pi)-np.pi)>.16; A2=np.linspace(np.radians(275)+.17,np.radians(275)-.17+2*np.pi,200); q0=RN_*.985; rim=lambda b:np.column_stack([np.cos(b)*q0*1.06,0*b-.12*RN_*.8,np.sin(b)*q0*.98])+NC; tube(rim(A2),.085,nm,9); PO=rim(A_([np.radians(275)]))[0]
pm=F_('pore',(.70,.56,.30),bump=.3,coat=.3); 
for s_ in (-1,1): inst(blob(pm,6,.20,5+s_,sp=.5),rim(A_([np.radians(275)+s_*.17]))[0])
ch=F_('chr',(.42,.34,.62),rough=.5,bump=.3)      # our own chromatin, quiet, at the back
for i in range(9): b=r.uniform(0,6.28); t=np.linspace(0,1,70); c=A_([math.cos(b)*1.55,1.0,math.sin(b)*1.45])+NC; tube(c+np.column_stack([.42*np.sin(t*9+i)+.10*np.sin(t*31),.15*np.cos(t*12),.42*np.cos(t*7.3+i)+.10*np.cos(t*29)]),.055,ch,8)
# the viral ring
RP=NC+A_([0,-1.05,.10]); RR=.92; e=empty(tuple(RP)); full=loopdna(RR,e,0,2*np.pi,r=.075,tw=14); 
gp=[full[1]]; bpy.data.objects.remove(full[1]); part=[]
for j in range(16): t0,t1=j/16*2*np.pi,(j+1)/16*2*np.pi+.02; part.append(loopdna(RR,e,t0,t1,r=.075,tw=14,m1=DNm())); bpy.data.objects.remove(part[-1][0]); part[-1]=part[-1][1]
gapset=(3,4,5,6,7); hi=ball(F_('hist',(.86,.70,.44),bump=.2,coat=.3),3,(.19,.17,.19)); HI=[(inst(hi,par=e),j/11*2*np.pi) for j in range(11)]; FX=[inst(blob(F_('fix',(.36,.62,.46),bump=.3,coat=.3),7,.22,8),par=e)]
C0=core(.60,None,.20,120,dna=False,pol=False); rel=empty(); loopdna(.36,rel,.3,5.0,r=.035,y=0)
rn=[]
def rcoil(par,s=1.): return rnacoil(.75*s,par,RNm(),.026*s,5,.13*s,3)
AX=[]   # RNA travellers
for i in range(5): g=empty(); rcoil(g); AX.append((g,i/5.))
cm=[]   # production line: RNA+core -> DNA core -> coat -> out.
for i in range(3):
    g=empty(); c=core(.42,g,.20,90,dna=False,pol=True); rg=empty(); rg.parent=g; rnacoil(.44,rg,RNm(),.018,5,.13,2); dg=empty(); dg.parent=g; loopdna(.23,dg,.3,5.0,r=.022,y=-.04); sh=empty(); sh.parent=g; SO,SS=coat(.62,sh,.20,90,sr=.11); cm.append(dict(g=g,B=c['B'],pol=c['dna'][0],rg=rg,dg=dg,sh=sh,u=i/3.))
em=closed(.15,SAG(),n=46); EM=[(inst(em),i/16.,r.uniform(-1,1),r.uniform(0,6)) for i in range(16)]
tdf=blob(glow('tdf',(.20,.86,.90),.35),4,.13,4,l=2); TD=[(inst(tdf),i,A_([r.uniform(-2.6,2.6),-1.4,-4.9-r.uniform(0,1.2)]),r.uniform(0,6)) for i in range(9)]
def frame(f):
    g=f+180 if DR else f; a=ss(g,0,38); op=ss(g,44,66); inn=ss(g,52,78); cp=A_([-3.6,-1.1,-3.2])*(1-a)+(PO+A_([-.05,-.45,-.80]))*a
    put(C0['e'],cp,(0,.4*(1-a),0),s=1); hide(C0['e'],op>=.99)
    for o,d in C0['B']: o.location=tuple(d*.60*(1+.55*op)); o.scale=tuple(A_([1,1,1.15])*.60*.155*(1-op)+1e-4)
    p=cp*(1-inn)+RP*inn+A_([0,-.15,0])*math.sin(np.pi*inn); put(rel,p,(0,2.2*inn,0),s=(1+1.55*inn)*(1-.0*inn)); hide(rel,g>=78 or a<.0); hide(e,g<78)
    rp=ss(g,82,104); tw=ss(g,106,136); put(e,RP,(.16*math.sin(2*np.pi*f/60),0,0),s=1-.10*tw)
    for j,o in enumerate(part): on=j not in gapset or rp*len(gapset)>=gapset.index(j)+.5; o.hide_render=g<78 or not on
    an=(gapset[0]+.2+len(gapset)*rp)/16*2*np.pi; put(FX[0],A_([math.cos(an),-.12,math.sin(an)])*RR,s=ss(g,80,84)*(1-ss(g,104,112))+1e-3,hide=g<80 or g>111)
    for o,b in HI: w=ss(g,106+b*3.5,116+b*3.5); put(o,A_([math.cos(b),0,math.sin(b)])*(RR+1.1*(1-w))+A_([0,-.4*(1-w),0]),(0,-b,0),s=w+1e-3,hide=w<=.01)
    run=lambda t:ss(t,128,140); T=60.
    for o,u in AX:     # RNA: made on the ring, leaves by the pore
        x=(g-134)/T-u; k=x%1; live=x>=0; q=ss(k,0,.18); m=sm((k-.15)/.6); st=RP+A_([RR*math.cos(u*17),-.2,RR*math.sin(u*17)]); mid=PO+A_([0,-.35,0]); en=A_([-1.5+3*((u*5)%5)/4,-1.2,-2.0]); p=(1-m)**2*st+2*m*(1-m)*(mid+A_([0,0,.35]))+m**2*en; put(o,p,(0,1.4*m,.5*math.sin(6*k)),s=q*(1-ss(k,.82,1.))+1e-3); hide(o,not live or k>.995)
    jam=ss(f,46,70) if DR else 0
    for i,d in enumerate(cm):
        x=(g-150)/90.-d['u'] if not DR else (f+30)/90.-d['u']+1; x0=x
        if DR:   # after the jam no core goes past the copying step
            lim=math.floor((66+30)/90.-d['u']+1)+.42; hold=x>lim and True; x=min(x,max(lim,0)) if x>lim else x
        k=x%1 if x>=0 else 0; live=x>=0; s=ss(k,0,.14); cy=ss(k,.22,.55); ct=ss(k,.52,.70); mv=sm((k-.66)/.34); X=(-1.85,.05,1.85)[i]; put(d['g'],(X,-1.25,-2.0-.15*ss(k,0,.5)+(-3.9)*mv),(0,.12*math.sin(f*.1+i),0),s=max(s,1e-3)); hide(d['g'],not live)
        if live:
            for o,v3 in d['B']: o.location=tuple(v3*.42*(1+1.1*(1-s)))
            d['rg'].scale=(max(1-cy,1e-3),)*3; hide(d['rg'],cy>.97); d['dg'].scale=(max(cy,1e-3),)*3; hide(d['dg'],cy<.03); d['sh'].scale=(max(ct,1e-3),)*3; d['sh'].location=(0,.62*(1-ct),0); hide(d['sh'],ct<.02); put(d['pol'],(.42*.55*math.cos(3*cy*6),-.10,.42*.45*math.sin(3*cy*6)))
    for o,u,x,ph in EM: t=(g-146)/75.-u; k=t%1; put(o,(x*2.5+.12*math.sin(ph+6*k),-.6-.5*math.sin(ph),-1.35-4.3*k),(k*3,ph,0),s=ss(k,0,.12)+1e-3,hide=t<0)
    for o,i,p0,ph in TD:
        d=cm[i%3]; u=ss(f,8+i*3,52+i*3); tg=A_(d['g'].location)+(A_(d['pol'].location)+A_([.03,-.15,.02]) if i<3 else A_([(-1)**i*.62,-.35,.55*math.sin(i)])); p=p0*(1-u)+tg*u+A_([.05*math.sin(f*.13+ph),0,.05*math.cos(f*.11+ph)])*(1-(i<3)*u); put(o,p,(f*.04*(1-u),ph,0),s=1.,hide=not DR)
