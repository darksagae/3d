"""Sickle pilot compositor: retimes rendered frames to the narration (optical flow), banners, captions, music. args: test t1,t2.. | full"""
import sys,os,json,subprocess,glob,numpy as np,cv2,cairo
sys.path.insert(0,'/home/claude/series'); sys.path.insert(0,'/home/claude/real/pv'); import engine as E; from say import L
P='/home/claude/real/p/'; SR=44100; FPS=24; W,H=1080,1920
A=[np.load(f'/home/claude/real/pv/{i:02d}.npy') for i in range(len(L))]
tl=[];t=.6;prev=None;SC=[]
for i,(s,v,tx) in enumerate(L):
    if s!=prev: SC.append([s,t-.45 if SC else 0,0,i]); t+=.25 if len(SC)>1 else 0
    d=len(A[i])/SR; tl.append(dict(start=t,dur=d,text=tx,spk=v,x=A[i],sr=SR)); t+=d+.55; prev=s
TOT=t+1.2
for a,b in zip(SC,SC[1:]): a[2]=b[1]
SC[-1][2]=TOT; st=lambda i:tl[i]['start']
# narration time -> source frame (24 fps units)
MAP={'n':([SC[0][1],SC[0][2]],[40,198]),'hb':([st(2),st(3),st(4),SC[1][2]],[0,120,262,430]),
'dock':([st(5),st(6)+2.2,st(6)+4.6,st(7),st(7)+4,SC[2][2]],[0,144,196,216,372,600]),'fibre':([SC[3][1],SC[3][2]],[36,336]),
'cell':([st(9),st(10),st(11),SC[4][2]],[14,226,288,470]),'k':([SC[5][1],st(13),st(14),SC[5][2]],[0,80,180,304]),
'spleen':([SC[6][1],SC[6][2]],[0,336]),'hbf':([SC[7][1],SC[7][2]],[0,240]),'n2':([SC[8][1],TOT],[40,198])}
BAN=[(0,1,'Healthy red cells bend to fit'),(2,0,'270 million haemoglobins per cell'),(3,0,'Haemoglobin: 2 alpha + 2 beta chains'),(4,0,'4 haems, 4 oxygens'),(5,.5,'Beta chain, position 6: glutamic acid'),(6,3.4,'Sickle: valine, a sticky patch'),(7,1,'No oxygen: valine locks into its neighbour'),(8,1,'14 strands = one stiff fibre'),(9,.8,'Fibres push the cell into a sickle'),(10,0,'Oxygen back: the cell recovers'),(11,.5,'Repeated cycles: sickled for good'),(12,.8,'Triggers: cold, infection, dehydration, acidosis'),(13,.5,'Stiff + sticky = blocked capillary'),(14,1,'Vaso-occlusive crisis: bone pain'),(15,.3,'Cell life: 10–20 days, not 120'),(16,1,'Spleen lost: penicillin + vaccines'),(17,.5,'Hydroxyurea: more HbF, shorter fibres'),(18,1,'Valine → fibre → stiff cell → blocked flow')]
BAN[0]=(1,.3,'Healthy red cells bend to fit')
bg={k:cv2.imread(P+k+'_bg.jpg').astype(np.float32) for k in 'nk'}; C={}; FL={}
dis=cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM); KEYS={d:sorted(int(f[-8:-4]) for f in glob.glob(P+d+'/f????.*')) for d in ('n','hb','dock','fibre','cell','k','spleen','hbf')}
def src(d,k):
    if (d,k) not in C:
        if len(C)>6: C.pop(next(iter(C)))
        if d in 'nk':
            q=cv2.imread(P+f'{d}/f{k:04d}.png',-1).astype(np.float32); a=q[...,3:]/255; im=(q[...,:3]*a+bg[d]*(1-a)).clip(0,255).astype(np.uint8)
            if d=='k': M=(1-a[...,0]); C[('m',k)]=0
        else: im=cv2.imread(P+f'{d}/f{k:04d}.jpg')
        C[(d,k)]=im
    return C[(d,k)]
def at(d,f):
    K=KEYS[d]; f=min(max(f,K[0]),K[-1]); i=max(0,min(int(np.searchsorted(K,f,'right'))-1,len(K)-2)); a,b=K[i],K[i+1]; u=(f-a)/(b-a); I=src(d,a)
    if u<.02: return I
    J=src(d,b)
    if u>.98: return J
    if (d,a) not in FL:
        if len(FL)>2: FL.pop(next(iter(FL)))
        g=[cv2.cvtColor(cv2.resize(x,None,fx=.6,fy=.6,interpolation=cv2.INTER_AREA),cv2.COLOR_BGR2GRAY) for x in (I,J)]; h,w=I.shape[:2]; FL[(d,a)]=[cv2.resize(x,(w,h))/.6 for x in (dis.calc(g[0],g[1],None),dis.calc(g[1],g[0],None))]
    p,q=FL[(d,a)]; h,w=I.shape[:2]; X,Y=np.meshgrid(np.arange(w,dtype=np.float32),np.arange(h,dtype=np.float32)); R=lambda im,fl,k:cv2.remap(im,X-fl[...,0]*k,Y-fl[...,1]*k,cv2.INTER_LINEAR,borderMode=cv2.BORDER_REPLICATE)
    return cv2.addWeighted(R(I,p,u),1-u,R(J,q,1-u),u,0)
def shot(s,t,i):
    if s=='n2':
        e=tl[18]; q=(t-e['start'])/e['dur']; R=[(-9,.43,'dock',480,570),(.43,.60,'fibre',250,330),(.60,.77,'cell',350,430),(.77,9,'k',150,304)]
        def one(j,q): a,b,d,x,y=R[j]; a=max(a,-.1); b=min(b,1.25); return at(d,x+(y-x)*float(np.clip((q-a)/(b-a),0,1)))
        j=max(k for k in range(4) if q>=R[k][0]); im=one(j,q); w=(q-R[j][0])*e['dur']/.35
        if j and w<1: o=one(j-1,q); im=cv2.addWeighted(cv2.resize(im,(720,1280)),w,cv2.resize(o,(720,1280)),1-w,0)
    else: f=float(np.interp(t,*MAP[s])); im=at(s,f)
    if s=='k':  # starved tissue slowly turns dusky
        k=np.clip((t-st(14)-.5)/6,0,1)*.55
        if k>0: g=cv2.cvtColor(im,cv2.COLOR_BGR2GRAY)[...,None].astype(np.float32); sat=(im[...,2:].astype(np.float32)-im[...,1:2]); w_=k*cv2.GaussianBlur(np.clip(1-(sat[...,0]-92)/30,.3,1),(0,0),4)[...,None]; im=(im*(1-w_)+(g*np.array([.92,.62,.70],np.float32))*w_).clip(0,255).astype(np.uint8)
    u=(t-SC[i][1])/(SC[i][2]-SC[i][1]); z=1.0+(.09*u if s in('n','k','n2') else .02*u); h,w=im.shape[:2]; S=W/w*z; return cv2.warpAffine(im,np.float32([[S,0,W/2-S*w/2],[0,S,H*.48-S*h*.48]]),(W,H),flags=cv2.INTER_CUBIC,borderMode=cv2.BORDER_REPLICATE)
def picture(t):
    i=max(j for j in range(len(SC)) if t>=SC[j][1]); im=shot(SC[i][0],t,i); a=(t-SC[i][1])/.45
    if i and a<1: im=cv2.addWeighted(im,a,shot(SC[i-1][0],SC[i][1]-1e-3,i-1),1-a,0)
    return im
yy,xx=np.mgrid[0:H,0:W].astype(np.float32); VG=(np.clip(1.10-.42*(((xx-W/2)/800)**2+((yy-H*.46)/1150)**2),.5,1.0)*256).astype(np.uint16)[...,None]
def banner(c,t,cx,by):
    cur=[(st(i)+o,s) for i,o,s in BAN if t>=st(i)+o]
    if not cur: return
    m,s=cur[-1]
    if t<SC[max(j for j in range(len(SC)) if t>=SC[j][1])][1]: return
    j=max(j for j in range(len(SC)) if t>=SC[j][1])
    if m<SC[j][1]: return
    a=min(1,(t-m)/.4); E.font(c,34,True); w=c.text_extents(s).x_advance+64; E.rrect(c,cx-w/2,by,w,70,22); c.set_source_rgba(.05,.01,.015,.80*a); c.fill(); E.text(c,cx,by+47,s,34,E.YEL,True,'c',a)
def ov(surf,t,wide):
    c=cairo.Context(surf); w,h=surf.get_width(),surf.get_height()
    x0=60 if not wide else 700
    if t<6: a=min(1,t/.6,(6-t)/.6); E.text(c,x0,120,'Sickle cell disease',54 if not wide else 56,E.WHITE,True,'l',a); E.text(c,x0,172,'from one amino acid to a blocked vessel',32,(1,.85,.8),False,'l',a)
    if not wide:
        g=cairo.LinearGradient(0,1480,0,h); g.add_color_stop_rgba(0,0,0,0,0); g.add_color_stop_rgba(.4,0,0,0,.55); g.add_color_stop_rgba(1,0,0,0,.75); c.set_source(g); c.rectangle(0,1480,w,h-1480); c.fill()
    banner(c,t,w/2 if not wide else 1260,1410 if not wide else 330)
    for e in tl:
        if e['start']-.05<=t<=e['start']+e['dur']+.4:
            a=max(0,min(1,(t-e['start']+.2)/.25,(e['start']+e['dur']+.4-t)/.25)); fr=(t-e['start'])/e['dur']; pc=CH[id(e)]; n=sum(len(q) for q in pc); acc=0
            for q in pc:
                acc+=len(q)
                if fr<=acc/n or q is pc[-1]: break
            if wide:
                E.font(c,42,True); ln=E.wrap(c,q,42,1000,True); y=560-28*(len(ln)-1)
                for l in ln: E.text(c,1260,y,l,42,E.WHITE,True,'c',a); y+=58
            else: E.draw_caption(c,q,a,e['spk'])
    if t>TOT-3.2: E.text(c,w/2 if not wide else 1260,h-60 if wide else 1880,'Haemoglobin structures: PDB 2HBS, 2DN1',24,(1,.8,.75),False,'c',min(1,(TOT-t)/1))
def chunks(tx):
    import re; out=[]
    for s in re.split(r'(?<=[.!?:])\s+',tx):
        if out and len(out[-1])+len(s)<70: out[-1]+=' '+s
        elif len(s)>105 and ', ' in s: k=min((m.end() for m in re.finditer(', ',s)),key=lambda q:abs(q-len(s)/2)); out+=[s[:k].strip(),s[k:]]
        else: out.append(s)
    return out
CH={id(e):chunks(e['text']) for e in tl}
def compose(im,t,wide):
    im=((im.astype(np.uint16)*VG)>>8).clip(0,255).astype(np.uint8)
    if wide:
        b=cv2.resize(cv2.GaussianBlur(cv2.resize(im[560:1167],(480,270)),(0,0),16),(1920,1080)); b=(b*.35).astype(np.uint8); b[:,40:40+608]=cv2.resize(im,(608,1080),interpolation=cv2.INTER_AREA); im=b
    h,w=im.shape[:2]; s=cairo.ImageSurface(cairo.FORMAT_RGB24,w,h); buf=np.ndarray((h,w,4),np.uint8,s.get_data()); buf[...,:3]=im; s.mark_dirty(); E.W=w; ov(s,t,wide); s.flush(); o=buf[...,:3].copy(); k=min(1,t/.5,(TOT-t)/1.); return o if k>=1 else (o*max(k,0)).astype(np.uint8)
if __name__=='__main__':
    print('TOTAL',round(TOT,1),[(s[0],round(s[1],1),round(s[2],1)) for s in SC])
    if sys.argv[1]=='test':
        cv2.imwrite('/tmp/t.jpg',np.hstack([cv2.resize(compose(picture(float(t)),float(t),False),(405,720),interpolation=cv2.INTER_AREA) for t in sys.argv[2].split(',')])); t=float(sys.argv[2].split(',')[0]); cv2.imwrite('/tmp/tw.jpg',compose(picture(t),t,True)); sys.exit()
    o='/home/claude/real/pv/'; E.mix_audio(tl,TOT+.3,o+'a.wav'); N='Sickle cell disease - full 3D lesson'
    F=[subprocess.Popen(f'ffmpeg -y -v error -f rawvideo -pix_fmt bgr24 -s {s} -r 24 -i - -i {o}a.wav -map 0:v -map 1:a -c:v libx264 -preset veryfast -crf 20 -pix_fmt yuv420p -c:a aac -b:a 160k -t {TOT:.2f} -movflags +faststart'.split()+[o+N+x],stdin=subprocess.PIPE) for s,x in (('1080x1920',' (9x16).mp4'),('1920x1080',' (16x9).mp4'))]
    for n in range(int(TOT*24)):
        t=n/24; im=picture(t)
        for q,wd in zip(F,(False,True)): q.stdin.write(compose(im,t,wd).tobytes())
    for q in F: q.stdin.close(); print(q.wait())
    fm=lambda s:'%02d:%02d:%02d,%03d'%(s//3600,s%3600//60,s%60,(s-int(s))*1000); k=0
    with open(o+N+' (English).srt','w') as g:
        for e in tl:
            pc=CH[id(e)]; n=sum(map(len,pc)); a=e['start']
            for q in pc: b=a+e['dur']*len(q)/n; k+=1; g.write(f'{k}\n{fm(a)} --> {fm(b)}\n{q}\n\n'); a=b
