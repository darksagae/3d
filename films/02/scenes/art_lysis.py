# frames 0..120: the finished clot melts from its edges, flow returns; the plaque stays behind
src=open(f'{HERE}/scenes/art_clot.py').read(); exec(src); fr0=frame
def frame(f):
    fr0(100); u=f/120.; s=dict(H=.92,streak=1,core=1,crack=.9)
    for o,p,t0,rt in CL: k=1-float(sm((f-8-(72-t0)*1.2)/16)); o.hide_render=k<=.03; o.scale=(k,)*3
    for i,(o,*_) in enumerate(PL): k=1-.0*u; o.hide_render=i%5!=0 and f>70
    for i,(o,t0) in enumerate(FB): o.hide_render=f>14+i*.7
    g=float(sm((f-44)/52)); w=max(0.,f-44); ad=(w*w/72 if w<36 else w-18)/40.; mv=(PHC(100)-PHC(46)+ad)*sp
    def back(x,q):   # held blood is let go, and fresh blood streams in behind it
        x0=x-mv
        if x0>WALL: y=x-13.*(1-g); return y,(y<WALL-.4 or f<46 or y>XB)
        c=min(x,WALL-.9*(q*7.3%1)); return c*(1-g)+x*g,False
    flow(PHC(100)+ad,s,sp,mp=back)
