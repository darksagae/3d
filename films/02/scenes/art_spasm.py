# frames 0..199: 0-39 normal flow past a small plaque, 40-79 the muscle clamps, 80-119 loop clamped, 120-159 nitrate relaxes it, 160-199 loop open
exec(open(f'{HERE}/scenes/_artery.py').read()); sp=cells(95)
def frame(f): k=float(sm((f-40)/35)*(1-sm((f-120)/40))); s=dict(H=.30,streak=1,core=1,spasm=k*1.05); setart(s); flow((f%40)/40,s,sp); view()
