# frames 0..160: 0-40 normal flow past a small plaque, 40-80 the muscle clamps (spasm), 100-150 nitrate relaxes it
exec(open(f'{HERE}/scenes/_artery.py').read()); sp=cells(95)
def frame(f): k=float(sm((f-40)/35)*(1-sm((f-100)/45))); s=dict(H=.30,streak=1,core=1,spasm=k*1.05); setart(s); flow((f%40)/40,s,sp); view()
