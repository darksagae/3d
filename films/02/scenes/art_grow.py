# frames 0..120: healthy artery -> fatty streak -> plaque that narrows the lumen (blood keeps flowing; one loop = 40 frames)
exec(open(f'{HERE}/scenes/_artery.py').read()); sp=cells(120)
def frame(f): s=dict(H=.92*float(sm((f-40)/75)),streak=float(sm((f-8)/30)),core=float(sm((f-55)/40))); setart(s); flow((f%40)/40,s,sp); view()
