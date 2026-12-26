# Film 34: what each label should name, and where it is

Positions are x, y as a share of the picture (0,0 = top left). Left and right are the viewer's.

## Timing of each clip

| Clip | Loop part | One-time part |
|---|---|---|
| tract | 0 to 119 | none |
| kidney | 70 to 189 | 0 to 69: the front half comes away |
| nephron | 0 to 239 | the drop: 10 to 72 proximal, 72 to 101 thin loop, 101 to 144 thick limb, 144 to 187 distal, 187 to 239 collecting duct |
| glom | 0 to 119 | 120 to 220: a painkiller narrows the entrance |
| barrier | 0 to 119 | 120 to 220: damage, albumin leaks |
| prox, tal, dct | 0 to 119 | 120 to 172: the drug comes down; 172 to 240: gates jammed |
| cd | 124 to 243 | 0 to 60: aldosterone, channels go in; 222 to 290: spironolactone, channels leave; 258 to 323: amiloride plugs the last one |
| water | 124 to 243 | 0 to 60: ADH, water channels go in; 236 to 300: hormone leaves, channels go back |
| bladder | 0 to 119 | 120 to 220: it fills and the tunnels close |

## Labels

- **tract:** liver .22,.15 · aorta (red) .52,.40 · vena cava (blue) .41,.40 · right kidney .22,.40 · left kidney .73,.38 · ureter .59,.55 · bladder .46,.77
- **kidney** (from 70): cortex .17,.42 · pyramid, medulla .25,.43 · cup (calyx) .38,.42 · renal pelvis .60,.47 · ureter .70,.65 · renal artery (red) .85,.40 · renal vein (blue) .85,.43
- **nephron:** glomerulus .34,.28 · proximal tubule .57,.26 · thin loop .43,.66 · thick ascending limb .52,.55 · macula densa, where the tube touches its filter .27,.33 · distal tubule .30,.46 · collecting duct .77,.70 · cortex .85,.15 · medulla .15,.85
- **glom:** entrance artery .06,.34 · exit artery .10,.50 · capillaries .40,.43 · podocyte (violet) .62,.33 · cup .58,.25 · start of the tubule .94,.44 · macula densa (ring of cells) .07,.44
- **barrier:** red cell .60,.12 · albumin (orange) .60,.34 · vessel lining with windows .63,.42 · basement membrane .50,.51 · podocyte foot .62,.59 · slit .50,.56 · urine space .50,.80
- **prox:** SGLT2 (teal) .48,.51 · sodium (yellow) and glucose (white ring) above the gate · brush border .50,.42 · pump (dark red) .22,.74 · blood side .50,.90 · drug (pink) from 172 on every gate
- **tal:** NKCC2 (blue) .50,.50 · sodium yellow, potassium violet, chloride green, water small blue · drug (pink) from 172
- **dct:** NCC (olive) .47,.50 · same colours · drug (pink) from 172
- **cd:** ENaC (orange) .35,.47 at 60 to 243 · potassium channel (violet) .56,.52 · aldosterone (cream) on its receptor (blue-grey) .56,.70 · spironolactone (pink) on the same receptor from 252 · amiloride (pink) .06,.43 from 302
- **water:** aquaporin (blue) .45,.52 at 60 to 243 · bubble with channels .50,.67 at 0 to 15 · ADH (pale pink) .33,.84 on its receptor (green) · blood and salty tissue .50,.90
- **bladder:** ureter .12,.25 · wave with a drop .11,.27 at 25 · slanting tunnel .29,.55 · jet .43,.55 at 25 · bladder muscle .22,.40 · sphincter .43,.70

## Script block to picture

Blocks 0 to 28 name their clip in `script.py`. For **nephron**: block 3 whole loop, block 9 frames 10 to 72, block 13 frames 72 to 110, block 18 frames 110 to 160, block 27 whole loop. For **glom** block 6, **barrier** block 8, **prox** blocks 11 and 12, **tal** blocks 15 to 17, **dct** block 20, **cd** blocks 22 and 23, **water** block 25 and **bladder** block 26, use the one-time part, then hold its end.
