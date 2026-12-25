# Film 40: what each label should name, and where it is

Positions are x, y as a share of the picture (0,0 = top left). Left and right are the viewer's.

## Timing of each clip

| Clip | Loop part | One-time part |
|---|---|---|
| inhale | none, hold the end | 4 to 104 the droplet floats in, 112 to 160 the macrophage comes, 158 to 190 it swallows the rods |
| hide | 0 to 119 | 120 to 202 the rods multiply, 205 to 240 the cell bursts |
| form | none, hold the end | 0 to 160 the wall is built, 105 to 195 the centre dies |
| sleep | 0 to 119 | none |
| wake | none, hold the end | 0 to 130 T cells leave, 36 to 120 the centre melts, 134 to 222 it empties, 196 to 240 air enters |
| heal | none, hold the end | 8 to 110 the rods go, 60 to 215 the hole closes |
| first | none, hold the end | 10 to 70 focus, 62 to 116 node, 135 to 205 chalk |
| cavity | 121 to 240 (cough every 60 frames) | 0 to 108 the cavity forms |
| milia | none, hold the end | 0 to 98 rods arrive, 36 to 178 seeds grow |
| base | none, hold the end | 16 to 125 jelly spreads, 122 to 196 arteries narrow, 150 to 214 brain dies |
| vent | 0 to 59 | 58 to 122 jelly closes the way out, 90 to 215 the chambers swell |
| spine | none, hold the end | 2 to 40 rods arrive, 30 to 132 bone is eaten, 100 to 205 the spine folds, 92 to 226 abscess, 165 to 228 the cord is pressed |
| drug | 0 to 59 | 60 to 100 isoniazid, 112 to 170 ethambutol, 150 to 164 rifampicin, 190 to 236 pyrazinamide, 222 to 286 the wall opens |

## Labels

- **inhale:** droplet with rods .48,.23 at 40 · small airway .50,.15 · air sac .50,.50 · macrophage .30,.65 at 0 to 110 · capillary .50,.77
- **hide:** macrophage .25,.45 · bubble with rods .55,.46 · lysosome (dark) .75,.40 · nucleus .28,.60 · rods .55,.46
- **form, sleep:** dead centre (caseation) .50,.50 from 195 · rods (pink) .50,.50 · epithelioid cell .75,.45 · Langhans giant cell .42,.33 · T cell .50,.18 · signals (pale blue) .30,.28 · fibre capsule .90,.30 in sleep
- **wake:** melted centre .50,.48 at 110 · airway .85,.15 · pus .80,.20 at 170 · cavity .48,.48 from 225
- **heal:** cavity .48,.45 at 0 · scar fibres .52,.45 from 180
- **first:** first focus .20,.55 at 70 · lymph node at the root .40,.46 at 116 · chalk, same places, from 205
- **cavity:** cavity .32,.34 from 108 · rods leaving .50,.30 in each cough · windpipe .50,.27
- **milia:** seeds .25,.50 and .75,.50 from 150
- **base:** front of the brain .50,.25 · optic nerve .40,.46 · third nerve .40,.60 · grey jelly .50,.45 from 100 · artery .55,.57 · dead brain .08,.50 from 205 (the patient's right) · brain stem .50,.72 · cerebellum .25,.85
- **vent:** chamber (ventricle) .50,.45 · fluid (blue dots) .50,.55 at 0 to 59 · jelly .50,.64 from 110 · swollen chamber .48,.44 from 200 · skull .90,.45
- **spine:** front .05,.10 · vertebra .38,.30 · disc .38,.46 at 0 · cord .53,.40 at 0 · destroyed bone .38,.48 at 130 · hump .80,.45 from 205 · cold abscess .23,.62 from 215 · cord under pressure .55,.46 from 228 · aorta .17,.70
- **drug:** wax .50,.35 · sugar net (green) .30,.42 · inner net (grey blue) .60,.47 · cell skin .50,.53 · isoniazid (pink) .52,.62 from 100 · ethambutol (blue) .60,.43 from 150 · rifampicin (orange) .42,.77 from 164 · pyrazinamide (green) .50,.85 from 225 · reading machine .40,.75 · gene .80,.75

## Script block to picture

- Block 0 inhale 0 to 40. Block 1 inhale 0 to 110. Block 2 inhale 110 to 199.
- Block 3 hide loop. Block 4 hide 120 to 240.
- Block 5 form 0 to 150. Block 6 form 105 to 220. Block 7 first. Blocks 8 to 10 sleep loop.
- Block 11 wake 0 to 120. Block 12 wake 120 to 240. Block 13 cavity 0 to 240. Block 14 cavity loop.
- Blocks 15, 16 milia. Block 17 base 0 to 125. Block 18 base 120 to 219.
- Block 19 vent 0 to 219. Blocks 20, 21 vent 219, hold.
- Block 22 spine 0 to 130. Block 23 spine 100 to 205. Block 24 spine 165 to 235. Block 25 spine 235, hold.
- Block 26 drug 0 to 235. Block 27 drug 222 to 290. Block 28 drug 290, hold. Block 29 heal.
