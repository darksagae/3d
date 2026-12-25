# Film 3: which clip for which block, and pointers

Places are (from left, from top) as parts of the picture. Blocks are counted from 0. "Loop" = frames that may repeat.

## Clip for each block (long version, 65 blocks)

New clips are in `jobs_more.txt`. Frames of the old clips have not changed.

| Block | Clip | Frames |
|---|---|---|
| 0 | lungs | 60 to 239, loop 180-239 |
| 1, 64 | pump | loop 0-39 |
| 2 | sarc | 0 to 199: 0-39 normal, 40-80 is stretched, 80-199 pulls harder (loop 80-119) |
| 3 | sarc | loop 80-119, then `dig` 0-40 for the calcium |
| 4 | beta | 0 to 199: noradrenaline lands 8-55, signal from 45, calcium and stronger threads from 60 |
| 5, 6, 7 | stiff | 0 to 120 wall thickens (block 5), loop 160-199 (blocks 6, 7) |
| 8, 10, 11, 13 | dilate | 0 to 199 (block 8), then loop 200-239 |
| 9 | scar | 0 to 219: hormones land 10-60, first cell dies 56-130, second 92-166, collagen grows 50-205 |
| 12 | mend | 0 to 200 (a heart that recovers) |
| 14 | lungs | 0 to 180, fluid climbs from the bases |
| 15 | xray | 0-30 normal, 30-90 heart widens, 80-130 upper vessels, 120-182 haze from the middle, 168-228 corners hidden |
| 16, 17 | flood | 0 to 100 (wall swells, first water), 100 to 200 (flood, froth) |
| 18 | lungs, then flood | lungs 60-180 as the classes get worse |
| 19, 20, 21 | liver | 0 to 160, loop 160-199. Block 20: pointer on the high neck vein |
| 22, 23 | leg | 0-60 swells, 92-128 thumb presses, 150-199 pit stays. Block 23: 0-60 |
| 24, 25 | squeeze | 0 to 120, loop 120-159 only for blood; use slowly |
| 26 | bnp | 0 to 179: wall stretches 8-44, hormone from 24, neprilysin cuts from 80 |
| 27, 30, 53, 63 | dilate | loop 200-239 |
| 28 | echo | 0-79 healthy, 80-150 stretches, 160-199 weak beat (loop) |
| 29 | echo | loop 160-199 |
| 31, 32 | dry | 0 to 160; block 32 from 60 |
| 33 | squeeze | loop 120-159 (tight vessel, cold hands) |
| 34, 35, 36 | tubule | 0-80 carriers work, 60-110 drug sits, 110-200 salt and water stay. Block 36: 0-60, the salt goes back |
| 37, 38, 39, 49 | open | 0-50 drug sits in the enzyme, 56-146 the vessel opens. Block 49: only 56-159 and no pointer on the enzyme |
| 40 | nep | 0 to 179: drug sits 14-70, whole hormones flow on, vessel opens 70-165 |
| 41, 44, 48, 62 | mend | 0 to 200, loop 200-239 (block 62: from 100) |
| 42, 43 | betablock | 0 to 219: blocker sits 46-100, cell calms 62-120, two receptors come back 132-202 |
| 45 | mra | 0 to 199: drug sits 34-95, fibroblasts go quiet 60-130 |
| 46, 47 | sglt | same timing as tubule |
| 50 | dig | 0-40 weak beat, 40-150 more calcium, loop 160-199 |
| 51 | film 6: af, then af_slow, then clot | the approved clips of film 6 |
| 52 | film 6: vf, shock, pace | pace has the normal wire, not the extra wire of the script |
| 54 | tubule, then dilate | tubule 0-60 (salt goes back into the body), then dilate loop 200-239 |
| 55, 56, 57 | vsd | 0 to 159, loop 120-159. Pointer on the hole |
| 58 | blue | 0-40 bright blood to the right, 40-130 right wall gets thick, from 130 dark blood to the left, loop 200-239 |
| 59 | blue | loop 200-239. The narrow way to the lungs of Fallot is not shown |
| 60 | scale | 0-160, needle climbs 20 to 110 |
| 61 | leg, then lungs | leg 0-60, lungs 0-60 |

## Pointers for the new clips

| Clip | Pointers |
|---|---|
| beta, betablock | green: beta receptor; violet: noradrenaline; blue-grey: calcium channel; blue balls: calcium; yellow-green dots: signal; yellow: beta blocker |
| scar, mra | red bands: muscle cells; violet spindles: fibroblasts; orange: aldosterone and angiotensin; pale threads: collagen; yellow: spironolactone |
| xray | heart shadow, upper vessels, haze, hidden corner. The patient's left is on the right of the picture |
| bnp, nep | green rings: natriuretic peptide; violet: neprilysin; yellow: sacubitril |
| echo | probe at the top; right side of the picture: left ventricle, below it left atrium; left side: right ventricle, right atrium |
| vsd, blue | hole in the septum, right ventricle on the left of the picture |

## Labels

**pump, stiff, dilate, mend** (four chambers; the person's right is on the left of the picture)
- Right atrium (.14,.40) · Right ventricle (.42,.57) · Left atrium (.40,.30) · Left ventricle (.70,.50)
- Mitral valve (.55,.43) · Wall of the left ventricle: stiff (.85,.50), dilate (.92,.55)
- Scar: dilate from frame 100, pale patches in the outer wall (.92,.58)

**sarc, dig**
- Thick thread (myosin): red rods in the middle · Thin thread (actin): sand coloured twisted strings from both sides · Z line: grey sheets left and right · Calcium: small light blue balls

**lungs** · Trachea (.50,.17) · Heart (.55,.45) · Fluid at the base (.22,.55) from frame 80

**flood, dry**
- Air sac (.50,.45) · Capillary (.90,.45) · Oxygen: small pale pairs in the air · Swollen wall: ring just inside the capillary, frames 30-90 · Fluid (.50,.60) from frame 100 · Froth (.50,.36) from frame 170

**liver** · Neck vein (.42,.17) · Right side of the heart (.46,.42) · Liver (.30,.62) · Lower great vein (.49,.76)

**leg** · Swollen ankle (.60,.55) frame 60 · Pit (.57,.44) from frame 150

**scale** · Needle (.46,.67) · Swollen ankle (.35,.35)

**squeeze, open**
- Muscle ring: red beads outside the wall, top (.60,.33) · Nerve: cream string on top (.50,.31) · Noradrenaline: violet dots under the nerve (.75,.36)
- ACE: blue enzyme on the lower wall (.55,.55) · Angiotensin one: pale chain · Angiotensin two: orange chain leaving through the lower wall · ACE inhibitor (open): yellow, inside the blue enzyme from frame 50

**tubule, sglt**
- Urine side: above the membrane · Cell: below · Carrier (.38,.47) · Sodium: yellow · Potassium: violet · Chloride: green · Water: small light blue · Sugar (sglt): white rings · Drug: pink ring, in the carrier from frame 110

The drug molecules are symbols, not exact structures. In `tubule` the ion counts per carrier are correct: 1 sodium, 1 potassium, 2 chlorides.
