# Film 50: what to label

Position = (across, down) in % of the picture, read from the review sheets. Frames are clip frames. White rings = glucose, amber clusters = insulin, in every clip.

| Clip | Blocks | Frames to use | Labels |
|---|---|---|---|
| pancreas (loop 120) | 0, 1, 18 | all | Pancreas, head (25, 53). Pancreas, tail (68, 38). Duodenum (12, 58). Stomach, see-through (60, 22). Spleen, behind (75, 38) |
| islet | 2, 17 | 0 to 45 | Beta cell, blue (45, 45). Alpha cell, orange (60, 38). Capillary (12, 34). Digestive tissue around (80, 80) |
| islet | 7, 8 | 45 to 239 | T cells, green edge, from frame 80. Alpha cells remain (30, 55) at the end |
| beta | 3, 16, 26 | 0 to 150 | Glucose gate (17, 33). Potassium channel (55, 25): shuts at 62 to 76. Calcium channel (85, 34): opens at 78 to 90. Mitochondria (25, 42). Insulin packets, amber, inside. Blood vessel (50, 81) |
| beta | 24 | 150 to 239 | The tablet, pink, on the potassium channel (55, 23) from 186. Few sugars outside |
| gate | 4, 5, 27, 28 | 4: 0 to 28. 5: 28 to 200. 27: 60 to 200. 28: 130 to 200 | Insulin receptor (40, 47). GLUT4 in bubbles (55, 68). GLUT4 in the surface, green, from 130. Muscle striations at the bottom |
| resist | 15 | 0 to 160 | Weak signal (42, 61) from 70. Only one bubble comes up. Sugar stays outside (50, 20) |
| liver | 6 | 0 to 130 | Liver cell (50, 35). Blood channel (50, 70). Insulin on its receptor from 85 |
| liver | 23 | 140 to 239 | Metformin, green, in the mitochondria from 175 |
| keto | 10, 11, 12 | 0 to 200 | Fat cell (28, 22), shrinks. Fatty acids, yellow. Mitochondrion (57, 55). Ketones, red-orange, in the blood (55, 80) from 100 |
| tubule | 9 | 0 to 145 | SGLT2 pumps, blue (50, 44). Urine side (50, 25). Blood side (50, 80). Water, blue drops, increases from 62 |
| tubule | 25 | 150 to 239 | Gliflozin, orange, on the pumps from 180. No sugar in the cells at the end |
| fat | 13 | 0 to 100 | Fat cell. Dying cell turns grey (43, 41) at 72 to 112 |
| fat | 14 | 90 to 200 | Macrophages, purple, ring closed by 170. Fatty acids to the vessel |
| vessel | 19 | 0 to 95 | Sugar on the red cell. One red cell breaks up at 62 to 100 |
| vessel | 20 | 95 to 239 | Lining cells (50, 36). Pericytes, grey-blue, disappear. Thick wall (50, 34) from 160. Leak, yellow, and red cells below from 185 |
| nerve | 21, 22 | 21: 0 to 175. 22: 150 to 200 | Nerve fibre (55, 40). Its own vessel (30, 38). Skin of the sole (50, 75). Dead fibres, grey, from 85. Nail from 150 |

Notes for the edit
- keto: fat cell and liver cell are drawn close together. In the body the fatty acids travel in the blood; the short red tube stands for that.
- beta: sugar is drawn above the cell for clarity. In the body it comes from the same capillaries.
- Block 26 (semaglutide): no separate drug is drawn; use beta 90 to 145.
- Blocks 24 and 16 use the same clip; the tablet must not be visible in block 16, so stop at 150.

## Long version (blocks counted from 0 in the new script.py)

The "Blocks" column above uses the old numbers; the clip name in each script line is what counts.

| Clip | Blocks | Frames to use | Labels |
|---|---|---|---|
| glycogen | 8, 9 | 8: 0 to 45. 9: 20 to 239 | Glycogen tree, white (45, 32). Glucagon, violet (45, 81) from 40. Receptor, brown (45, 73). Cutting enzyme, blue, from 72. Sugar gate, green (12, 73). Blood below |
| shrink | 22 to 25 | 22: 0 to 239. 23: 120 to 239. 24: 0 to 115. 25: 90 to 175 | Brain cell (30, 35). Water, blue. Blood vessel with sugar (50, 81). Cells small at 110, too large at 239 |
| retina | 41, 42 | 41: 0 to 122. 42: 122 to 239 | Optic disc (67, 43). Centre of sight (34, 45). Red dots from 22, larger bleeds from 62, yellow deposits from 80. New vessels at the disc from 126. Blood in front of the retina (55, 53) from 198 |
| kidney | 43, 44 | 43: 0 to 125. 44: 110 to 239 | Artery in (5, 40), wide from 70. Artery out (8, 52), wide from 190. Filter (58, 45). Albumin, green, from 72. Losartan, blue, from 126 |
| incretin | 56, 57, 59 | 56, 57: 0 to 120. 59: 140 to 239 | L cell, green (38, 27). GLP-1, teal. Enzyme DPP-4, grey-blue, on the vessel wall (72, 82). Drug, teal with golden tail, from 130 |
| baby | 61 to 63 | 61: 0 to 60. 62: 55 to 239. 63: 0 to 60 | Finger of the placenta (47, 60). Baby's vessel (33, 30). Mother's blood around it. Mother's insulin, amber, stays outside |
| needle | 60, 64 to 66 | 60, 64: 0 to 239. 65: 110 to 239. 66: 0 to 60 | Skin (15, 28). Fat (15, 45). Muscle (50, 90). Insulin groups of six, orange, from 46. Capillary (20, 71) |
| hypo | 68, 69 | 68: 0 to 165. 69: 100 to 239 | Nerve cell (45, 35). Signals, white, stop at 150 and come back from 190. Capillary (50, 80) |

Borrowed clips, already approved: "43 sglt" = film 43, clip sglt. "23 foot" = film 23, clip foot (block 46: 0 to 150, block 47: 150 to 240). "02 art_grow" = film 02, clip art_grow.

Old clips in new blocks: islet 11: 45 to 200; 12: 200 to 239 (killers present, beta cells gone); 36: 0 to 45. beta 14: 90 to 145; 34: 0 to 150. tubule 16: 62 to 145. keto 18, 20, 70: 100 to 200. fat 28, 29: 0 to 100 and 90 to 200. resist 31: 60 to 160. gate 33: 130 to 200. nerve 48: 85 to 145. vessel 51: 95 to 239. liver 53: 175 to 239. pancreas 38, 71: loop.
