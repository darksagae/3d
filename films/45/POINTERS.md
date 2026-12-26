# Film 45: clips, timing and labels

Positions are x,y in per cent of the picture (0,0 = top left; 100,100 = bottom right). F = picture number in the clip.

## Which clip for which block of script.py

| Block | Clip and pictures |
|---|---|
| tree F, tree M | tree, loop 0-118 |
| rbc F | rbc 0-220 (iron leaves about F 110, green about F 165, yellow about F 215) |
| rbc M | rbc 0-90, forward and back |
| leak F | leak, loop. Point at a yellow piece on blue albumin |
| hepato M (first), F | hepato, loop 0-118 |
| neo F | neo 0-160 |
| neo M | light, loop 0-118 |
| stone M | stone 0-200 |
| stone F | stone_chol, loop 0-118 |
| stuck F (first) | stuck 0-55, forward and back for "when the stone falls back" |
| stuck M | stuck 55-110 |
| stuck F (second) | stuck 110-240 |
| drain M | drain 0-115 |
| drain F | drain 118-240 |
| hepato M (blood tests) | hepato, loop. Point at ALT, then at alkaline phosphatase |
| factory F, M | factory, loop 0-118 |
| leak M | leak, loop 0-118 |
| leak_low (three blocks) | leak_low 0-80; 80-160; 100-160 forward and back |
| factory_il6 F / M | factory_il6 0-110 / 110-200 |
| run F / M | run 0-128 / 128-160, held at the end |
| leak_infl | leak_infl 0-160 |
| last tree F | tree, loop |

## Labels

- **tree**: liver (22,42); green = bile ducts (40,45); blue-white = proteins, going up into the great vein (54,20); gallbladder (35,53); bile duct (39,59); pancreas (43,59); duodenum (36,66); stomach (73,53).
- **stuck**: stone in the neck of the gallbladder F 20-55; wall red F 60-110; stone at the end of the common duct from F 114; liver yellow-green from F 200.
- **rbc**: macrophage (50,45), nucleus (36,39); red cell being eaten (62,65 at F 60); haem = red ring (50,46 at F 118), iron = orange ball (62,41 at F 118); biliverdin = green (50,47 at F 165); bilirubin = yellow (50,42 at F 215), albumin = blue (55,60 at F 215).
- **leak, leak_low, leak_infl**: capillary (50,33); albumin = blue; antibodies = pink Y; bilirubin = yellow, on albumin (leak only); wall (50,45); tissue (50,62); lymph vessel (50,83); water = small pale blue. In leak_infl: gaps (30,45 and 62,45), white cells come out from F 60.
- **hepato**: blood (50,15); albumin with yellow bilirubin (45,22); window lining (50,30); liver cells (15,50 and 85,50); enzyme = violet (22,47 and 77,46); sugar acids = white rings; bile canal (50,56); pump = teal (40,56 and 60,56); ALT = small pink dots in the cells (80,62); alkaline phosphatase = small blue dots at the canal edge (50,50).
- **neo**: blood vessel (50,23); free bilirubin = yellow without blue; nerve cells (40,56), yellow from F 100.
- **light**: blue light (50,15); skin (50,45); bilirubin = yellow; changed bilirubin = pale (45,52); blood vessel (50,72).
- **stone**: gallbladder (50,45); crystals F 30-90; black stones (50,72 at F 200). **stone_chol**: pale stones (45,62); cholesterol crystals = white plates (45,30).
- **drain**: bile duct (36,30); stone (36,58); bacteria = violet rods (36,35 at F 110); blood vessel (78,30); bacteria in the blood from F 60; pancreas = tan lobes (10,30); the opening, papilla (37,69); duodenum (50,85); camera (75,90 at F 150); basket (37,60 at F 180); stone out (45,82 at F 220).
- **factory**: blood (50,15); cell membrane (50,29); bubbles with albumin (60,37); Golgi = packing station (70,50); folded sheets = rough ER (50,75), dots = ribosomes, albumin = blue inside.
- **factory_il6**: interleukin six = pale yellow (50,12); its receptor = teal (26,26 and 47,26); C reactive protein = orange rings (35,35 at F 170); fibrinogen = gold rods (52,38 at F 170).
- **run** at F 160: lanes: normal (22,28), nephrotic (49,28), myeloma (77,28). Left lane from below: albumin (22,69), alpha one (22,61), alpha two (22,55), beta (22,48), gamma cloud (22,36). Middle: alpha two strong (49,55). Right: the sharp myeloma band (77,38).

# Long version (26 December): new and moved blocks

script.py now has 70 blocks. The table above still holds for the old ones. New blocks, in order of the script:

| Block (first words) | Clip and pictures |
|---|---|
| Esther noticed it first | leak, loop (yellow on blue albumin) |
| Follow that drop / A small part of it | colon, loop 0-118 |
| There is also a harmless way (Gilbert) | hepato, loop, point at the enzyme |
| Bile has a second job / The claws catch / A newborn has almost no | vitk 0-70 / 70-160 / 0-70 slowly |
| Yellow on the first day / The Coombs test | antib 0-90 / 90-170 |
| Do not judge the level | light, loop |
| And there is one yellow baby / So every baby | atresia 0-112 / 112-220 |
| Ultrasound finds a stone | stone 140-200, forward and back |
| Then the pain moves to the middle | stuck 150-240 |
| The duct is open / The surgeon looks / The gallbladder comes away | chole 0-10 slowly / 10-134 / 134-200 |
| Between the two beds / At a normal dose / On the first day / By vein | para 0-60 / 20-140 / 100-160 / 145-216 |
| The height of the ALT | hepato, loop, point at ALT |
| So remember the picture (liver failure) | factory, loop |
| Albumin is only one / In some people | serpin 0-170 / serpin_stick 0-150 |
| Others are carriers | factory, loop |
| Go down into one / In Moses / And albumin does not leave alone / First we looked / His mother learned | filter 0-46 / 46-130 / 90-160 / 130-240 / 200-240 forward and back |
| Two more follow | factory_il6 110-200 |
| If the whole gamma cloud | run 128-160, held |
| And always count / If it is simple cirrhosis | leak_infl 50-160 / leak_low 60-160 |
| Fluid around the lung / Pressure means the heart | pleura 0-125 / 125-200 |
| The last fluid / So when it is cloudy / If the cells are lymphocytes | csf 0-60 forward and back / 60-200 / 150-200 forward and back |
| Do you see the pattern | leak, loop |

## Labels, new clips

- **colon**: bacteria = coloured rods (35,40); bilirubin green at the left, yellow in the middle, brown at the right; white rings = sugar acids; stool (88,52); wall with glands (50,68); blood vessel (50,85).
- **vitk**: clotting factor = blue (52,28); enzyme = violet; vitamin K = yellow; claws = red; calcium = white; platelet membrane (50,66 to 70); the second factor, without claws, passes from F 85.
- **antib**: antibodies of the mother = violet Y; red cells of the baby; macrophage of the spleen (50,66); bilirubin = yellow, from F 110.
- **atresia**: liver, cut (50,15), green from F 60; small bile ducts (50,18); big bile duct (50,60), closed at F 112; loop of gut joined to the liver (50,60 from F 172).
- **chole**: gallbladder with stones (38,58); cystic duct (57,38) and artery, red (50,36), each with clips; big bile duct (62,45), stays whole; gallbladder leaves from F 136.
- **para**: paracetamol = white; tag = pale ring; poison = red; glutathione = green; mitochondria = brown ovals with folds; acetylcysteine = blue, from F 146.
- **serpin**: elastase = red; elastic fibres = gold (50,75); neutrophil (15,52); alpha one antitrypsin = blue with a yellow loop; air sac behind (52,22). **serpin_stick**: grey traps in chains, inside the folded sheets of a liver cell; the few good ones = blue.
- **filter**: blood (50,15); lining with windows; mesh = yellow band; feet and slits just below it; podocytes = pale cells; urine space (50,75); albumin = blue, leaks from F 64.
- **pleura**: seen from the front, so the patient's left is on the right. Fluid = yellow (80,60); lung pushed up (75,40); heart (58,50); needle F 128-212.
- **csf**: fluid (50,25); tight cells with yellow zips (50,55); blood (50,72); glucose = white rings; bacteria = green rods from F 62; neutrophils from F 90; albumin in the fluid from F 100.
