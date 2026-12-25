# Agent 9: Germs and parasites

Branch: `agent-9`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 148 minutes of film.

## NOW: finish building films 70 and 68 (films 64 and 67 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 64 and 67 are approved. Finish film 70 (Worms from water), then film 68 (Fevers from animals and mosquitoes). Older jobs below are finished; do not repeat them.

**Repair before film 67, scene `throat`:** the windpipe runs down too far. It should fork into two bronchi at the level of the upper breastbone. The gullet runs behind it, and the spine behind the gullet. Film 64 needs no repair.

## START HERE: film 69 (READY TO RENDER)

1. `git checkout agent-9 && git pull origin main`
2. `tools/render_bg.sh films/69/jobs.txt`
3. Repeat `tools/wait.sh films/69/jobs.txt films/69/render` until it says OK (732 pictures, about 9 to 14 hours). Write nothing between checks.
4. After each finished scene folder, pack it, commit and push, so nothing is lost: `python3 tools/pack.py films/69/render/SCENE films/69/frames_packed`
5. At the end look at one contact sheet per scene, only for black, broken or missing pictures.
6. Write "RENDERED" in `films/69/STATUS.md`, commit, push `agent-9`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped.

## AFTER the main job is finished: corrected scenes

The scenes `mosq` and `sticky` were corrected by the main agent.
1. `git pull origin main`, then `tools/render_bg.sh films/69/jobs_fix.txt`
2. `tools/wait.sh films/69/jobs_fix.txt films/69/render/sticky2` until OK (212 pictures in all).
3. Pack each new folder (mosq2, sticky2) into `films/69/frames_packed` with `tools/pack.py`, `git rm` the old packs of the same scenes (without the 2) if they are there, commit, push.

## Film 64: Leprosy

- Folder: `films/64/`
- Story: A germ that loves cool nerves; why the hand stops feeling.
- PDFs: Leprosy
- Length: about 8 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 65: Viruses you breathe in

- Folder: `films/65/`
- Story: Influenza swaps its coat; measles, mumps, rubella and COVID; parvovirus and adenovirus.
- PDFs: Influenza measles mumps and other negative-strand RNA viruses; Rubella and coronavirus; Parvovirus B19 and adenovirus
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 66: Herpes and pox

- Folder: `films/66/`
- Story: A virus that hides in a nerve for life; the pox that vaccines defeated.
- PDFs: Herpesviruses and poxviruses; Poxviruses
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 67: Rabies and polio: riding the nerves

- Folder: `films/67/`
- Story: Two viruses travel by nerve: one to the brain, one to the spinal cord.
- PDFs: Rabies; Enteroviruses; Influenza measles mumps and other negative-strand RNA viruses
- Length: about 12 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 68: Fevers from animals and mosquitoes

- Folder: `films/68/`
- Story: Yellow fever, dengue and Ebola from forest to village to leaking vessel.
- PDFs: Zoonoses and viral haemorrhagic fevers; Hospital infection and emerging diseases
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Strong

## Film 69: Malaria

- Folder: `films/69/`
- Story: Mosquito bite, liver, red cell, burst, fever; why falciparum reaches the brain.
- PDFs: Malaria and other sporozoa
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 70: Worms from water

- Folder: `films/70/`
- Story: A snail, a swimmer, a worm pair in a vein; then liver, lung and gut flukes.
- PDFs: Trematodes
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 71: Fungi: from skin to lung

- Folder: `films/71/`
- Story: Ringworm and scalp, then spores breathed in when defences fall.
- PDFs: Superficial cutaneous and subcutaneous mycoses; Systemic and opportunistic mycoses
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Strong

## Film 72: Bad food

- Folder: `films/72/`
- Story: One meal, many germs: toxin on the plate or invasion in the gut.
- PDFs: Clinical bacteriology and foodborne disease
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Strong

## Film 73: Infection in skin and flesh

- Folder: `films/73/`
- Story: From impetigo to flesh-eating infection, layer by layer.
- PDFs: Soft tissue bacterial infections
- Length: about 10 minutes, or as long as the story needs
- 3D fit: Strong

