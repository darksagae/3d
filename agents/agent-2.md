# Agent 2: Blood

Branch: `agent-2`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 161 minutes of film.

## NOW: finish building films 11 and 13 (films 9 and 16 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 9 and 16 are approved. Finish film 11 (The journey of iron), then film 13 (Sickle cell and the cells that burst). Older jobs below are finished; do not repeat them.

No repairs needed.

## START HERE: two corrected scenes of film 2 (READY TO RENDER)

Part 2 is done, thank you. The jump you found in `art_clot` is corrected, and the same fault in `art_lysis` too.

1. `git checkout agent-2 && git pull origin main`
2. `tools/render_bg.sh films/02/jobs_flow.txt`
3. `tools/wait.sh films/02/jobs_flow.txt films/02/render/art_clot2` until OK (117 pictures in `art_clot2` and `art_lysis2`, about 1.5 to 2 hours). Write nothing between checks.
4. Check one contact sheet per scene for sudden jumps, black or missing pictures.
5. `python3 tools/pack.py films/02/render/art_clot2 films/02/frames_packed` and the same for `art_lysis2`. Keep the old `art_clot` pack (frames 0 to 44 are still used).
6. Commit, push `agent-2`. The open pull request updates itself. Then stop and wait.

## Film 9: Where blood is born

- Folder: `films/09/`
- Story: Inside the marrow: one stem cell becomes every blood cell.
- PDFs: Haemopoiesis; Haemopoietic agents; Complete haematology and transfusion lecture notes
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 10: Reading a drop of blood

- Folder: `films/10/`
- Story: A drop goes from finger to tube to analyser to microscope; each red cell shape explained.
- PDFs: Introduction to haematology and samples; Haemoglobin blood counts and red cell indices; Anaemia overview compensation and red cell shapes
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Strong

## Film 11: The journey of iron

- Folder: `films/11/`
- Story: Gut wall to transferrin to marrow; the stores empty and the cells turn small and pale.
- PDFs: Iron metabolism and sideroblastic anaemia
- Length: about 12 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 12: B12, folate and the giant cells

- Folder: `films/12/`
- Story: Stomach, intrinsic factor and ileum; without B12 the DNA stops and the nerves suffer.
- PDFs: Megaloblastic anaemia
- Length: about 10 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 13: Sickle cell and the cells that burst

- Folder: `films/13/`
- Story: The finished sickle film grows to include spherocytosis, G6PD, thalassaemia and antibody attack.
- PDFs: Haemolytic anaemias; Autoimmune blood disorders
- Length: about 25 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 14: The empty marrow

- Folder: `films/14/`
- Story: A busy marrow turns to fat; infection and bleeding follow; a transplant refills it.
- PDFs: Aplastic anaemia and marrow failure
- Length: about 8 minutes, or as long as the story needs
- 3D fit: Strong

## Film 15: The spleen: the body's filter

- Folder: `films/15/`
- Story: Red cells squeeze through slits and old ones are eaten; what happens when it grows or is removed.
- PDFs: Disorders of the spleen
- Length: about 8 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 16: How bleeding stops

- Folder: `films/16/`
- Story: Cut vessel, platelet plug, the clotting chain; then haemophilia and low platelets.
- PDFs: Haemostasis; Immune thrombocytopenia
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 17: The clot that travels

- Folder: `films/17/`
- Story: A clot grows in a leg vein, breaks off and blocks a lung; each blood thinner cuts one step.
- PDFs: Thrombosis and thrombophilia; Anticoagulants
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 18: White cells and leukaemia

- Folder: `films/18/`
- Story: Normal defenders, then one gene swap and the marrow is crowded out.
- PDFs: Disorders of white blood cells; Leukaemia; Leukaemias; Myeloproliferative neoplasms
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 19: Lymphoma and myeloma

- Folder: `films/19/`
- Story: Inside a lymph node, then a plasma cell that floods the blood and dissolves bone.
- PDFs: Lymphadenopathy and non-Hodgkin lymphoma; Multiple myeloma
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

