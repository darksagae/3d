# Agent 7: Hormones, reproduction and sexual infections

Branch: `agent-7`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 149 minutes of film.

## NOW: finish building films 51 and 62 (films 50 and 48 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 50 and 48 are approved. Finish film 51 (The cycle, the egg and the sperm), then film 62 (Syphilis: the great pretender). Older jobs below are finished; do not repeat them.

No repairs needed.

## START HERE: film 49 (READY TO RENDER)

1. `git checkout agent-7 && git pull origin main`
2. `tools/render_bg.sh films/49/jobs.txt`
3. Repeat `tools/wait.sh films/49/jobs.txt films/49/render` until it says OK (556 pictures, about 7 to 11 hours). Write nothing between checks.
4. After each finished scene folder, pack it, commit and push, so nothing is lost: `python3 tools/pack.py films/49/render/SCENE films/49/frames_packed`
5. At the end look at one contact sheet per scene, only for black, broken or missing pictures.
6. Write "RENDERED" in `films/49/STATUS.md`, commit, push `agent-7`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped.

## Film 47: The master gland

- Folder: `films/47/`
- Story: Hypothalamus, pituitary and adrenal: messages leaving, arriving and switching off.
- PDFs: Hormones hypothalamus and pituitary; Autoimmune endocrine disease
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Strong

## Film 48: The thyroid

- Folder: `films/48/`
- Story: Iodine goes in, hormone comes out; Graves, Hashimoto, goitre and nodules.
- PDFs: Thyroid and parathyroid; Thyroid gland pathology
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 49: Living bone

- Folder: `films/49/`
- Story: Builder and digger cells, calcium control, osteoporosis and its drugs.
- PDFs: Agents affecting bone homeostasis; Thyroid and parathyroid
- Length: about 10 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 50: Sugar, insulin and body fat

- Folder: `films/50/`
- Story: Insulin opens the gate; type 1 and type 2 fail differently; vessels suffer; drugs step in.
- PDFs: Carbohydrates and diabetes mellitus; Drugs used in diabetes mellitus; Obesity; Autoimmune endocrine disease
- Length: about 25 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 51: The cycle, the egg and the sperm

- Folder: `films/51/`
- Story: One month in the ovary and womb; how contraception stops it; why conception fails.
- PDFs: Reproductive hormones; Contraceptives; Infertility
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 52: Womb, cervix and breast

- Folder: `films/52/`
- Story: Fibroids and endometriosis; HPV turning cervix cells; a breast lump from duct to spread.
- PDFs: Upper female genital tract disorders; Diseases of the female genital tract; Cervical and breast carcinoma; Breast disorders
- Length: about 25 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 62: Syphilis: the great pretender

- Folder: `films/62/`
- Story: One corkscrew germ over thirty years, from sore to brain, and to an unborn baby.
- PDFs: Syphilis; Neurosyphilis; Chronic and granulomatous inflammation
- Length: about 12 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 63: Infections passed by sex

- Folder: `films/63/`
- Story: The healthy vagina, then gonorrhoea, chlamydia, chancroid and warts.
- PDFs: Bacterial vaginosis and genital warts; Chancroid and granuloma inguinale; Gonorrhoea, chlamydia and LGV
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Perfect

