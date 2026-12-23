# Source: the request, verbatim

Provenance: pasted into a Claude Code session by Dan Brown (brown.d), 2026-12-23. Kept unchanged
below. The document was itself drafted with AI assistance; its structural claims were re-checked
against the coordinates before building (see `../brief.md`, "Claims verified numerically"), and one
PDB code in it is wrong — see the note at the end of this file.

---

# Brief: MLKL activation and a hetero-FRET oligomer-state meter

## The request

Make a scientific animation of MLKL activation, ending in the hetero-FRET
readout of a sensor we are proposing to build. 25–35 s, narrative, 1920×1080,
24 fps, labelled and clean versions, MP4 + WebM + posters. Audience: grant and
fellowship reviewers — scientists, not necroptosis specialists. The film has to
be beautiful and it has to be defensible: every beat carries an evidence tag,
and the illustrative beats say so on screen.

## The one idea

Phosphorylated MLKL leaves RIPK3, opens, and assembles — and a C-terminal
mNeonGreen/mScarlet3 pair turns that assembly into light.

Causal chain, one sentence: RIPK3 phosphorylates the MLKL activation loop →
MLKL dissociates and extends → two protomers dimerise back-to-back through the
pseudokinase domain, bringing the C-terminal fluorophores within Förster range
→ energy transfers from mNeonGreen to mScarlet3 → the dimers build higher-order
oligomers that engage the plasma membrane and permeabilise it.

## Structures and evidence levels

**Species decision, stated up front and labelled on screen: the film runs on a
mouse structural backbone, because mouse is the only species with a full-length
experimental MLKL structure.** Residue labels give mouse numbering with the human
equivalent in brackets where the vault records a pairing. The dimer beat is the
one hybrid — the only experimental back-to-back dimer is human — and it is
tagged as such.

| Beat | Structure | Evidence level |
|---|---|---|
| 1. RIPK3:MLKL heterodimer | **4M69** (mouse MLKL:RIPK3, activation-loop helix repositioned) | experimental |
| 1–3. MLKL itself | **4BTF** (mouse full-length MLKL, autoinhibited, plug engaged) | experimental |
| 3. Extension / open state | morph 4BTF closed → open | **illustrative** — interpolation, label it |
| 4. Back-to-back dimer | **8SLZ** (phosphorylated human MLKL pseudokinase, back-to-back dimer); **6LK5** (T357E/S358D phosphomimetic) as a cross-check | experimental, **but human** — label the species switch |
| 5. Higher-order oligomer | Meng *et al.* AlphaFold-Multimer tetramer, validated for overall shape only by negative-stain EM; SAXS envelope D<sub>max</sub> **170 Å** (Petrie *et al.*, native MS 216,190 Da, AUC 3.5 S monomer / 8.2 S tetramer) | **model** — say "model, shape-validated only" |
| 6. Membrane engagement and permeabilisation | no structure exists | **illustrative** — procedural bilayer, say "no MLKL pore structure exists" |
| Tags | mNeonGreen (5LTR-class) and mScarlet3 (8C4P-class) β-barrels | experimental coordinates, fusion geometry illustrative |

Do not use 7MON, 7JW7 or 7JXU for any assembly beat — 7MON is a RIPK3:MLKL
complex built on MLKL 190–471 (pseudokinase only, no 4HB, no brace) and the
other two are monobody-bound monomeric pseudokinase domains. All three are
monomeric MLKL.

## The construct being animated

MLKL–(EAAAK)₃–mNeonGreen (donor) and MLKL–(EAAAK)₃–mScarlet3 (acceptor), both
**C-terminal**, co-expressed, one of each per dimer.

**The C-terminus is not a preference, it is the only option, and the film should
make that visible.** N-terminal tags on MLKL are a validated dead end: an
eight-residue FLAG tag abolishes necroptosis reconstitution; a ~9 kDa 3×Myc tag
leaves MLKL phosphorylated and partly oligomerising but gives no membrane
translocation and no death; 27 kDa mEos2 is expressed, phosphorylated,
oligomerising and dead as an executioner. The register fails at every size.
The brace coiled-coil (F148–L176, human numbering) is the oligomerisation
element itself and is hard keep-out. So the barrels go on the tail, and the
film should show them there from the first frame — present and inert through
beats 1–3, so the reviewer sees they are carried, not conjured.

**The (EAAAK)₃ linker must be drawn as a rigid helix, not a floppy tether.**
It is there to couple the barrel's transition dipole to the protein; a (GS)ₙ
spacer would let the barrel tumble independently and destroy the measurement.
Draw it as the helix it is.

**Draw the barrels to scale and do not flatter them.** A β-barrel is roughly
2.4 × 4 nm against a Förster radius of 4.5–5.0 nm. That ratio is the hardest
fact in this design and a reviewer will go looking for it — the film is stronger
for showing it honestly than for hiding it behind glowing blobs. Draw the
chromophore ball-and-stick inside each barrel.

## Beats

Target 28 s at 24 fps. Timings are a starting point; adjust for readability.

**1. The resting heterodimer (0–5 s).**
Open on MLKL bound to RIPK3 (4M69). MLKL is autoinhibited: the first brace helix
(mouse α5 / human H6) lies in the groove against the 4HB, the plug engaged —
at the apex, F148 packs against C86 (human numbering). Hold the camera close.
mNeonGreen and mScarlet3 are visible on the tails of two separate MLKL molecules,
far apart, dark. Thermal motion on, at literature rates.

**2. Phosphorylation and dissociation (5–10 s).**
RIPK3 phosphorylates the MLKL activation loop — **S345, S347, T349 (mouse);
T357, S358 (human)**. Mark the sites before and after. The interface releases
and MLKL leaves. In the human complex that interface is a defined set of salt
bridges (MLKL K372–RIPK3 E225 and –pS227, MLKL E418–RIPK3 R236, MLKL R333–RIPK3
pT224, with MLKL F386 required against the RIPK3 C-lobe) — show one or two of
them breaking rather than a vague separation.

**3. Opening and extension (10–15 s).**
The pseudokinase domain toggles to the closed/active-like conformation and the
4HB–pseudokinase interdomain angle opens. The brace helix leaves the 4HB groove
and the molecule extends. Use the measured interdomain angle as the morph
coordinate, and **report the number on screen**: Markov-state modelling of mouse
MLKL gives closed 65.2° → transition 70.5° → open 92.3°. Note in the production
record that a second MD study of a cross-species chimeric human model reports
the angle closing rather than opening on phosphorylation (112° → 100°); the two
use different vector definitions and the angle is not a settled reaction
coordinate. Pick the mouse numbers, since the backbone is mouse, and say so.

Flexibility increases in two helices as this happens — mouse α2 (228–243) and
the α5 activation-loop helix (339–347) — the same elements RIPK3 displaces.
If it reads, let those two move more than the rest.

**4. Dimerisation and the FRET event (15–20 s). This is the payoff shot.**
Two extended MLKL molecules — one green-tagged, one red-tagged — meet
back-to-back through the pseudokinase domain. Name the interface: H223, R224,
E258, P260, R264, F266 (the residues the AAAGAA mutant replaces), plus the R315
and D460 contacts seen in 8SLZ. This is the step required for full-length
oligomerisation.

As the C-termini come together, mNeonGreen's emission transfers to mScarlet3:
the green barrel dims, the red brightens. Make the transfer a physical event
between the two chromophores, not a generic glow. **Measure and display the
actual C-terminal separation from the 8SLZ dimer against a drawn Förster radius
sphere** — compute it, don't assume it. If the separation exceeds R₀, show that
and say so in the record; do not animate transfer the geometry forbids.

**5. Higher-order oligomers (20–24 s).**
Dimers build into the tetramer and beyond. Convey the daisy-chain arrangement
and its **170 Å D<sub>max</sub>** — the assembly is extended, not a compact ball.
Keep the label "model, shape-validated by negative-stain EM only" on screen for
this beat. A second green/red pair joining the growing assembly is fine, but
the transfer that was earned at the dimer is the one to keep lit.

**6. Membrane and death (24–28 s).**
The assembly translocates to the plasma membrane and engages it through the
4HB lipid-binding cluster — mouse E102/K103, R105/D106, E109/E110, L112–L115;
human D107/E111. Use a procedural bilayer. The 4HB inserts, lipids splay, and
ions flood through. Label it **illustrative**: no structure of membrane-engaged
or oligomeric MLKL exists in any species. Fade on the membrane — do not pull
out to a whole cell. The film stays at molecular scale throughout.

## What the film must not claim

- Do not show a pore of defined architecture. There isn't one.
- Do not present the tetramer or polymer as resolved structures.
- Do not let mNeonGreen and mScarlet3 transfer at a distance the coordinates
  don't support. The FRET beat is only worth animating if it's measured.
- Keep the species switch at beat 4 visible. A reviewer who spots an unlabelled
  mouse→human cut stops trusting the rest.

## Look

Studio molecular look on a pale backdrop, shallow depth of field. Colour by
domain — 4HB, brace, pseudokinase distinct — with RIPK3 in a desaturated
neutral so MLKL owns the frame. The only saturated colours in the film are
mNeonGreen's green and mScarlet3's red; everything else gives way to them, so
that when the transfer happens at beat 4 it is the only thing on screen that
has changed colour. Phosphosites get a single warm accent at the moment of
marking.

Thermal motion on one clock throughout, at literature rates, per docs/motion.md.

## Deliverables

1920×1080, 24 fps, ~28 s. Labelled and clean MP4 + WebM, three posters
(resting heterodimer, the FRET moment, the membrane). A production record
tagging every beat experimental / model / illustrative, with the computed
numbers: the interdomain angle path, the C-terminal separation in the 8SLZ
dimer against R₀, the worst morph bond deviation, and the motion statistics.

---

## Correction found on checking (2026-12-23)

**mScarlet3 is not "8C4P-class".** PDB **8C4P** is *CdaA–compound 7 complex*, a bacterial
diadenylate cyclase, with no fluorescent protein in it. The crystal structure of mScarlet3 is
**7ZCT** ("Structure of the red fluorescent protein mScarlet3 at pH 7.5", 1.33 Å), confirmed by
RCSB full-text search and used throughout this project. mNeonGreen's **5LTR** in the request is
correct.
