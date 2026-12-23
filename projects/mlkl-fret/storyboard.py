"""Storyboard of the MLKL hetero-FRET film (pure data, shared by mlkl_fret.py and the label pass).

Approved brief: projects/mlkl-fret/brief.md. The film is illustrative throughout — it shows the
most ideal FRET scenario for a sensor that does not yet exist. Evidence levels live in record.md
and in mlkl_fret.py's header, and are NOT drawn on screen (Dan's rule, ATOM 2026-12-22): the
labelled pass carries one caption per beat, the motion clock, and pointers.

Eight beats, 840 frames at 24 fps (35.0 s). Restaged from Dan's look feedback, 2026-12-23: the film opens on
one untagged MLKL, the two fluorescent proteins then join two copies, and only the mNeonGreen-tagged copy is
followed through RIPK3 until dimerisation brings the mScarlet3-tagged one back. One continuous mouse body
throughout; from 'opening' on it is extended onto the supplied human tetramer's own chain conformation, so the
dimer and the assemblies carry that model's geometry. The 'dimer' caption names the switch.

Two measurements changed this storyboard after it was first approved (Dan, 2026-12-23, both recorded in
brief.md):
  - The supplied tetramer is CLOSED: its four 4HBs all pack into one cluster (pairwise 2.1-4.1 A), so there
    is no spare 4HB contact to chain another dimer onto. The oligomer beat therefore ends with several tetramers
    converging on the membrane, not with an 8-mer.
  - The supplied tetramer's chains are EXTENDED, not hinge-opened: 4HB centroid 141-152 A from the
    pseudokinase centroid, Rg 65-69 A, against 45.6 A and 26.4 A for 4BTF. ANGLE_PATH below is therefore
    measured and reported along the morph, not used to drive it.
"""

FPS, FRAMES, RES = 24, 840, (1920, 1080)
SAMPLES = 128

# ----------------------------------------------------------------------------- structures
PDB_MLKL = '4BTF'          # mouse full-length MLKL, autoinhibited: the body throughout
PDB_COMPLEX = '4M69'       # mouse RIPK3 : MLKL pseudokinase, with ANP: the bound pose and the nucleotide
PDB_DIMER = '8SLZ'         # human phosphorylated pseudokinase; dimer via crystal operator 4_566
PDB_DONOR = '5LTR'         # mNeonGreen, chromophore CR2
PDB_ACCEPTOR = '7ZCT'      # mScarlet3, chromophore NRQ  (NOT 8C4P - that is a CdaA complex)
TETRAMER = 'sources/hFL_tet_minimized_Aarya_240323.pdb'   # full-length human tetramer, supplied

DIMER_OPERATOR = '2'       # 8SLZ _pdbx_struct_oper_list id for the back-to-back partner

# Mouse MLKL domain boundaries, from 4BTF (residues 2-455 modelled).
FOURHB = (2, 125)
BRACE = (126, 180)
PSEUDOKINASE = (190, 464)
# 4BTF chain breaks to close by loop modelling, so the chain reads as one molecule (record them).
CHAIN_BREAKS = [(78, 95), (117, 129), (170, 177), (350, 359)]

# Residues the film names or acts on (mouse numbering unless marked human).
PHOSPHOSITES = [345, 347, 349]                     # Ser, Ser, Thr - confirmed in 4BTF
LIPID_CLUSTER = [102, 103, 105, 106, 109, 110, 112, 115]   # all eight confirmed in 4BTF
FLEXIBLE = [(228, 243), (339, 347)]                # alpha2 and the alpha5 activation-loop helix
PLUG_CONTACT = (26, 142)                           # Lys26 - Glu142, 2.59 A, the brace plugging the 4HB
DIMER_INTERFACE_HUMAN = [223, 224, 258, 260, 264, 266, 315, 460]   # all eight confirmed at the 8SLZ interface

# The construct: MLKL - (EAAAK)3 - barrel, C-terminal, drawn as a rigid helix.
LINKER_REPEAT, LINKER_COPIES = 'EAAAK', 3
LINKER_RISE = 1.5                                  # A per residue, alpha-helical
FORSTER_R0 = 47.0                                  # A, mNeonGreen -> mScarlet3; used for staging, never drawn

# ----------------------------------------------------------------------------- timeline
# Beat spans in frames (inclusive). Editorial time, not molecular time.
# At most 35 s in all; the FRET payoff ('dimer') keeps its 7.5 s, and what follows it is shorter (Dan, 2026-12-23).
BEATS = {
    'alone':     (1, 96),       # 0.0 - 4.0 s    one MLKL, no tag
    'tagging':   (97, 204),     # 4.0 - 8.5 s    two copies; each fluorescent protein joins its C-terminus
    'docking':   (205, 288),    # 8.5 - 12.0 s   MLKL-mNeonGreen moves onto RIPK3
    'phospho':   (289, 396),    # 12.0 - 16.5 s
    'opening':   (397, 492),    # 16.5 - 20.5 s
    'dimer':     (493, 672),    # 20.5 - 28.0 s  payoff
    'oligomer':  (673, 768),    # 28.0 - 32.0 s
    'membrane':  (769, 840),    # 32.0 - 35.0 s
}

T = {
    # tagging: the second copy is revealed as the camera widens, then the tags arrive one after the other
    'second_copy':  (97, 122),
    'tag_join':     {'A': (118, 170), 'B': (132, 184)},
    # docking: the second copy leaves the picture, RIPK3 comes up, MLKL moves onto it
    'second_away':  (200, 218),
    'ripk3_in':     (216, 238),
    'bind':         (222, 278),
    # phospho: the loop reaches in, then three transfers, then the interface lets go
    'loop_dock':    (294, 324),
    'transfer':     [(328, 342), (345, 359), (362, 376)],   # S345, S347, T349 - one at a time
    'release':      (376, 408),
    # opening: the brace leaves the groove and the molecule extends
    'extend':       (418, 486),
    # dimer: the mScarlet3-tagged copy returns already activated, the two meet, the camera pushes in
    'second_back':  (493, 516),
    'approach':     (493, 582),
    'dock':         (570, 600),
    'push_in':      (594, 630),
    'excite':       (626, 636),
    'fret':         (636, 660),     # donor dims, acceptor brightens
    # oligomer: a second lit dimer joins the first; then more tetramers gather, on a steady pull-back
    'join':         (680, 730),
    'gather':       (716, 764),
    # membrane
    'approach_mem': (769, 790),
    'insert':       (786, 816),
    'ions':         (804, 840),
}

# Morph step counts (frames are interpolated between endpoint states).
EXTEND_STEPS = 16          # closed -> extended: the opening morph, as rigid per-residue fragments
# Interdomain angle path, mouse Markov-state modelling. It is NOT the morph coordinate: the supplied
# tetramer extends the brace rather than opening the angle (4HB 141-152 A out, Rg 65-69 A), so the film
# matches that conformation and RESULT reports the angle it passes through. A chimeric-human MD study
# reports the angle closing instead (record.md).
ANGLE_PATH = [65.2, 70.5, 92.3]
TETRAMERS = 3              # the hero tetramer, plus two more converging on the membrane

# ----------------------------------------------------------------------------- camera
# (frame, aim, distance A, azimuth deg, elevation deg, lens mm). Aims are named anchors resolved
# in mlkl_fret.py. Azimuth 0 is the 'tagging' view: the two copies stand side by side in it, tags outward.
CAMERA = [
    # alone - most of an orbit round one MLKL
    (1,   'mlkl_free', 275, -210, 10, 50),
    (96,  'mlkl_free', 265, -20, 10, 50),
    # tagging - widen to two copies
    (136, 'pair_free', 580, 0, 6, 50),
    (204, 'pair_free', 560, 4, 6, 50),
    # docking - in on the tagged copy and RIPK3
    (236, 'approach', 480, 0, 8, 50),
    (288, 'complex', 290, 0, -4, 50),
    # phospho - the kinase site for the transfers, then back as MLKL leaves
    (316, 'kinase_site', 62, -2, -20, 65),
    (376, 'kinase_site', 58, 8, -17, 65),
    (410, 'released', 330, 32, 2, 50),
    # opening - widen as the molecule lengthens
    (424, 'released', 360, 40, 9, 50),
    (486, 'extended', 760, 76, 6, 50),
    # dimer - both tagged copies travelling in, then a hard push in to the C-termini and the barrels
    (526, 'gathering', 820, 92, 6, 50),
    (600, 'meeting', 740, 110, 6, 50),
    (632, 'cterm', 260, 118, 4, 50),
    (672, 'cterm', 235, 126, 4, 50),
    # oligomer - steady zoom out: dimer -> dimer of dimers -> more tetramers gathering
    (720, 'assembly', 780, 172, 8, 50),
    (768, 'assembly', 900, 194, 12, 42),
    # membrane - settle low, near the bilayer plane
    (800, 'bilayer', 840, 204, 9, 45),
    (840, 'bilayer', 820, 212, 6, 45),
]
APERTURE_RATIO = 0.014          # shallow, but the acting residues stay sharp

# ----------------------------------------------------------------------------- look
# sRGB 0-255. Everything is muted except the two fluorophores: the FRET transfer must be the
# only colour change on screen. Each entry is (base, tip) - the ramp along the chain.
BACKDROP_TOP, BACKDROP_BOTTOM = (232, 234, 237), (208, 212, 217)
AMBIENT_RGB, AMBIENT_STRENGTH = (220, 224, 229), 0.55

# Each MLKL protomer is ONE colour (Dan, 2026-12-23) - the film does not colour by domain. The colour says which
# tag the protomer carries: orange for mNeonGreen, blue for mScarlet3. The tetramer is a dimer of dimers, so its
# third and fourth protomers repeat the pair rather than taking colours of their own (Dan, 2026-12-23).
DONOR_MLKL_RGB = ((217, 95, 2), (233, 152, 88))        # D95F02 orange
ACCEPTOR_MLKL_RGB = ((31, 111, 180), (108, 166, 214))  # 1F6FB4 blue
MLKL_PROTOMER_RGB = [DONOR_MLKL_RGB, ACCEPTOR_MLKL_RGB, DONOR_MLKL_RGB, ACCEPTOR_MLKL_RGB]   # chains A, B, C, D
DONOR_PROTOMER, ACCEPTOR_PROTOMER = 0, 1
RIPK3_RGB = ((148, 150, 154), (194, 196, 199))       # desaturated neutral: MLKL owns the frame
LINKER_RGB = ((186, 178, 166), (214, 208, 198))      # pale warm neutral: the rigid (EAAAK)3 helix,
#                                                      kept off RIPK3's cool grey so both read

DONOR_RGB = (58, 198, 72)       # mNeonGreen - the only saturated green in the film
ACCEPTOR_RGB = (224, 48, 56)    # mScarlet3  - the only saturated red
DONOR_DARK = (108, 150, 112)    # unexcited barrels: desaturated, so "dark" reads before the transfer
ACCEPTOR_DARK = (152, 114, 116)
# The dipole arrows and the loops of their shared field are mechanism, not fluorescence, so they stay out of
# the green and red that carry the transfer. The arrows are near-ink so they read inside a lit barrel; the
# loops are pale, because they surround the pair and would otherwise cage it.
DIPOLE_RGB, FIELD_RGB = (46, 56, 72), (132, 142, 158)
DIPOLE_EMISSION, FIELD_EMISSION, FIELD_ALPHA = 2.4, 0.35, 0.3
PHOSPHO_RGB = (255, 217, 47)    # FFD92F bright yellow: the one accent, kept by each site after
#                                 marking. Yellow because the orange accent vanished on protomer 1.
NUCLEOTIDE_RGB = (196, 186, 170)
ION_RGB = (104, 134, 186)       # muted: the last beat must not rival the transfer
LIPID_HEAD_RGB = ((184, 192, 206), (214, 220, 229))   # lightened with the restaging: a dark slab stole the last beat
LIPID_TAIL_RGB = ((186, 192, 203), (212, 217, 225))   # darker than the backdrop, or the bilayer vanishes

# Emission: the donor is lit from 'excite'; across 'fret' the donor falls and the acceptor rises.
# Peaks were 3.2 and 4.0, which bloomed the acceptor to white-pink (labelled-0595.png). Held near 1 the barrel
# glows and stays red, which matters more now that every dimer on screen is lit.
EMISSION = {'donor_peak': 1.3, 'donor_after': 0.25, 'acceptor_before': 0.0, 'acceptor_peak': 0.9}

ELEMENT = {'C': ((196, 198, 196), (232, 232, 228)), 'N': ((52, 92, 220), (92, 132, 245)),
           'O': ((214, 52, 44), (240, 92, 80)), 'S': ((226, 186, 40), (246, 214, 90)),
           'P': ((240, 150, 40), (252, 184, 92))}
PROTEIN_SCALE, BALL_SCALE, STICK_RADIUS = 0.64, 0.28, 0.16
KEY_DIR, KEY_STRENGTH = (-0.55, -0.75, 0.9), 3.4
RIM_DIR, RIM_STRENGTH = (0.6, 1.0, 0.5), 1.7
BLOOM = {'threshold': 1.0, 'strength': 0.5, 'size': 0.55}

# ----------------------------------------------------------------------------- motion
# docs/motion.md: illustrative, from measured rates, not simulated. One clock through the film.
# tau was 50 ns, longer than the film's own 35 ns: the backbone measured 0.2-0.4 A within a beat and read as
# frozen. 2 ns lets each beat reach the RMSF asked for below; it is a staging choice (record.md).
# The extended and oligomeric states are floppier than the autoinhibited one (the ATOM lesson).
CLOCK_NS, EXPOSURE = 1.0, 2.0
ANM = {'cutoff': 15.0, 'modes': 30, 'tau': 2.0}
RMSF = {'closed': 0.7, 'extended': 1.5, 'oligomer': 1.1}   # A, mean node RMSF per state
RMSF_FLEXIBLE = 2.2             # the alpha2 and alpha5 helices move more than the rest ('opening')
CHI = {'sd': (8.0, 18.0), 'tau': (1.5, 0.3)}
BARREL_WOBBLE = 4.0             # deg: the rigid linker allows a little, not free tumbling
LIPID = {'head': (0.45, 3.7), 'tail': (0.26, 0.5), 'axial': (1.0, 5.0), 'wobble': (0.17, 1.0)}
ION_D, ION_EXPOSURE = 133.0, 6.0

# ----------------------------------------------------------------------------- labels
LABEL_SCENE, LABEL_PREFIX = 'MLKL_FRET_Labels', 'MLKLL_'
LABELS = {
    'ink': {'dark': (28, 38, 48), 'light': (248, 250, 252)},
    'halo': {'dark': (234, 238, 242), 'light': (8, 18, 26)},
    'shot_ink': [(1, 'dark')],                  # pale backdrop throughout
    'header': (10, 92, 'MLKL ACTIVATION  ·  A HETERO-FRET OLIGOMER-STATE METER'),
    # One caption per beat, title only - no subtitles (Dan, 2026-12-23).
    # The single exception is 'dimer': with no evidence tags on screen and no subtitle, nothing
    # would mark the mouse -> human cut, which the brief requires to stay visible. It carries a
    # two-word subtitle for that and nothing else.
    'captions': [
        (10, 92, 'MLKL in its closed, resting state', ''),
        (102, 200, 'Two copies, each given a C-terminal tag', ''),
        (210, 284, 'MLKL–mNeonGreen binds RIPK3', ''),
        (294, 392, 'RIPK3 phosphorylates the activation loop', ''),
        (402, 488, 'MLKL opens and extends', ''),
        (500, 668, 'Two protomers dimerise — and the sensor lights', 'Human structure'),
        (680, 764, 'Two dimers form an extended tetramer', ''),
        (772, 838, 'The assembly engages the membrane', ''),
    ],
    # No clock over 'tagging' or 'docking': the first is a construct being introduced, not a process, and
    # nothing measured here sets a rate for the second.
    'times': [
        (10, 92, '1 s of film ≈ 1 ns'),
        (294, 392, 'milliseconds'),
        (402, 488, 'microseconds'),
        (500, 668, '1 s of film ≈ 1 ns'),
        (680, 764, 'seconds'),
        (772, 838, 'seconds'),
    ],
    'pointers': [
        # alone - the three domains
        (18, 92, 'fourhb', 'Four-helix bundle', (-190, 60)),
        (28, 92, 'brace', 'Brace', (-190, -70)),
        (38, 92, 'psk', 'Pseudokinase domain', (190, -110)),
        # tagging
        (150, 200, 'donor', 'mNeonGreen', (-40, -150)),
        (164, 200, 'acceptor', 'mScarlet3', (40, -150)),
        # docking
        (236, 284, 'ripk3', 'RIPK3', (150, 110)),
        # phospho
        (300, 344, 'anp', 'AMP-PNP', (-150, 90)),
        (340, 392, 's345', 'Ser345', (150, -90)),
        (357, 392, 's347', 'Ser347', (170, -10)),
        (374, 392, 't349', 'Thr349', (160, 70)),
        # opening
        (424, 488, 'brace', 'The brace extends', (180, 40)),
        # dimer
        (584, 616, 'interface', 'Back-to-back interface', (190, -90)),
        (604, 640, 'linker', '(EAAAK)₃ linker', (-200, 90)),
        (614, 644, 'chrom_d', 'Donor chromophore', (-200, -110)),
        (646, 668, 'chrom_a', 'Acceptor chromophore', (200, -110)),
        (640, 668, 'fret', 'FRET', (-150, 40)),
        # oligomer
        (726, 764, 'dimer_1', 'Dimer 1', (-170, -90)),
        (726, 764, 'dimer_2', 'Dimer 2', (170, -90)),
        (734, 764, 'core', 'Four-helix bundles pack into one core', (180, 60)),
        # membrane
        (776, 838, 'bilayer', 'Plasma membrane', (175, 90)),
        (790, 838, 'lipid_cluster', '4HB lipid-binding cluster', (-165, -60)),
    ],
}
