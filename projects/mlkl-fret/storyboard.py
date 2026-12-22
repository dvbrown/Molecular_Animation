"""Storyboard of the MLKL hetero-FRET film (pure data, shared by mlkl_fret.py and the label pass).

Approved brief: projects/mlkl-fret/brief.md. The film is illustrative throughout — it shows the
most ideal FRET scenario for a sensor that does not yet exist. Evidence levels live in record.md
and in mlkl_fret.py's header, and are NOT drawn on screen (Dan's rule, ATOM 2026-12-22): the
labelled pass carries one caption per beat, the motion clock, and pointers.

Six beats, 792 frames at 24 fps (33.0 s). Mouse backbone through beats 1-3; the beat-4 dimer and
the beat-5 assembly are human, and beat 4's caption names that switch.
"""

FPS, FRAMES, RES = 24, 792, (1920, 1080)
SAMPLES = 128

# ----------------------------------------------------------------------------- structures
PDB_MLKL = '4BTF'          # mouse full-length MLKL, autoinhibited: the body for beats 1-3
PDB_COMPLEX = '4M69'       # mouse RIPK3 : MLKL pseudokinase, with ANP: the beat-1 pose, beat-2 nucleotide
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
BEATS = {
    'resting':   (1, 132),      # 0.0 - 5.5 s
    'phospho':   (133, 252),    # 5.5 - 10.5 s
    'opening':   (253, 372),    # 10.5 - 15.5 s
    'dimer':     (373, 552),    # 15.5 - 23.0 s   payoff
    'oligomer':  (553, 696),    # 23.0 - 29.0 s
    'membrane':  (697, 792),    # 29.0 - 33.0 s
}

T = {
    # beat 1
    'orbit':        (1, 132),
    # beat 2: the loop reaches in, then three transfers, then the interface lets go
    'loop_dock':    (140, 176),
    'transfer':     [(180, 196), (198, 214), (216, 232)],   # S345, S347, T349 - one at a time
    'release':      (232, 252),
    # beat 3: the brace leaves the groove and the molecule extends
    'unplug':       (258, 300),
    'extend':       (288, 366),
    # beat 4: the two protomers meet, then the camera pushes in and the transfer happens
    'approach':     (373, 462),
    'dock':         (450, 480),
    'push_in':      (474, 510),
    'excite':       (506, 516),
    'fret':         (516, 540),     # donor dims, acceptor brightens
    # beat 5: dimer -> tetramer -> 8-mer, on a steady pull-back
    'tetramer':     (566, 626),
    'octamer':      (626, 686),
    # beat 6
    'approach_mem': (697, 726),
    'insert':       (726, 762),
    'ions':         (754, 792),
}

# Morph step counts (frames are interpolated between endpoint states).
EXTEND_STEPS = 16          # closed -> open, the beat-3 interdomain morph
# Interdomain angle path, mouse Markov-state modelling. The backbone is mouse, so these are the
# numbers used; a chimeric-human MD study reports the angle closing instead (record.md).
ANGLE_PATH = [65.2, 70.5, 92.3]

# ----------------------------------------------------------------------------- camera
# (frame, aim, distance A, azimuth deg, elevation deg, lens mm). Aims are named anchors resolved
# in mlkl_fret.py: 'heterodimer', 'kinase_site', 'mlkl', 'meeting', 'cterm', 'assembly', 'bilayer'.
CAMERA = [
    # beat 1 - one full continuous orbit of the MLKL:RIPK3 heterodimer, held close
    (1,   'heterodimer', 128, -20, 12, 50),
    (132, 'heterodimer', 128, 340, 12, 50),
    # beat 2 - hold on the kinase site for the transfers, then pull back as MLKL leaves
    (150, 'kinase_site', 52, 356, 8, 65),
    (232, 'kinase_site', 48, 372, 6, 65),
    (252, 'mlkl', 150, 392, 10, 50),
    # beat 3 - track the extension, widening as the molecule lengthens
    (300, 'mlkl', 165, 410, 8, 50),
    (372, 'mlkl', 205, 436, 6, 50),
    # beat 4 - wide on the meeting, then a hard push in to the C-termini and the barrels
    (420, 'meeting', 230, 452, 8, 50),
    (480, 'meeting', 150, 470, 6, 50),
    (510, 'cterm', 78, 482, 4, 75),
    (552, 'cterm', 70, 492, 4, 75),
    # beat 5 - steady zoom out: dimer -> tetramer -> 8-mer
    (600, 'assembly', 210, 508, 10, 50),
    (696, 'assembly', 360, 536, 16, 42),
    # beat 6 - settle low, near the bilayer plane
    (740, 'bilayer', 300, 552, 5, 45),
    (792, 'bilayer', 265, 566, 2, 45),
]
APERTURE_RATIO = 0.014          # shallow, but the acting residues stay sharp

# ----------------------------------------------------------------------------- look
# sRGB 0-255. Everything is muted except the two fluorophores: the beat-4 transfer must be the
# only colour change on screen. Each entry is (base, tip) - the ramp along the chain.
BACKDROP_TOP, BACKDROP_BOTTOM = (232, 234, 237), (208, 212, 217)
AMBIENT_RGB, AMBIENT_STRENGTH = (220, 224, 229), 0.55

# Each MLKL protomer is ONE colour (Dan, 2026-12-23) - the film does not colour by domain.
# Colour carries protomer identity instead: index 0 is the mNeonGreen-tagged protomer (warm),
# index 1 the mScarlet3-tagged one (cool). The beat-5 tetramer uses all four; the 8-mer repeats
# the same four in order, so a viewer can see which subunit is which as the chain grows.
# All four are held well below the fluorophores in saturation.
MLKL_PROTOMER_RGB = [
    ((217, 95, 2), (233, 152, 88)),       # 0  D95F02 orange  - carries mNeonGreen   (Dan, 2026-12-23)
    ((31, 111, 180), (108, 166, 214)),    # 1  1F6FB4 blue   - carries mScarlet3   (Dan, 2026-12-23)
    ((117, 112, 179), (172, 168, 212)),   # 2  7570B3 purple                         (Dan, 2026-12-23)
    ((231, 41, 138), (242, 124, 182)),    # 3  E7298A magenta                        (Dan, 2026-12-23)
]
DONOR_PROTOMER, ACCEPTOR_PROTOMER = 0, 1
RIPK3_RGB = ((148, 150, 154), (194, 196, 199))       # desaturated neutral: MLKL owns the frame
LINKER_RGB = ((186, 178, 166), (214, 208, 198))      # pale warm neutral: the rigid (EAAAK)3 helix,
#                                                      kept off RIPK3's cool grey so both read in beat 1

DONOR_RGB = (58, 198, 72)       # mNeonGreen - the only saturated green in the film
ACCEPTOR_RGB = (224, 48, 56)    # mScarlet3  - the only saturated red
DONOR_DARK = (108, 150, 112)    # unexcited barrels: desaturated, so "dark" reads before beat 4
ACCEPTOR_DARK = (152, 114, 116)
PHOSPHO_RGB = (255, 217, 47)    # FFD92F bright yellow: the one accent, kept by each site after
#                                 marking. Yellow because the orange accent vanished on protomer 1.
NUCLEOTIDE_RGB = (196, 186, 170)
ION_RGB = (104, 134, 186)       # muted: beat 6 must not rival the beat-4 transfer
LIPID_HEAD_RGB = ((140, 150, 168), (178, 186, 200))
LIPID_TAIL_RGB = ((176, 183, 196), (206, 211, 220))   # darker than the backdrop, or the bilayer vanishes

# Emission: the donor is lit from 'excite'; across 'fret' the donor falls and the acceptor rises.
EMISSION = {'donor_peak': 3.2, 'donor_after': 0.5, 'acceptor_before': 0.0, 'acceptor_peak': 4.0}

ELEMENT = {'C': ((196, 198, 196), (232, 232, 228)), 'N': ((52, 92, 220), (92, 132, 245)),
           'O': ((214, 52, 44), (240, 92, 80)), 'S': ((226, 186, 40), (246, 214, 90)),
           'P': ((240, 150, 40), (252, 184, 92))}
PROTEIN_SCALE, BALL_SCALE, STICK_RADIUS = 0.64, 0.28, 0.16
KEY_DIR, KEY_STRENGTH = (-0.55, -0.75, 0.9), 3.4
RIM_DIR, RIM_STRENGTH = (0.6, 1.0, 0.5), 1.7
BLOOM = {'threshold': 1.0, 'strength': 0.5, 'size': 0.55}

# ----------------------------------------------------------------------------- motion
# docs/motion.md: illustrative, from measured rates, not simulated. One clock through the film.
# The extended and oligomeric states are floppier than the autoinhibited one (the ATOM lesson).
CLOCK_NS, EXPOSURE = 1.0, 2.0
ANM = {'cutoff': 15.0, 'modes': 30, 'tau': 50.0}
RMSF = {'closed': 0.7, 'extended': 1.5, 'oligomer': 1.1}   # A, mean node RMSF per state
RMSF_FLEXIBLE = 2.2             # the alpha2 and alpha5 helices move more than the rest (beat 3)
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
    'header': (10, 132, 'MLKL ACTIVATION  ·  A HETERO-FRET OLIGOMER-STATE METER'),
    # One caption per beat, title only - no subtitles (Dan, 2026-12-23).
    # The single exception is beat 4: with no evidence tags on screen and no subtitle, nothing
    # would mark the mouse -> human cut, which the brief requires to stay visible. It carries a
    # two-word subtitle for that and nothing else.
    'captions': [
        (10, 128, 'MLKL, held inactive by RIPK3', ''),
        (140, 248, 'RIPK3 phosphorylates the activation loop', ''),
        (258, 368, 'MLKL opens and extends', ''),
        (380, 548, 'Two protomers dimerise — and the sensor lights', 'Human structure'),
        (560, 692, 'Dimers build an extended assembly', ''),
        (700, 790, 'The assembly engages the membrane', ''),
    ],
    'times': [
        (10, 128, '1 s of film ≈ 1 ns'),
        (140, 248, 'milliseconds'),
        (258, 368, 'microseconds'),
        (380, 548, '1 s of film ≈ 1 ns'),
        (560, 692, 'seconds'),
        (700, 790, 'seconds'),
    ],
    'pointers': [
        # beat 1 - establish the domains and show the barrels are already carried
        (26, 128, 'fourhb', 'Four-helix bundle', (-150, -80)),
        (34, 128, 'brace', 'Brace helix', (160, -40)),
        (42, 128, 'psk', 'Pseudokinase domain', (170, 70)),
        (50, 128, 'ripk3', 'RIPK3', (-170, 90)),
        (64, 128, 'donor', 'mNeonGreen', (120, -140)),
        (76, 128, 'acceptor', 'mScarlet3', (-120, 140)),
        # beat 2
        (144, 200, 'anp', 'AMP-PNP', (-140, -70)),
        (184, 248, 's345', 'Ser345', (130, -90)),
        (202, 248, 's347', 'Ser347', (150, -20)),
        (220, 248, 't349', 'Thr349', (140, 60)),
        # beat 3
        (262, 330, 'plug', 'The brace leaves the groove', (-180, -60)),
        (300, 368, 'angle', 'Interdomain angle opens', (170, 80)),
        # beat 4
        (392, 470, 'interface', 'Back-to-back interface', (165, -70)),
        (486, 548, 'linker', '(EAAAK)₃ linker', (-150, 90)),
        (496, 548, 'chrom_d', 'Donor chromophore', (140, -120)),
        (520, 548, 'chrom_a', 'Acceptor chromophore', (-140, 120)),
        # beat 5
        (580, 650, 'dimer_unit', 'One dimer', (-160, -90)),
        (640, 692, 'assembly', 'Four-helix-bundle contacts chain the dimers', (170, 100)),
        # beat 6
        (706, 790, 'bilayer', 'Plasma membrane', (175, 90)),
        (736, 790, 'lipid_cluster', '4HB lipid-binding cluster', (-165, -60)),
    ],
}
