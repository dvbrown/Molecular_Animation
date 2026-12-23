"""MLKL activation and a hetero-FRET oligomer-state meter. A 35.0 s one-shot (brief.md, storyboard.py).

Story, in one line: MLKL alone, closed -> two copies each take a C-terminal fluorescent protein -> the
mNeonGreen-tagged one binds RIPK3, which phosphorylates S345, S347 and T349 -> it lets go and extends -> it meets
the mScarlet3-tagged one back-to-back and the pair lights -> a second lit dimer joins to make the tetramer -> the
tetramers gather on the plasma membrane.

**The whole film is illustrative: it shows the most ideal FRET scenario for a sensor that does not yet
exist.** The structures under it are real and are used faithfully. Evidence, per beat - the film carries no
on-screen evidence tags (Dan's call, ATOM 2026-12-22), so this list and `record.md` are where they live:

  experimental   the autoinhibited mouse body (4BTF, 2.60 A), the RIPK3:MLKL binding pose and its AMP-PNP
                 (4M69, 2.50 A), the back-to-back human dimer interface (8SLZ, 2.30 A, crystal operator
                 4_566 - used here as the numerical check on the supplied model's own A-B pair), and the two
                 barrels with their chromophores (5LTR 1.21 A, 7ZCT 1.33 A).
  model          the extended conformation and every assembly from 'opening' on: the requester's full-length
                 human tetramer (AlphaFold-Multimer, shape-validated by negative-stain EM only). The film's
                 mouse body is carried onto it through a mouse-human sequence alignment (60.5 % identity);
                 RESULT reports every fit.
  illustrative   the fluorescent proteins arriving and joining (a real fusion is one gene, translated as one
                 chain); MLKL's approach to RIPK3; the mScarlet3-tagged copy's activation, which happens off
                 screen; the second dimer arriving whole; the four modelled 4BTF loops and the one modelled loop of the supplied model; the staged
                 docking of the activation loop and the phosphate transfers (4M69's nearest MLKL serine is
                 17.1 A from the gamma-phosphate); the extension morph; where the linkers and barrels point and
                 therefore the energy transfer itself; the second and third tetramers; the bilayer, the
                 lipid splay and the ions; and all thermal motion (docs/motion.md).

Run:  python pipeline.py build mlkl-fret        or, in Blender through MCP:
    import runpy; runpy.run_path(r'<repo>/projects/mlkl-fret/mlkl_fret.py', run_name='__main__')['RESULT']
"""
import math
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Quaternion

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT), str(HERE)]
import molanim  # noqa: E402

molanim.reload()
import mlkl as S  # noqa: E402
import storyboard as SB  # noqa: E402
from molanim import cartoon as Ct  # noqa: E402
from molanim import color  # noqa: E402
from molanim import dynamics as D  # noqa: E402
from molanim import membrane as Mb  # noqa: E402
from molanim import particles as Pt  # noqa: E402
from molanim import structure as St  # noqa: E402
from molanim import timeline as TL  # noqa: E402
from molanim.blender import groups, labels, look, mesh, rig  # noqa: E402
from molanim.blender import scene as SC  # noqa: E402
from molanim.blender.nodes import by_type as nodes_by_type  # noqa: E402
from molanim.blender.nodes import new_group, set_modifier_inputs  # noqa: E402

NAME, SCENE_NAME, PREFIX = 'mlkl-fret', 'MlklFret', 'MF_'
PDB = ROOT / 'assets' / 'pdb'
BLEND_PATH, LABEL_BLEND = HERE / f'{NAME}.blend', HERE / f'{NAME}-labels.blend'
FPS, FRAMES, RES, SAMPLES = SB.FPS, SB.FRAMES, SB.RES, SB.SAMPLES
B, T = SB.BEATS, SB.T

# --- how the bodies are built (not storyboard: construction detail, reported in RESULT)
MOUSE_CHAIN, RIPK3_CHAIN, MLKL_IN_COMPLEX = 'A', 'A', 'B'
TETRAMER_CHAINS = ['A', 'B', 'C', 'D']          # A-B and C-D are the back-to-back pseudokinase pairs
HERO = ['A', 'B']                               # the two protomers the film follows up to the dimer
CTERM = 455                                     # mouse MLKL's last modelled residue: where the tag hangs
LOOP_SPAN = (339, 352)                          # the activation loop that reaches into the kinase site
LOOP_REACH = 11.0                               # A it is brought in by: staged, not observed (brief.md)
RIBBON_K = {'hero': 6, 'near': 4, 'far': 3}     # cartoon samples per residue, by how close the camera gets
MODES = {'hero': 16, 'near': 10}                # normal modes carried per body; the far copies drift only
TAG_SPREAD = 26.0                               # A above the C-termini that the two linkers aim through
TAG_CONVERGE = 0.35                             # how far each linker leans toward its partner, 0 = straight up
BARREL_GAP = 3.0                                # A: the barrels are pushed apart until they clear by this
PHOSPHATE_BALL = 0.34
DIPOLE_LENGTH = 36.0                            # A: long enough to stand clear of its own barrel and be read
DIPOLE_PULSE = 7.0                              # frames per cycle of the pulse: a symbol, ~1e14 x slower than real
FIELD_RADIUS = 0.55                              # A: the coupling arcs' tube radius
BARREL_TAU = 3.0                                # ns: how fast the barrels rock on their linkers
LIPID_BOUNDS = 330.0                            # A: the bilayer's half-width
MEMBRANE_AIM = 95.0                             # A above the bundles that the last beat is framed on
ION_COUNT, ION_RADIUS = 160, 1.4
ASSEMBLY_SINK = 46.0                            # A the assembly descends onto the bilayer
# Where the RIPK3 beats are staged, in stage coordinates (A): far enough from the dimer site that they are clean,
# close enough that the 'dimer' wide shot holds both protomers travelling in.
STAGE_1 = np.array([170.0, -120.0, 150.0])
STAGE_TURN = (34.0, -22.0)                      # deg the two are turned about Z there
FREE_STANDOFF = 150.0                           # A MLKL starts from RIPK3, before it binds
RELEASE_STANDOFF = 60.0                         # A it backs away to once phosphorylated
PAIR_SPACING = 125.0                            # A between the two copies side by side in 'tagging'
BRACE_LABEL = (136, 140)                        # one helix turn: the whole brace's centre falls in a gap
TAG_ENTRY = 330.0                               # A out the fluorescent proteins start from
TAG_TUMBLE = 150.0                              # deg each turns on its way in
DIMER_ENTRY = 320.0                             # A out the second dimer starts from
DIMER_ENTRY_TURN = 120.0                        # deg round from the line between the two dimers
PARTNER_SPACING = 230.0                         # A between the two protomers when the second one re-enters
# The other two tetramers, in stage coordinates: behind the hero as the last beats see it, so they stay soft
# background instead of blurring across the front.
TETRAMER_OFFSETS = [np.array([0.0, 0.0, 0.0]),
                    np.array([-205.0, -120.0, 20.0]),
                    np.array([195.0, -150.0, -10.0])]
TETRAMER_SPINS = [0.0, 118.0, -126.0]           # deg about Z, so the copies are not three identical poses
TETRAMER_ENTRY = 260.0                          # A further out each extra tetramer starts before it gathers


# ----------------------------------------------------------------------------- small helpers

def track(keys, frames=None):
    """Per-frame values from [(frame, value), ...], smoothstepped between keys and held outside them. The
    same array drives the scene and the numpy checks, so the two cannot drift apart."""
    frames = FRAMES if frames is None else frames
    f = np.arange(1, frames + 1, dtype=float)
    out = np.full(frames, float(keys[0][1]))
    for (f0, v0), (f1, v1) in zip(keys, keys[1:]):
        u = np.clip((f - f0) / max(f1 - f0, 1e-9), 0.0, 1.0)
        out = np.where(f >= f0, v0 + (v1 - v0) * u * u * (3 - 2 * u), out)
    return out


def ramp(a, b):
    return track([(1, 0.0), (a, 0.0), (b, 1.0), (FRAMES, 1.0)])


def bake(ctl, values, index=0):
    SC.keys(ctl, 'location', [(f + 1, float(v)) for f, v in enumerate(values)], index)
    SC.set_linear(ctl)


def rigid(M):
    """A 4x4 as (rotation 3x3, translation)."""
    return M[:3, :3], M[:3, 3]


def compose(A, B):
    return A @ B


def matrix_from(R, t):
    M = np.eye(4)
    M[:3, :3], M[:3, 3] = R, t
    return M


def key_rigid(obj, locations, quats):
    obj.rotation_mode = 'QUATERNION'
    for f in range(1, len(locations) + 1):
        obj.location = locations[f - 1]
        obj.rotation_quaternion = quats[f - 1]
        obj.keyframe_insert('location', frame=f)
        obj.keyframe_insert('rotation_quaternion', frame=f)
    SC.set_linear(obj)


def fade_group(prefix, name='Fade'):
    """Store an 'alpha' attribute from Control.x, so a ribbon material with alpha='alpha' can be brought up
    out of nothing on one keyed channel."""
    ng, g, gin, gout = new_group(prefix + name, [('Control', 'NodeSocketObject', None)])
    x, _, _ = g.xyz(g.loc(gin.outputs['Control']))
    g.put(g.store(gin.outputs['Geometry'], 'alpha', x), gout.inputs['Geometry'])
    return ng


def radius_fade_group(prefix, name='RadiusFade'):
    """Scale the 'radius' attribute by Control.x, so a points object drawn as spheres can be brought in.

    The ribbons fade on an 'alpha' attribute their material reads, but that attribute does not survive the
    step from a point cloud to the spheres instanced on it: the bilayer came up at full strength from the
    first frame. Growing the spheres from nothing is the fade that does survive."""
    ng, g, gin, gout = new_group(prefix + name, [('Control', 'NodeSocketObject', None)])
    x, _, _ = g.xyz(g.loc(gin.outputs['Control']))
    scale = g.smooth(x, 0.0, 1.0)
    g.put(g.store(gin.outputs['Geometry'], 'radius', g.math('MULTIPLY', g.attr('radius'), scale)),
          gout.inputs['Geometry'])
    return ng


def accent_group(prefix, rgb, name='Accent'):
    """Repaint a ribbon's 'col' toward `rgb` where the vertex attribute 'mark' is set, once Control.x has
    passed that vertex's own 'mark' value: the three phosphosites take the accent one at a time, and keep it
    for the rest of the film."""
    ng, g, gin, gout = new_group(prefix + name, [('Control', 'NodeSocketObject', None)])
    x, _, _ = g.xyz(g.loc(gin.outputs['Control']))
    mark = g.attr('mark')
    lit = g.math('MULTIPLY', g.math('GREATER_THAN', mark, 0.5),
                 g.smooth(g.math('SUBTRACT', x, mark), -0.15, 0.15))
    col = g.mix_color(lit, g.attr('col', 'FLOAT_COLOR'), (*color.lin(rgb), 1.0))
    g.put(g.store(gin.outputs['Geometry'], 'col', col, 'FLOAT_COLOR'), gout.inputs['Geometry'])
    return ng


def play(obj, snapshots, first=1):
    """Give a mesh its vertex positions on every snapshot as absolute shape keys, and return the Key so the
    shot can drive `eval_time` (10 units per snapshot)."""
    return mesh.absolute_keys(obj, snapshots)


def ribbon_object(name, table, ss, per_atom, collection, material, k=8):
    """A cartoon ribbon with per-vertex attributes. Vector attributes are blended between the two residues
    either side of each cross-section, because a sideways step taken from one residue shears the tube."""
    verts, faces, attrs, segs = Ct.cartoon(table, ss, k=k, per_atom=per_atom)
    for s, seg in enumerate(segs):
        on = attrs['segment'] == s
        lo = np.floor(attrs['res'][on]).astype(int)
        hi = np.minimum(lo + 1, len(seg['atoms']) - 1)
        u = (attrs['res'][on] - lo)[:, None]
        for key, values in per_atom.items():
            if key != 'col' and np.ndim(values) == 2 and np.asarray(values).shape[1] == 3:
                at_ca = np.asarray(values)[seg['atoms']]
                attrs[key][on] = at_ca[lo] * (1 - u) + at_ca[hi] * u
    spec = {'col': attrs['col']} if 'col' in attrs else {}
    for key, value in attrs.items():
        if key == 'col':
            continue
        spec[key] = ('INT', value) if key == 'ring' else ('FLOAT_VECTOR', value) if np.ndim(value) == 2 else value
    obj = mesh.surface_mesh(name, verts, faces, spec, collection)
    obj.data.materials.append(material)
    return obj, verts, segs


def visible(obj, spans):
    """Draw `obj` only on the given (first, last) frame spans. For the small ball-and-stick pieces, whose
    material has no opacity: each is switched where its parent is already solid, or still out of frame."""
    on = np.zeros(FRAMES + 2, bool)
    for a, b in spans:
        on[max(1, a):min(FRAMES, b) + 1] = True
    for f in range(1, FRAMES + 1):
        if f == 1 or on[f] != on[f - 1]:
            for flag in ('hide_render', 'hide_viewport'):
                setattr(obj, flag, not on[f])
                obj.keyframe_insert(flag, frame=f)


def visible_while(objs, values):
    """Switch objects off wherever their keyed opacity is nil. At zero alpha they are still there for the ray
    tracer, and enough clear surfaces in a row came out as grey specks (preview-13, frame 456)."""
    on = np.concatenate([[False], np.asarray(values) > 0.004, [False]])
    edges = np.nonzero(on[1:] != on[:-1])[0] + 1
    for obj in objs:
        visible(obj, [(int(a), int(b) - 1) for a, b in zip(edges[::2], edges[1::2])])


def pulse_keys(frames, envelope, period, floor=0.25):
    """Per-frame values for an oscillating glow: `envelope` (one per frame) times a raised sine of `period`
    frames. The real oscillation is ~1e14 Hz; this is a symbol, slowed to something an eye can follow."""
    phase = 0.5 - 0.5 * np.cos(2 * math.pi * np.arange(frames) / period)
    return np.asarray(envelope) * (floor + (1.0 - floor) * phase)


def emissive_material(name, rgb, values, peak=1.0, ceiling=1.0):
    """A glowing symbol (a dipole arrow, a coupling arc) whose brightness and opacity follow `values`, one
    per frame. It fades out completely, so it is absent rather than dim when it is not wanted."""
    m = look.flat_material(name, rgb, emission=0.0)
    p = nodes_by_type(m.node_tree, 'BSDF_PRINCIPLED')
    last = None
    for f, v in enumerate(np.asarray(values), start=1):
        if last is not None and abs(v - last) < 0.01 and 0 < f < len(values):
            continue
        last = v
        p.inputs['Emission Strength'].default_value = float(v) * peak
        p.inputs['Emission Strength'].keyframe_insert('default_value', frame=f)
        p.inputs['Alpha'].default_value = float(min(1.0, v * 2.4)) * ceiling
        p.inputs['Alpha'].keyframe_insert('default_value', frame=f)
    m.surface_render_method = 'BLENDED'
    return m


def barrel_material(name, dark, lit, frames, alpha=None):
    """A fluorescent barrel: its colour goes from the unexcited tone to the saturated one, and it emits, over
    the keyed `frames` = (start, full, fade_to, end_value, peak)."""
    m = look.ribbon_material(PREFIX + name, alpha=alpha)
    nt = m.node_tree
    p = nodes_by_type(nt, 'BSDF_PRINCIPLED')
    base = p.inputs['Base Color'].links[0].from_socket
    mix = nt.nodes.new('ShaderNodeMix')
    mix.data_type = 'RGBA'
    sock = {s.identifier: s for s in mix.inputs}
    sock['B_Color'].default_value = (*color.lin(lit), 1.0)
    nt.links.new(base, sock['A_Color'])
    nt.links.new(next(s for s in mix.outputs if s.identifier == 'Result_Color'), p.inputs['Base Color'])
    p.inputs['Emission Color'].default_value = (*color.lin(lit), 1.0)
    for f, v in frames:
        sock['Factor_Float'].default_value = min(1.0, v / max(SB.EMISSION['acceptor_peak'], 1e-6) * 2.0)
        sock['Factor_Float'].keyframe_insert('default_value', frame=f)
        p.inputs['Emission Strength'].default_value = v
        p.inputs['Emission Strength'].keyframe_insert('default_value', frame=f)
    _ = dark
    return m


# ----------------------------------------------------------------------------- the shot

def build():
    scene = SC.reset_scene(SCENE_NAME, PREFIX)
    col_main, col_rig = SC.collection(scene, PREFIX + 'Main'), SC.collection(scene, PREFIX + 'Rig')
    col_far = SC.collection(scene, PREFIX + 'Far')
    rng = np.random.default_rng(3)

    # ------------------------------------------------------------------ structures, as deposited
    mouse_raw, mouse_lines = St.read_mmcif(PDB / f'{SB.PDB_MLKL}.cif')
    mouse_raw = St.first_conformer(St.select(mouse_raw, mouse_raw['model'] == mouse_raw['model'].min()))
    mouse_raw = St.select(mouse_raw, (mouse_raw['chain'] == MOUSE_CHAIN) & np.isin(mouse_raw['resn'], list(S.AA3)))
    cx, cx_lines = St.read_mmcif(PDB / f'{SB.PDB_COMPLEX}.cif')
    cx = St.first_conformer(St.select(cx, cx['model'] == cx['model'].min()))
    dim, dim_lines = St.read_mmcif(PDB / f'{SB.PDB_DIMER}.cif')
    dim = St.first_conformer(St.select(dim, dim['model'] == dim['model'].min()))
    don, don_lines = St.read_mmcif(PDB / f'{SB.PDB_DONOR}.cif')
    don = St.first_conformer(St.select(don, (don['model'] == don['model'].min()) & (don['chain'] == 'A')))
    acc, acc_lines = St.read_mmcif(PDB / f'{SB.PDB_ACCEPTOR}.cif')
    acc = St.first_conformer(St.select(acc, (acc['model'] == acc['model'].min()) & (acc['chain'] == 'A')))
    tet = S.read_pdb(HERE / SB.TETRAMER)

    # ------------------------------------------------------------------ the body: 4BTF with its loops closed
    body, modelled, loop_report = S.model_loops(mouse_raw, SB.CHAIN_BREAKS)
    body_ss = Ct.secondary_structure(mouse_lines, body)
    body_ss[modelled] = Ct.COIL
    resi, name = body['resi'], body['name']
    n_body = len(name)
    closed = body['xyz']

    # The supplied model has a break of its own (355-368); it is closed the same way before anything is
    # matched onto it, so no film protomer inherits a 17 A step in its backbone.
    human = {}
    human_report = {}
    for ch in TETRAMER_CHAINS:
        one = St.select(tet, tet['chain'] == ch)
        breaks = S.chain_breaks(one, ch)
        human[ch], _, human_report[ch] = S.model_loops(one, breaks, ch)

    # ------------------------------------------------------------------ the RIPK3 complex, in 4BTF's frame
    # 4M69's MLKL chain is the pseudokinase domain only, so the 4BTF body is put on that pose rather than the
    # other way round: fit 4M69's MLKL onto 4BTF by residue number (both mouse), and carry RIPK3 with it.
    mlkl_in_cx = St.select(cx, cx['chain'] == MLKL_IN_COMPLEX)
    here, there = S.ca_map(body), S.ca_map(mlkl_in_cx)
    shared = sorted(set(here) & set(there))
    M_cx, rmsd_cx = S.fit(np.array([there[r] for r in shared]), np.array([here[r] for r in shared]))
    ripk3 = St.select(cx, (cx['chain'] == RIPK3_CHAIN) & np.isin(cx['resn'], list(S.AA3)))
    ripk3 = {**ripk3, 'xyz': St.transform(ripk3['xyz'], M_cx)}
    anp = St.select(cx, cx['resn'] == S.NUCLEOTIDE)
    anp = {**anp, 'xyz': St.transform(anp['xyz'], M_cx)}
    gamma = anp['xyz'][np.isin(anp['name'], S.GAMMA_PHOSPHATE)]
    site = gamma.mean(0)

    # ------------------------------------------------------------------ extending onto the model
    # One alignment per tetramer chain, then a rigid transform per residue (molanim is pure numpy, so the
    # whole morph is checkable): the fold is carried rigidly and only the relations between residues change.
    chain_fit, chain_frames, chain_snaps, extend_report = {}, {}, {}, {}
    for ch in TETRAMER_CHAINS:
        al = S.align_residues(body, human[ch], None, ch)
        frames_, frep = S.residue_frames(body, human[ch], al['pairs'], ch)
        frames_, correction = S.relax_targets(frames_)
        snaps = S.fragment_morph(closed, resi, frames_, SB.EXTEND_STEPS, name)
        chain_fit[ch], chain_frames[ch], chain_snaps[ch] = al, frames_, snaps
        extend_report[ch] = {'identity': al['identity'], 'aligned': frep['aligned_residues'],
                             'carried': frep['carried_residues'],
                             'target_correction_A': round(correction, 2),
                             'max_bond_strain_A': round(S.morph_bond_strain(snaps, closed, resi, name), 2)}
    mouse_to_human = chain_fit['A']['pairs']

    # ------------------------------------------------------------------ the stage
    # The assembly is a bouquet: the four 4HBs pack into one core and the two pseudokinase pairs stand off it.
    # Stage it with the core at the origin and the pseudokinase end up, so the membrane sits under the
    # lipid-binding face and the barrels stay high in frame.
    tet_all = np.vstack([human[ch]['xyz'] for ch in TETRAMER_CHAINS])
    tet_resi = np.concatenate([human[ch]['resi'] for ch in TETRAMER_CHAINS])
    core = tet_all[tet_resi <= 125].mean(0)
    up = S.unit(tet_all[tet_resi >= 190].mean(0) - core)
    R_stage = S.rotation_between(up, [0.0, 0.0, 1.0])
    across = R_stage @ S.unit(human['A']['xyz'][human['A']['resi'] >= 190].mean(0)
                              - human['C']['xyz'][human['C']['resi'] >= 190].mean(0))
    across = S.unit(across - np.array([0.0, 0.0, 1.0]) * across[2])
    R_stage = S.axis_rotation([0.0, 0.0, 1.0], math.atan2(across[1], across[0]) * -1 + 0.0) @ R_stage
    T_stage = matrix_from(R_stage, -R_stage @ core)
    extended = {ch: St.transform(snap[-1], T_stage) for ch, snap in chain_snaps.items()}

    # Each protomer is one object. Its local frame is its docked pose's own, so the morph can be played while
    # the object is still parked at its staging pose and nothing has to be computed twice.
    docked, local_snaps, origins = {}, {}, {}
    psk = (resi >= SB.PSEUDOKINASE[0]) & (resi <= SB.PSEUDOKINASE[1])
    for ch in TETRAMER_CHAINS:
        origin = extended[ch][psk].mean(0)
        M_dock, _ = S.fit(closed[psk] - closed[psk].mean(0), extended[ch][psk])
        docked[ch] = M_dock
        origins[ch] = origin
        inv = np.linalg.inv(M_dock)
        local_snaps[ch] = [St.transform(St.transform(x, T_stage), inv) for x in chain_snaps[ch]]
    # The snapshot before 'closed' has the activation loop brought in to the kinase site, so one coordinate plays
    # the whole story: 1 closed -> 0 loop docked -> 1 closed -> 1 + EXTEND_STEPS extended.
    reached = S.close_chain(closed + S.reach_offsets(closed, resi, LOOP_SPAN, site, LOOP_REACH), resi, name)
    for ch in TETRAMER_CHAINS:
        inv = np.linalg.inv(docked[ch])
        local_snaps[ch].insert(0, St.transform(St.transform(reached, T_stage), inv))
    CLOSED, EXTENDED = 1.0, 1.0 + SB.EXTEND_STEPS
    conformation = {
        'A': track([(1, CLOSED), (T['loop_dock'][0], CLOSED), (T['loop_dock'][1], 0.0), (T['release'][0], 0.0),
                    (T['release'][1], CLOSED), (T['extend'][0], CLOSED), (T['extend'][1], EXTENDED)]),
        # The mScarlet3-tagged copy goes through the same steps while it is off screen.
        'B': track([(1, CLOSED), (T['extend'][0], CLOSED), (T['extend'][1], EXTENDED)]),
        'C': np.full(FRAMES, EXTENDED), 'D': np.full(FRAMES, EXTENDED)}

    def shape_at(ch, f, mask):
        """Local coordinates of the masked atoms of `ch` on frame f (0-based), as the shape keys play them."""
        v = float(conformation[ch][f])
        lo = min(int(v), len(local_snaps[ch]) - 2)
        return local_snaps[ch][lo][mask] * (1 - (v - lo)) + local_snaps[ch][lo + 1][mask] * (v - lo)
    # The object's own origin is its docked translation, so a protomer at rest sits at location = docked t.

    # ------------------------------------------------------------------ the construct: linker and barrel
    chrom = {'donor': don['resn'] == S.DONOR_CHROMOPHORE, 'acceptor': acc['resn'] == S.ACCEPTOR_CHROMOPHORE}
    barrels = {'donor': don, 'acceptor': acc}
    linker_residues = len(SB.LINKER_REPEAT) * SB.LINKER_COPIES
    tag_role = {ch: ('donor' if k % 2 == 0 else 'acceptor') for k, ch in enumerate(TETRAMER_CHAINS)}
    tag_local, tag_report = {}, {}
    cterm_world = {ch: extended[ch][(resi == CTERM) & (name == 'CA')][0] for ch in TETRAMER_CHAINS}
    for pair in (('A', 'B'), ('C', 'D')):
        mid = (cterm_world[pair[0]] + cterm_world[pair[1]]) / 2 + np.array([0.0, 0.0, TAG_SPREAD])
        for ch in pair:
            other = pair[1] if ch == pair[0] else pair[0]
            lean = S.unit(mid - cterm_world[ch])
            direction = S.unit(lean * TAG_CONVERGE + np.array([0.0, 0.0, 1.0]) * (1 - TAG_CONVERGE))
            head = cterm_world[ch] + direction * (linker_residues * SB.LINKER_RISE)
            face = cterm_world[other]
            M_barrel = S.barrel_placement(barrels[tag_role[ch]], chrom[tag_role[ch]], head, direction, face)
            tag_local[ch] = {'direction': direction, 'head': head, 'matrix': M_barrel}
    # Nothing fixes a barrel's orientation on a flexible linker, and that orientation is what sets kappa^2,
    # the orientation term of the Foerster rate. As first placed, the two hero dipoles came out nearly
    # perpendicular (kappa^2 0.07 by the conjugated-ring axis): the geometry of a sensor that does NOT
    # transfer, which drawing the arrows would put on screen against the film's own ideal case. So each pair
    # is turned on the end of its linker until the two are near-parallel and side by side (Dan, 2026-12-23).
    # Not the kappa^2 maximum: that is head to tail (kappa^2 4), where the two arrows lie along the line
    # between them and the camera sees them end-on. Side by side gives kappa^2 about 1 - still well above the
    # free-rotation 2/3 that FRET measurements assume - and reads on screen as two oscillators in step, which
    # is the picture the beat has to carry. A staging choice: reported here and in record.md, and no rate or
    # distance is claimed from it.
    # Tried in order, and the first that leaves the two barrels clear of each other is taken: how nearly
    # parallel the dipoles must be, how square to the line between them, and how far the barrels must stay
    # apart. Being parallel is not on its own enough - two parallel dipoles both leaning 55 deg off that line
    # cancel to kappa^2 0 - so both tolerances are needed to land near kappa^2 1.
    COUPLING_TOLERANCES = [(0.97, 0.30, 9.0), (0.94, 0.38, 7.0), (0.88, 0.45, 5.0), (0.80, 0.50, BARREL_GAP)]
    TILT, TILTS, ROLLS, SHORTLIST = 55.0, 5, 18, 20000

    def turned_barrel(ch, tilt_x, tilt_y, roll):
        """The barrel's placement turned about its own head: `roll` about the linker, then tilted off it."""
        M, head = tag_local[ch]['matrix'], tag_local[ch]['head']
        d = tag_local[ch]['direction']
        side = S.unit(np.cross(d, [0.31, 0.57, 0.76]))
        R = (S.axis_rotation(np.cross(d, side), tilt_y) @ S.axis_rotation(side, tilt_x)
             @ S.axis_rotation(d, roll))
        return matrix_from(R @ M[:3, :3], R @ (M[:3, 3] - head) + head)

    def dipole_of(ch, M):
        bar, mask = barrels[tag_role[ch]], chrom[tag_role[ch]]
        return S.transition_dipole(bar, mask, M), St.transform(bar['xyz'][mask], M).mean(0)
    angles = [(tx, ty, rz)
              for tx in np.radians(np.linspace(-TILT, TILT, TILTS))
              for ty in np.radians(np.linspace(-TILT, TILT, TILTS))
              for rz in np.linspace(0, 2 * math.pi, ROLLS, endpoint=False)]
    kappa_before, kappa_after, kappa_tried, kappa_angle, kappa_fit = {}, {}, {}, {}, {}
    for pair in (('A', 'B'), ('C', 'D')):
        a, b = pair
        kappa_before[a + b] = round(S.orientation_factor(*[x for ch in pair for x in dipole_of(ch, tag_local[ch]['matrix'])][:2],
                                                         dipole_of(b, tag_local[b]['matrix'])[1]
                                                         - dipole_of(a, tag_local[a]['matrix'])[1]), 2)
        # Which orientations clear the proteins at all does not depend on the partner, so that is settled
        # first and only the survivors are paired up: the best couplings point the two barrels into each
        # other, so a shortlist taken on kappa^2 alone is all clashes.
        # A barrel hangs a 22 A linker off the C-terminus, so it rests close to its own protein by
        # construction: the test here is that it does not pass through one, not that it stands clear.
        near = np.vstack([extended[c] for c in TETRAMER_CHAINS])[::6]
        probe = {ch: barrels[tag_role[ch]]['xyz'][::8] for ch in pair}
        into_protein, clear = 2.0, BARREL_GAP + 0.5
        cand, dropped = {}, {}
        for ch in pair:
            every = [turned_barrel(ch, *ang) for ang in angles]
            keep = [M for M in every
                    if float(np.linalg.norm(St.transform(probe[ch], M)[:, None] - near[None], axis=2).min()) >= into_protein]
            if not keep:
                best = max(float(np.linalg.norm(St.transform(probe[ch], M)[:, None] - near[None], axis=2).min())
                           for M in every)
                raise AssertionError(f'{ch}: every orientation runs into a protein; the best keeps '
                                     f'{best:.1f} A over {len(every)} tried')
            cand[ch], dropped[ch] = keep, len(every) - len(keep)
        dip = {ch: [dipole_of(ch, M) for M in cand[ch]] for ch in pair}
        axes = {ch: np.array([d for d, _ in dip[ch]]) for ch in pair}
        mids = {ch: np.array([c for _, c in dip[ch]]) for ch in pair}
        r = mids[b][None, :, :] - mids[a][:, None, :]
        r = r / np.linalg.norm(r, axis=2)[:, :, None]
        along_a, along_b = np.einsum('ijk,ik->ij', r, axes[a]), np.einsum('ijk,jk->ij', r, axes[b])
        parallel = axes[a] @ axes[b].T
        k2 = (parallel - 3 * along_a * along_b) ** 2
        # Then walk down the couplings for the first pair that also clears the other barrel. Both tests are
        # on every eighth atom against every sixth, with the gap widened to cover what that skips.
        tried, chosen = 0, None
        for near_parallel, square_on, apart in COUPLING_TOLERANCES:
            score = np.where((np.abs(parallel) >= near_parallel) & (np.abs(along_a) <= square_on)
                             & (np.abs(along_b) <= square_on), k2, -1.0)
            if score.max() <= 0:
                continue
            for idx in np.argsort(score, axis=None)[::-1][:SHORTLIST]:
                if score.flat[idx] <= 0:
                    break
                i_, j_ = (int(v) for v in np.unravel_index(idx, k2.shape))
                tried += 1
                Xa, Xb = St.transform(probe[a], cand[a][i_]), St.transform(probe[b], cand[b][j_])
                if float(np.linalg.norm(Xa[:, None] - Xb[None], axis=2).min()) >= apart + 0.5:
                    chosen, kappa_fit[a + b] = (i_, j_), {'parallel_within_deg': round(math.degrees(math.acos(near_parallel))),
                                                          'square_within_deg': round(90 - math.degrees(math.acos(square_on))),
                                                          'barrels_apart_A': apart}
                    break
            if chosen:
                break
        assert chosen is not None, f'no clear near-parallel pairing for {pair} in {tried} tries'
        i_, j_ = chosen
        kappa_after[a + b], kappa_tried[a + b] = round(float(k2[i_, j_]), 2), tried
        kappa_angle[a + b] = round(math.degrees(math.acos(min(1.0, abs(float(parallel[i_, j_]))))), 1)
        tag_local[a]['matrix'], tag_local[b]['matrix'] = cand[a][i_], cand[b][j_]

    # Do the two barrels of the hero dimer actually clear each other? Push them apart along the C-term axis
    # until they do, and report what it cost.
    for pair in (('A', 'B'), ('C', 'D')):
        a, b = pair
        for _ in range(40):
            Xa = St.transform(barrels[tag_role[a]]['xyz'], tag_local[a]['matrix'])
            Xb = St.transform(barrels[tag_role[b]]['xyz'], tag_local[b]['matrix'])
            gap = float(np.linalg.norm(Xa[:, None] - Xb[None], axis=2).min())
            if gap >= BARREL_GAP:
                break
            push = S.unit(cterm_world[a] - cterm_world[b]) * 0.8
            for ch, sign in ((a, 1.0), (b, -1.0)):
                tag_local[ch]['head'] = tag_local[ch]['head'] + push * sign
                tag_local[ch]['matrix'] = matrix_from(tag_local[ch]['matrix'][:3, :3],
                                                      tag_local[ch]['matrix'][:3, 3] + push * sign)
        tag_report[f'{a}{b}_barrel_gap_A'] = round(gap, 2)
    tag_report['cterm_separation_A'] = {f'{a}{b}': round(float(np.linalg.norm(cterm_world[a] - cterm_world[b])), 1)
                                        for a, b in (('A', 'B'), ('C', 'D'), ('A', 'C'), ('A', 'D'), ('B', 'C'), ('B', 'D'))}
    chrom_sep = float(np.linalg.norm(
        St.transform(don['xyz'][chrom['donor']], tag_local['A']['matrix']).mean(0)
        - St.transform(acc['xyz'][chrom['acceptor']], tag_local['B']['matrix']).mean(0)))
    tag_report['chromophore_separation_A'] = round(chrom_sep, 1)
    # Measured again at the end: the clearance push above moves the barrels, which moves the dipoles.
    kappa_final = {}
    for a, b in (('A', 'B'), ('C', 'D')):
        (da, pa), (db, pb) = dipole_of(a, tag_local[a]['matrix']), dipole_of(b, tag_local[b]['matrix'])
        kappa_final[a + b] = round(S.orientation_factor(da, db, pb - pa), 2)
    dip_a, cen_a = dipole_of('A', tag_local['A']['matrix'])
    dip_b, cen_b = dipole_of('B', tag_local['B']['matrix'])
    tag_report['dipoles'] = {
        'kappa2_as_placed': kappa_before, 'kappa2_chosen': kappa_after, 'kappa2_final': kappa_final,
        'pairings_rejected_for_clearance': {k: v - 1 for k, v in kappa_tried.items()},
        'between_dipoles_deg': round(math.degrees(math.acos(min(1.0, abs(float(S.unit(dip_a) @ S.unit(dip_b)))))), 1),
        'between_the_two_dipoles_deg': kappa_angle, 'tolerance_met': kappa_fit,
        'free_rotation_average': 0.67, 'head_to_tail_maximum': 4.0, 'parallel_side_by_side': 1.0,
        'note': ('the barrels were turned on the ends of their linkers until the two dipoles are parallel '
                 'and side by side, clearing both proteins and each other. Not the kappa^2 maximum (head to '
                 'tail, 4.0): that geometry is read end-on by the camera. Nothing in any structure fixes '
                 'this angle; kappa^2 is not used to compute a rate, and no distance or R0 is drawn')}
    tag_report['note'] = ('staging choice: nothing fixes a barrel\'s orientation on a flexible-ended fusion; '
                          'no distance is drawn on screen and none is compared with R0')

    # ------------------------------------------------------------------ thermal motion
    times, rate = D.clock(FRAMES, SB.CLOCK_NS / FPS)
    # One body per protomer. The film is
    # floppier once extended than it is shut (the ATOM lesson), so the amplitudes are scaled by state.
    state_gain = track([(1, SB.RMSF['closed'] / SB.RMSF['extended']), (T['extend'][0], SB.RMSF['closed'] / SB.RMSF['extended']),
                        (T['extend'][1], 1.0), (T['dock'][1], 1.0),
                        (T['join'][1], SB.RMSF['oligomer'] / SB.RMSF['extended']), (FRAMES, SB.RMSF['oligomer'] / SB.RMSF['extended'])])
    protomer_motion = {}
    for k, ch in enumerate(TETRAMER_CHAINS):
        own = D.protein_motion(np.random.default_rng(41 + k), local_snaps[ch][-1], body['resn'], resi, name,
                               body['chain'], times, rate * SB.EXPOSURE, rmsf=SB.RMSF['extended'],
                               tau=SB.ANM['tau'], cutoff=SB.ANM['cutoff'],
                               modes=MODES['hero'] if ch in HERO else MODES['near'],
                               chi_sd=SB.CHI['sd'], chi_tau=SB.CHI['tau'])
        own['q'] = own['q'] * state_gain[:, None]
        protomer_motion[ch] = own
    motion_ripk3 = D.protein_motion(np.random.default_rng(7), ripk3['xyz'] - ripk3['xyz'].mean(0),
                                    ripk3['resn'], ripk3['resi'], ripk3['name'], ripk3['chain'], times,
                                    rate * SB.EXPOSURE, rmsf=SB.RMSF['closed'], tau=SB.ANM['tau'],
                                    cutoff=SB.ANM['cutoff'], modes=MODES['near'], chi_sd=SB.CHI['sd'],
                                    chi_tau=SB.CHI['tau'])

    # ------------------------------------------------------------------ controllers, camera
    camera = bpy.data.objects.new(PREFIX + 'Camera', bpy.data.cameras.new(PREFIX + 'Camera'))
    col_rig.objects.link(camera)
    scene.camera = camera
    aim = SC.empty(PREFIX + 'Aim', col_rig)
    ctl_mark = SC.empty(PREFIX + 'Ctl_Mark', col_rig)        # x: how many phosphosites have been marked
    ctl_ripk3 = SC.empty(PREFIX + 'Ctl_Ripk3', col_rig)      # x: RIPK3's opacity
    ctl_far = SC.empty(PREFIX + 'Ctl_Far', col_rig)          # x: the other two tetramers' opacity
    ctl_near = SC.empty(PREFIX + 'Ctl_Near', col_rig)        # x: the second dimer's opacity (C and D)
    ctl_b = SC.empty(PREFIX + 'Ctl_B', col_rig)              # x: the mScarlet3 copy's opacity
    ctl_tag = {'A': SC.empty(PREFIX + 'Ctl_TagA', col_rig),  # x: the opacity of the two hero tags
               'B': SC.empty(PREFIX + 'Ctl_TagB', col_rig)}
    tag_ctl = {'A': ctl_tag['A'], 'B': ctl_tag['B'], 'C': ctl_near, 'D': ctl_near}
    clock_empty = SC.empty(PREFIX + 'Clock', col_rig)        # x: molecular time, ns (lipid motion reads it)

    sink = track([(1, 0.0), (T['approach_mem'][0], 0.0), (T['insert'][1], 1.0), (FRAMES, 1.0)])
    gather = track([(1, 1.0), (T['gather'][0], 1.0), (T['gather'][1], 0.0), (FRAMES, 0.0)])

    def tetramer_offset(k, f):
        """Where tetramer k sits on frame f (0-based): the extra copies drift in during 'gather'."""
        base = TETRAMER_OFFSETS[k] - np.array([0.0, 0.0, ASSEMBLY_SINK]) * sink[f]
        if k == 0:
            return base
        return base + S.unit(TETRAMER_OFFSETS[k] + np.array([0.0, 0.0, 60.0])) * TETRAMER_ENTRY * gather[f]

    R_stage_1 = S.axis_rotation([0.0, 0.0, 1.0], math.radians(STAGE_TURN[0]))
    R_stage_2 = S.axis_rotation([0.0, 0.0, 1.0], math.radians(STAGE_TURN[1]))
    stage_pose = {'A': (R_stage_1, STAGE_1)}

    def staged(ch, X):
        """Put coordinates in 4BTF's own frame where the RIPK3 beats are staged.

        A protomer object's contents are in its docked pose's frame, so parking it at the staging pose means
        the stage transform comes first and the staging turn second. Anything standing next to it there -
        RIPK3, the nucleotide, the phosphate groups - has to go through exactly the same pair, or it ends up
        a hundred angstroms away from the protein it is holding."""
        R, t = stage_pose[ch]
        return St.transform(np.atleast_2d(X), T_stage) @ R.T + t
    site_staged = staged('A', site[None])[0]
    def flat(v):
        v = np.asarray(v, float) * np.array([1.0, 1.0, 0.0])
        return S.unit(v)

    def turn(v, degrees):
        return S.axis_rotation([0.0, 0.0, 1.0], math.radians(degrees)) @ v

    # Every protomer pose is (rotation, where the object's origin - its pseudokinase centroid - sits). A goes
    # free -> bound -> released -> dimer; B stands beside A for 'tagging', then re-enters at its own stage.
    dock_pose = {ch: rigid(docked[ch]) for ch in TETRAMER_CHAINS}
    bound = (R_stage_1 @ dock_pose['A'][0], R_stage_1 @ dock_pose['A'][1] + STAGE_1)
    off_ripk3 = S.unit(staged('A', closed).mean(0) - staged('A', ripk3['xyz']).mean(0))
    released = (bound[0], bound[1] + off_ripk3 * RELEASE_STANDOFF)
    # The second copy re-enters on the side it docks from, so the two close in without crossing over.
    entry_b = (R_stage_2 @ dock_pose['B'][0],
               released[1] + flat(dock_pose['B'][1] - dock_pose['A'][1]) * PARTNER_SPACING)
    # In the 'tagging' view (azimuth 0) the free copies are turned so A's tag points to screen left and B's to
    # screen right: neither tag then crosses its own protein or the other copy.
    ca_mask = name == 'CA'

    def tail_heading(ch, R):
        shut = S.local_frame(local_snaps[ch][1][ca_mask], resi[ca_mask], CTERM)[1]
        opened = S.local_frame(local_snaps[ch][-1][ca_mask], resi[ca_mask], CTERM)[1]
        v = R @ shut.T @ opened @ dock_pose[ch][0].T @ tag_local[ch]['direction']
        return math.degrees(math.atan2(v[1], v[0]))

    def turned_to(ch, R, heading_deg):
        return S.axis_rotation([0.0, 0.0, 1.0], math.radians(heading_deg - tail_heading(ch, R))) @ R
    free_a = (turned_to('A', bound[0], 180.0), bound[1] + off_ripk3 * FREE_STANDOFF)
    # B's closed body sits in its own docked frame; line it up with A's before turning it.
    same, _ = S.fit(local_snaps['B'][1][psk], local_snaps['A'][1][psk])
    free_b = (turned_to('B', free_a[0] @ same[:3, :3], 0.0), free_a[1] + np.array([PAIR_SPACING, 0.0, 0.0]))

    def quat(R):
        return Matrix(np.asarray(R).tolist()).to_quaternion()
    bind = track([(1, 0.0), (T['bind'][0], 0.0), (T['bind'][1], 1.0)])
    leave = track([(1, 0.0), (T['release'][0], 0.0), (T['release'][1], 1.0)])
    travel = track([(1, 0.0), (T['approach'][0], 0.0), (T['dock'][1], 1.0)])
    join = track([(1, 0.0), (T['join'][0], 0.0), (T['join'][1], 1.0)])
    q_of = {'free_a': quat(free_a[0]), 'bound': quat(bound[0]), 'free_b': quat(free_b[0]),
            'entry_b': quat(entry_b[0]), **{ch: quat(dock_pose[ch][0]) for ch in TETRAMER_CHAINS}}
    # Straight in from the side the two dimers' bundles interlock (0.3 A between Calphas); this far round, they
    # pass each other at 4 A or more all the way (RESULT 'staging' measures it).
    dimer_axis = turn(flat(np.vstack([extended['C'], extended['D']]).mean(0)
                           - np.vstack([extended['A'], extended['B']]).mean(0)), DIMER_ENTRY_TURN)

    def pose(ch, f):
        """(quaternion, location) of protomer `ch` on frame f (0-based). The objects, the phosphates and the
        label anchors all read this one function."""
        home = dock_pose[ch][1] + tetramer_offset(0, f)
        if ch in ('C', 'D'):
            return q_of[ch], home + dimer_axis * DIMER_ENTRY * (1.0 - join[f])
        if ch == 'A':
            q = q_of['free_a'].slerp(q_of['bound'], float(bind[f]))
            loc = free_a[1] * (1 - bind[f]) + bound[1] * bind[f] + off_ripk3 * RELEASE_STANDOFF * leave[f]
        elif f + 1 <= T['second_away'][1]:
            return q_of['free_b'], free_b[1]
        else:
            q, loc = q_of['entry_b'], entry_b[1]
        u = float(travel[f])
        return q.slerp(q_of[ch], u), loc * (1 - u) + home * u

    def place(X, R, t):
        return np.atleast_2d(X) @ np.asarray(R).T + t
    closed_a = local_snaps['A'][1]
    free_centre = place(closed_a, *free_a).mean(0) - np.array([0.0, 0.0, 9.0])     # lifts it off the caption
    pair_centre = (free_centre + place(local_snaps['B'][1], *free_b).mean(0)) / 2
    complex_centre = np.vstack([place(closed_a, *bound), staged('A', ripk3['xyz'])]).mean(0)

    def box_centre(*clouds):
        X = np.vstack(clouds)
        return (X.min(0) + X.max(0)) / 2

    def with_tag(ch, R, t):
        """An extended protomer and its barrel, posed: what the wide shots have to hold."""
        bar = St.transform(St.transform(barrels[tag_role[ch]]['xyz'], tag_local[ch]['matrix']),
                           np.linalg.inv(docked[ch]))
        return place(np.vstack([local_snaps[ch][-1], bar]), R, t)
    approach_centre = (free_a[1] + staged('A', ripk3['xyz']).mean(0)) / 2
    long_a = with_tag('A', *released)
    home = {ch: with_tag(ch, *dock_pose[ch]) for ch in TETRAMER_CHAINS}
    extended_centre = box_centre(long_a)
    gathering = box_centre(long_a, with_tag('B', *entry_b)) - np.array([0.0, 0.0, 38.0])   # lifts the feet off the caption
    meeting = box_centre(home['A'], home['B'])
    barrels_centre = box_centre(*(St.transform(barrels[tag_role[ch]]['xyz'], tag_local[ch]['matrix']) for ch in HERO),
                                cterm_world['A'][None], cterm_world['B'][None])
    assembly_rest = box_centre(*home.values())
    assembly_track = assembly_rest + np.array([0.0, 0.0, -ASSEMBLY_SINK]) * sink[:, None]
    bilayer_rest = np.array([0.0, 0.0, MEMBRANE_AIM])
    points = {'mlkl_free': free_centre, 'pair_free': pair_centre, 'approach': approach_centre, 'complex': complex_centre,
              'kinase_site': site_staged, 'released': place(closed_a, *released).mean(0),
              'extended': extended_centre, 'gathering': gathering, 'meeting': meeting, 'cterm': barrels_centre,
              'assembly': assembly_rest, 'bilayer': bilayer_rest}
    path = TL.camera_path(list(SB.CAMERA), points, FRAMES)
    # The last two beats are the only ones aimed at the assembly, and the assembly's only motion is its descent onto
    # the bilayer, which begins after those aims are already in force. So the whole rig rides the same
    # descent: the framing the storyboard asks for is held exactly while the subject sinks.
    path = [(f, np.asarray(loc) + np.array([0.0, 0.0, -ASSEMBLY_SINK]) * sink[f - 1],
             np.asarray(aim_pt) + np.array([0.0, 0.0, -ASSEMBLY_SINK]) * sink[f - 1], dist, lens)
            for f, loc, aim_pt, dist, lens in path]
    rig.bake_camera(camera, aim, path, SB.APERTURE_RATIO, clip=(0.5, 4000.0))

    # ------------------------------------------------------------------ materials
    ribbon_alpha = look.ribbon_material(PREFIX + 'Protomer')
    accent_ng = accent_group(PREFIX, SB.PHOSPHO_RGB)
    fade_ng = fade_group(PREFIX)
    atoms_mat = look.attr_material(PREFIX + 'Atoms', roughness=0.38, specular=0.5, sheen=0.1)
    _ = ribbon_alpha

    excite, fret = T['excite'], T['fret']
    donor_keys = [(1, 0.0), (excite[0], 0.0), (excite[1], SB.EMISSION['donor_peak']),
                  (fret[0], SB.EMISSION['donor_peak']), (fret[1], SB.EMISSION['donor_after']),
                  (FRAMES, SB.EMISSION['donor_after'])]
    acceptor_keys = [(1, SB.EMISSION['acceptor_before']), (fret[0], SB.EMISSION['acceptor_before']),
                     (fret[1], SB.EMISSION['acceptor_peak']), (FRAMES, SB.EMISSION['acceptor_peak'])]
    # The hero pair light up on the 'fret' keys. Every later dimer already has its own pair in range, so it
    # arrives in the same after-transfer state (Dan, 2026-12-23).
    lit_mat = {'donor': barrel_material('DonorLit', SB.DONOR_DARK, SB.DONOR_RGB, donor_keys, alpha='alpha'),
               'acceptor': barrel_material('AcceptorLit', SB.ACCEPTOR_DARK, SB.ACCEPTOR_RGB, acceptor_keys,
                                           alpha='alpha')}
    after_mat = {'donor': barrel_material('DonorAfter', SB.DONOR_DARK, SB.DONOR_RGB,
                                          [(1, SB.EMISSION['donor_after'])], alpha='alpha'),
                 'acceptor': barrel_material('AcceptorAfter', SB.ACCEPTOR_DARK, SB.ACCEPTOR_RGB,
                                             [(1, SB.EMISSION['acceptor_peak'])], alpha='alpha')}

    # ------------------------------------------------------------------ the protomers
    phospho_mark = np.zeros(n_body)
    for k, r in enumerate(SB.PHOSPHOSITES, start=1):
        phospho_mark[resi == r] = k
    objects, dyn_groups = {}, {}
    for ch in TETRAMER_CHAINS:
        idx = TETRAMER_CHAINS.index(ch)
        rgb = SB.MLKL_PROTOMER_RGB[idx]
        col = color.shade(rng, rgb, n_body, 0.18, 1.0)
        mot = protomer_motion[ch]
        n_modes = mot['q'].shape[1]
        modes_tab, _, rows = mesh.dynamics_tables(PREFIX + ch, mot, col_rig)
        dyn_groups[ch] = groups.dynamics(PREFIX + ch, modes_tab, rows, n_modes, None, name='Dyn' + ch)
        hero = ch in HERO
        per_atom = {'col': col, 'mark': phospho_mark,
                    **{f'm{k}': mot['shapes'][:, :, k] for k in range(n_modes)}}
        material = look.ribbon_material(PREFIX + 'Mat' + ch, alpha=None if ch == 'A' else 'alpha')
        obj, verts, segs = ribbon_object(PREFIX + 'Protomer' + ch, {**body, 'xyz': local_snaps[ch][0] if hero
                                                                    else local_snaps[ch][-1]},
                                         body_ss, per_atom, col_main, material,
                                         k=RIBBON_K['hero'] if hero else RIBBON_K['near'])
        if hero:
            # The ribbon is rebuilt at every snapshot, so the extension is the one coordinate source.
            shapes = []
            for k, snap in enumerate(local_snaps[ch]):
                v, _, _, parts = Ct.cartoon({**body, 'xyz': snap}, body_ss, k=RIBBON_K['hero'])
                # A snapshot whose chain splits differently would join the wrong residues with a straight ribbon.
                assert [len(q['atoms']) for q in parts] == [len(q['atoms']) for q in segs], (ch, k)
                shapes.append(v)
            key = play(obj, shapes)
            SC.keys(key, 'eval_time', [(f + 1, 10.0 * float(v)) for f, v in enumerate(conformation[ch])
                                       if f in (0, FRAMES - 1) or v != conformation[ch][f - 1]
                                       or v != conformation[ch][min(f + 1, FRAMES - 1)]])
            SC.set_linear(key)
        md = obj.modifiers.new('Accent', 'NODES')
        md.node_group = accent_ng
        set_modifier_inputs(md, {'Control': ctl_mark})
        if ch != 'A':
            md = obj.modifiers.new('Fade', 'NODES')
            md.node_group = fade_ng
            set_modifier_inputs(md, {'Control': ctl_b if ch == 'B' else ctl_near})
        md = obj.modifiers.new('Motion', 'NODES')
        md.node_group = dyn_groups[ch]
        objects[ch] = obj

    poses = {ch: [pose(ch, f) for f in range(FRAMES)] for ch in TETRAMER_CHAINS}
    for ch in TETRAMER_CHAINS:
        key_rigid(objects[ch], np.array([loc for _, loc in poses[ch]]), [q for q, _ in poses[ch]])

    # ------------------------------------------------------------------ the tags: linker helix and barrel
    # The donor's arrow starts at 'excite' and dies away across 'fret'; the acceptor's takes its place. They
    # overlap, which is the point: the coupling is what hands the oscillation over.
    dipole_envelope = {
        'A': track([(1, 0.0), (T['excite'][0], 0.0), (T['excite'][1], 1.0), (T['fret'][0], 1.0),
                    (T['fret'][1], 0.22), (B['dimer'][1] - 10, 0.0)]),
        'B': track([(1, 0.0), (T['fret'][0], 0.0), (T['fret'][1], 1.0), (B['dimer'][1] - 10, 0.0)])}
    field_envelope = track([(1, 0.0), (T['fret'][0] - 6, 0.0), (T['fret'][0] + 6, 1.0),
                            (T['fret'][1] - 2, 1.0), (T['fret'][1] + 10, 0.0)])
    dipole_local = {}
    tag_objects, tag_track, tag_parts = {}, {}, {}
    for ch in TETRAMER_CHAINS:
        role = tag_role[ch]
        inv = np.linalg.inv(docked[ch])
        head_local = St.transform(tag_local[ch]['head'][None], inv)[0]
        cterm_local = St.transform(cterm_world[ch][None], inv)[0]
        direction_local = S.unit(head_local - cterm_local)
        ca_h, c_h, o_h = S.helix_backbone(cterm_local + direction_local * SB.LINKER_RISE, direction_local,
                                          linker_residues, rise=SB.LINKER_RISE)
        n_lin = len(ca_h)
        lin_xyz = np.empty((n_lin * 3, 3))
        lin_xyz[0::3], lin_xyz[1::3], lin_xyz[2::3] = ca_h, c_h, o_h
        # A few coil points join the helix to the protein's last residue and to the barrel's first, so the chain
        # reads as one: the barrels were nudged apart to clear each other, which leaves short gaps.
        bar0 = St.transform(St.transform(S.calphas(barrels[role])['xyz'][:1], tag_local[ch]['matrix']), inv)[0]
        def bridge(a, b):
            m = max(0, int(math.ceil(np.linalg.norm(b - a) / S.CA_SPACING)) - 1)
            u = np.linspace(0, 1, m + 2)[1:-1, None]
            c = a * (1 - u) + b * u
            return np.stack([c, c + S.unit(b - a) * 1.5, c + S.unit(b - a) * 1.5 + S.unit(np.cross(b - a, [0.3, 0.5, 0.8])) * 1.2],
                            1).reshape(-1, 3)
        def joint(p):
            return np.stack([p, p + direction_local * 1.5, p + direction_local * 1.5 + S.unit(np.cross(direction_local, [0.3, 0.5, 0.8]))])
        before = np.vstack([joint(cterm_local), bridge(cterm_local, ca_h[0])])
        after = np.vstack([bridge(ca_h[-1], bar0), joint(bar0)])
        helix_atoms = np.zeros(len(before) + len(lin_xyz) + len(after), bool)
        helix_atoms[len(before):len(before) + len(lin_xyz)] = True
        lin_xyz = np.vstack([before, lin_xyz, after])
        n_lt = len(lin_xyz)
        n_lin = n_lt // 3
        linker_tab = {'chain': np.full(n_lt, 'L'),
                      'resi': np.repeat(np.arange(1, n_lin + 1), 3),
                      'resn': np.full(n_lt, 'ALA'),
                      'name': np.tile(np.array(['CA', 'C', 'O']), n_lin),
                      'alt': np.full(n_lt, '.'),
                      'element': np.tile(np.array(['C', 'C', 'O']), n_lin),
                      'occupancy': np.ones(n_lt), 'model': np.ones(n_lt, int), 'xyz': lin_xyz}
        lin_ss = np.where(helix_atoms, Ct.HELIX, Ct.COIL)
        lin_col = color.shade(rng, SB.LINKER_RGB, len(linker_tab['name']), 0.2, 1.0)
        lin_obj, _, _ = ribbon_object(PREFIX + 'Linker' + ch, linker_tab, lin_ss, {'col': lin_col},
                                      col_main, look.ribbon_material(PREFIX + 'LinkerMat' + ch, alpha='alpha'),
                                      k=4)
        md = lin_obj.modifiers.new('Fade', 'NODES')
        md.node_group = fade_ng
        set_modifier_inputs(md, {'Control': tag_ctl[ch]})

        bar = barrels[role]
        bar_local = {**bar, 'xyz': St.transform(St.transform(bar['xyz'], tag_local[ch]['matrix']), inv)}
        bar_ss = Ct.secondary_structure(don_lines if role == 'donor' else acc_lines, bar_local)
        prot = np.isin(bar_local['resn'], list(S.AA3))
        dark_rgb = SB.DONOR_DARK if role == 'donor' else SB.ACCEPTOR_DARK
        bar_prot = St.select(bar_local, prot)
        bar_col = color.shade(rng, (dark_rgb, tuple(min(255, c + 40) for c in dark_rgb)),
                              len(bar_prot['name']), 0.2, 1.0)
        hero_pair = ch in HERO
        bar_mat = lit_mat[role] if hero_pair else after_mat[role]
        bar_obj, _, _ = ribbon_object(PREFIX + 'Barrel' + ch, bar_prot, bar_ss[prot], {'col': bar_col},
                                      col_main, bar_mat, k=RIBBON_K['near'] if hero_pair else RIBBON_K['far'])
        md = bar_obj.modifiers.new('Fade', 'NODES')
        md.node_group = fade_ng
        set_modifier_inputs(md, {'Control': tag_ctl[ch]})
        tag_parts[role, ch] = (linker_tab, lin_ss, bar_prot, bar_ss[prot])

        # The chromophore itself, ball-and-stick inside the barrel.
        cmask = bar_local['resn'] == (S.DONOR_CHROMOPHORE if role == 'donor' else S.ACCEPTOR_CHROMOPHORE)
        cg = St.select(bar_local, cmask)
        n_c = len(cg['name'])
        c_edges = St.bonds(cg, cg['xyz'])
        c_ng = groups.molecule(PREFIX, None, 0.0, SB.BALL_SCALE, SB.STICK_RADIUS, name='Chromo' + ch)
        c_rgb = SB.DONOR_RGB if role == 'donor' else SB.ACCEPTOR_RGB
        c_col = color.tile(c_rgb, n_c)
        c_obj = mesh.points_mesh(PREFIX + 'Chromophore' + ch, cg['xyz'], c_edges, {
            'vdw': ('FLOAT', St.radii(cg['element'])), 'role': ('FLOAT', np.ones(n_c)),
            'ball': ('FLOAT', np.ones(n_c)), 'stick_w': ('FLOAT', np.ones(n_c)),
            'dilate': ('FLOAT_VECTOR', np.zeros((n_c, 3))),
            'g0': ('FLOAT', np.ones(n_c)), 'g1': ('FLOAT', np.zeros(n_c)), 'g2': ('FLOAT', np.zeros(n_c)),
            'col_ctx': ('FLOAT_COLOR', c_col), 'col_hi': ('FLOAT_COLOR', c_col),
            'emit_w': ('FLOAT', np.ones(n_c)), 'glow_w': ('FLOAT', np.zeros(n_c))}, col_main)
        md = c_obj.modifiers.new('Atoms', 'NODES')
        md.node_group = c_ng
        set_modifier_inputs(md, {'Material': atoms_mat, 'Camera': camera, 'Target': aim, 'Slab': aim,
                                 'Cut': ctl_far, 'Look': ctl_mark, 'Path Control': ctl_far,
                                 'Cut Enable': 0.0})
        children = [lin_obj, bar_obj, c_obj]
        if ch in HERO:
            # The transition dipole, drawn through the chromophore: the thing that oscillates, and whose angle
            # to its partner decides whether the pair couples at all.
            axis = S.transition_dipole(bar_local, cmask)
            centre = bar_local['xyz'][cmask & np.isin(bar_local['name'], S.CONJUGATED)].mean(0)
            av, af = S.arrow_mesh(DIPOLE_LENGTH, shaft=0.028, head=0.14, head_width=0.072, sides=16)
            frame = np.vstack([S.unit(np.cross(axis, [0.31, 0.57, 0.76])), np.zeros(3), axis])
            frame[1] = np.cross(frame[2], frame[0])
            arrow = mesh.surface_mesh(PREFIX + 'Dipole' + ch, av @ frame + centre, af, None, col_main)
            arrow.data.materials.append(emissive_material(
                PREFIX + 'DipoleMat' + ch, SB.DIPOLE_RGB,
                pulse_keys(FRAMES, dipole_envelope[ch], DIPOLE_PULSE, floor=0.62),
                peak=SB.DIPOLE_EMISSION))
            visible_while([arrow], dipole_envelope[ch])
            children.append(arrow)
            dipole_local[ch] = (centre, axis)
        for child in children:
            child.parent = objects[ch]
        visible(c_obj, {'A': [(T['tag_join']['A'][0] + 14, FRAMES)],
                        'B': [(T['tag_join']['B'][0] + 14, T['second_away'][0] + 8), (T['second_back'][1] - 6, FRAMES)]
                        }.get(ch, [(T['join'][0] + 16, FRAMES)]))
        tag_objects[ch] = tuple(children)

        # The tag rides the C-terminus: its local transform follows the C-term's own frame through the morph, plus
        # that residue's thermal motion and a few degrees of give about the join. In 'tagging' the two hero tags
        # first come in from outside the frame, turning as they do.
        ca_mask = name == 'CA'
        o0, F0 = S.local_frame(local_snaps[ch][-1][ca_mask], resi[ca_mask], CTERM)
        tail = int(np.nonzero((resi == CTERM) & ca_mask)[0][0])
        mot = protomer_motion[ch]
        wobble = D.ou(np.random.default_rng(61 + TETRAMER_CHAINS.index(ch)), times, rate * SB.EXPOSURE, (3,),
                      math.radians(SB.BARREL_WOBBLE) / math.sqrt(3), BARREL_TAU)
        barrel_mid = bar_prot['xyz'].mean(0)
        arrive = (track([(1, 0.0), (T['tag_join'][ch][0], 0.0), (T['tag_join'][ch][1], 1.0)]) if ch in HERO
                  else np.ones(FRAMES))
        locs, quats, rots = [], [], []
        for f in range(FRAMES):
            o, F = S.local_frame(shape_at(ch, f, ca_mask), resi[ca_mask], CTERM)
            angle = float(np.linalg.norm(wobble[f]))
            give = S.axis_rotation(S.unit(wobble[f]), angle) if angle > 1e-9 else np.eye(3)
            R = give @ F.T @ F0
            loc = o + mot['shapes'][tail] @ mot['q'][f] - R @ o0
            if arrive[f] < 1.0:
                away = 1.0 - float(arrive[f])
                spin = S.axis_rotation(S.unit([0.5, 0.3, 0.8]), math.radians(TAG_TUMBLE) * away)
                R_obj = np.array(poses[ch][f][0].to_matrix())
                side = np.array([-1.0 if ch == 'A' else 1.0, 0.0, 0.35])
                loc = loc + R @ (barrel_mid - spin @ barrel_mid) + R_obj.T @ S.unit(side) * TAG_ENTRY * away
                R = R @ spin
            locs.append(loc)
            rots.append(R)
            quats.append(quat(R))
        for child in children:
            key_rigid(child, np.array(locs), quats)
        tag_track[ch] = (np.array(locs), rots)

    # ------------------------------------------------------------------ the coupling between the two dipoles
    def tag_point(ch, local_point):
        """A point of the linker or barrel on every frame: those ride the C-terminus on a transform of their
        own, on top of the protomer's own pose."""
        tag_loc, tag_rot = tag_track[ch]
        return np.array([np.array(q.to_matrix()) @ (tag_rot[f] @ local_point + tag_loc[f]) + loc
                         for f, (q, loc) in enumerate(poses[ch])])
    chromophore_track = {ch: tag_point(ch, dipole_local[ch][0]) for ch in HERO}

    # The near field the two share, as nested loops around the pair. One mesh in a canonical frame (donor at
    # the origin, acceptor at (0, 0, 1)), keyed onto the two chromophores each frame so it follows their
    # thermal motion instead of being a fixed prop. Loops rather than lines running from one to the other:
    # those read as something crossing the gap, and in FRET nothing does.
    arc_verts, arc_faces = [], []
    for arc in S.field_loops(semi_long=(0.62, 0.74, 0.88), semi_short=(0.15, 0.26, 0.38), planes=3):
        v, f_ = S.tube_mesh(arc, FIELD_RADIUS / 56.0, sides=6)
        arc_faces += [tuple(i + len(arc_verts) for i in face) for face in f_]
        arc_verts += list(v)
    field = mesh.surface_mesh(PREFIX + 'Coupling', np.array(arc_verts), arc_faces, None, col_main)
    field.data.materials.append(emissive_material(PREFIX + 'CouplingMat', SB.FIELD_RGB,
                                                  pulse_keys(FRAMES, field_envelope, DIPOLE_PULSE),
                                                  peak=SB.FIELD_EMISSION, ceiling=SB.FIELD_ALPHA))
    field.rotation_mode = 'QUATERNION'
    for f in range(FRAMES):
        a, b = chromophore_track['A'][f], chromophore_track['B'][f]
        span = float(np.linalg.norm(b - a))
        field.location = a
        field.rotation_quaternion = Matrix(S.rotation_between([0.0, 0.0, 1.0], (b - a) / span).tolist()).to_quaternion()
        field.scale = (span, span, span)
        for path_ in ('location', 'rotation_quaternion', 'scale'):
            field.keyframe_insert(path_, frame=f + 1)
    SC.set_linear(field)
    visible_while([field], field_envelope)
    fret_separation = np.linalg.norm(chromophore_track['B'] - chromophore_track['A'], axis=1)

    # ------------------------------------------------------------------ RIPK3 and the phosphate transfers
    r_centre = ripk3['xyz'].mean(0)
    # Pin RIPK3's label on the part of it that MLKL is not sitting in front of, or the leader line ends in
    # the middle of the orange body and names the wrong protein.
    clear = np.linalg.norm(ripk3['xyz'][:, None] - closed[::7][None], axis=2).min(1) > 24.0
    ripk3_label = staged('A', (ripk3['xyz'][clear] if clear.any() else ripk3['xyz']).mean(0)[None])[0]
    r_col = color.shade(rng, SB.RIPK3_RGB, len(ripk3['name']), 0.18, 1.0)
    r_ss = Ct.secondary_structure(cx_lines, ripk3)
    n_rmodes = motion_ripk3['q'].shape[1]
    r_tab, _, r_rows = mesh.dynamics_tables(PREFIX + 'Ripk3', motion_ripk3, col_rig)
    r_dyn = groups.dynamics(PREFIX + 'Ripk3', r_tab, r_rows, n_rmodes, None, name='DynRipk3')
    r_obj, _, _ = ribbon_object(PREFIX + 'Ripk3', {**ripk3, 'xyz': ripk3['xyz'] - r_centre}, r_ss,
                                {'col': r_col, **{f'm{k}': motion_ripk3['shapes'][:, :, k] for k in range(n_rmodes)}},
                                col_main, look.ribbon_material(PREFIX + 'Ripk3Mat', alpha='alpha'),
                                k=RIBBON_K['near'])
    md = r_obj.modifiers.new('Fade', 'NODES')
    md.node_group = fade_ng
    set_modifier_inputs(md, {'Control': ctl_ripk3})
    md = r_obj.modifiers.new('Motion', 'NODES')
    md.node_group = r_dyn
    R_s, t_s = stage_pose['A']
    r_obj.rotation_mode = 'QUATERNION'
    r_obj.location = staged('A', r_centre[None])[0]
    r_obj.rotation_quaternion = Matrix((R_s @ R_stage).tolist()).to_quaternion()

    # AMP-PNP, ball-and-stick in the kinase site, riding with RIPK3.
    n_anp = len(anp['name'])
    anp_edges = St.bonds(anp, anp['xyz'])
    anp_col = color.tile(SB.NUCLEOTIDE_RGB, n_anp)
    anp_ng = groups.molecule(PREFIX, None, 0.0, SB.BALL_SCALE, SB.STICK_RADIUS, name='Anp')
    anp_obj = mesh.points_mesh(PREFIX + 'Anp', anp['xyz'] - r_centre, anp_edges, {
        'vdw': ('FLOAT', St.radii(anp['element'])), 'role': ('FLOAT', np.ones(n_anp)),
        'ball': ('FLOAT', np.ones(n_anp)), 'stick_w': ('FLOAT', np.ones(n_anp)),
        'dilate': ('FLOAT_VECTOR', np.zeros((n_anp, 3))),
        'g0': ('FLOAT', np.ones(n_anp)), 'g1': ('FLOAT', np.zeros(n_anp)), 'g2': ('FLOAT', np.zeros(n_anp)),
        'col_ctx': ('FLOAT_COLOR', anp_col), 'col_hi': ('FLOAT_COLOR', anp_col),
        'emit_w': ('FLOAT', np.zeros(n_anp)), 'glow_w': ('FLOAT', np.zeros(n_anp))}, col_main)
    md = anp_obj.modifiers.new('Atoms', 'NODES')
    md.node_group = anp_ng
    set_modifier_inputs(md, {'Material': atoms_mat, 'Camera': camera, 'Target': aim, 'Slab': aim,
                             'Cut': ctl_far, 'Look': ctl_mark, 'Path Control': ctl_far, 'Cut Enable': 0.0})
    anp_obj.parent = r_obj
    visible(anp_obj, [(T['ripk3_in'][1] - 8, T['release'][1] + 8)])

    # Three PO3 groups, each travelling from the nucleotide to its serine or threonine hydroxyl, then riding that
    # residue for the rest of the film. The docking and the transfers are staged (brief.md). The other
    # protomers were phosphorylated off screen, so they carry the same three groups from when they appear.
    sites = {}
    for r in SB.PHOSPHOSITES:
        want = 'OG' if str(body['resn'][resi == r][0]) == 'SER' else 'OG1'
        sites[r] = int(np.nonzero((resi == r) & (name == want))[0][0])
    gamma_centre = staged('A', gamma.mean(0)[None])[0]
    gamma_local = staged('A', gamma) - gamma_centre
    n_p = len(gamma_local)
    p_mat = look.flat_material(PREFIX + 'Po3Mat', SB.PHOSPHO_RGB, emission=0.5)
    R_bound = np.array(q_of['bound'].to_matrix())

    def hydroxyl(ch, r):
        """World position of a phosphosite's hydroxyl on every frame, thermal motion included."""
        k, mot = sites[r], protomer_motion[ch]
        return np.array([np.array(q.to_matrix()) @ (shape_at(ch, f, [k])[0] + mot['shapes'][k] @ mot['q'][f]) + loc
                         for f, (q, loc) in enumerate(poses[ch])])

    phosphate_report, hydroxyl_track = {}, {}
    for ch in TETRAMER_CHAINS:
        turns = [np.array(q.to_matrix()) @ R_bound.T for q, _ in poses[ch]]
        for k, (r, span) in enumerate(zip(SB.PHOSPHOSITES, T['transfer'])):
            where = hydroxyl(ch, r)
            if ch == 'A':
                hydroxyl_track[r] = where.copy()
                a, b = span
                arc = S.transfer_arc(gamma_centre, where[b - 1], b - a + 1)
                phosphate_report[f'{body["resn"][resi == r][0]}{r}'] = {
                    'frames': list(span), 'travel_A': round(float(np.linalg.norm(where[b - 1] - gamma_centre)), 1),
                    'staged': 'the activation loop is brought %.0f A toward the site first' % LOOP_REACH}
                where[a - 1:b] = arc
            xyz = np.array([gamma_local @ turns[f].T + where[f] for f in range(FRAMES)])
            p_obj = mesh.frame_tracks(PREFIX + f'Phosphate{ch}{k}', xyz, {
                'radius': ('FLOAT', St.radii(['P', 'O', 'O', 'O'][:n_p]) * PHOSPHATE_BALL)}, col_main)
            md = p_obj.modifiers.new('Draw', 'NODES')
            md.node_group = groups.frame_spheres(PREFIX, name=f'Po3_{ch}{k}')
            set_modifier_inputs(md, {'Material': p_mat})
            visible(p_obj, {'A': [(span[0], FRAMES)], 'B': [(T['second_back'][1] - 6, FRAMES)]
                            }.get(ch, [(T['join'][0] + 16, FRAMES)]))

    # ------------------------------------------------------------------ the other two tetramers
    far_objects = []
    for k in range(1, SB.TETRAMERS):
        R_spin = S.axis_rotation([0.0, 0.0, 1.0], math.radians(TETRAMER_SPINS[k]))
        for idx, ch in enumerate(TETRAMER_CHAINS):
            rgb = SB.MLKL_PROTOMER_RGB[idx]
            col = color.shade(rng, rgb, n_body, 0.18, 1.0)
            obj, _, _ = ribbon_object(f'{PREFIX}Far{k}{ch}', {**body, 'xyz': local_snaps[ch][-1]}, body_ss,
                                      {'col': col, 'mark': phospho_mark}, col_far,
                                      look.ribbon_material(f'{PREFIX}FarMat{k}{ch}', alpha='alpha'),
                                      k=RIBBON_K['far'])
            md = obj.modifiers.new('Accent', 'NODES')
            md.node_group = accent_ng
            set_modifier_inputs(md, {'Control': ctl_mark})
            role = tag_role[ch]
            lin_t, lin_s, bar_t, bar_s = tag_parts[role, ch]
            dark_rgb = SB.DONOR_DARK if role == 'donor' else SB.ACCEPTOR_DARK
            tag_o = [ribbon_object(f'{PREFIX}FarLinker{k}{ch}', lin_t, lin_s,
                                   {'col': color.shade(rng, SB.LINKER_RGB, len(lin_t['name']), 0.2, 1.0)}, col_far,
                                   tag_objects[ch][0].data.materials[0], k=RIBBON_K['far'])[0],
                     ribbon_object(f'{PREFIX}FarBarrel{k}{ch}', bar_t, bar_s,
                                   {'col': color.tile(dark_rgb, len(bar_t['name']))}, col_far, after_mat[role],
                                   k=RIBBON_K['far'])[0]]
            for part in tag_o:
                part.parent = obj
            for part in (obj, *tag_o):
                md = part.modifiers.new('Fade', 'NODES')
                md.node_group = fade_ng
                set_modifier_inputs(md, {'Control': ctl_far})
            R_dock, t_dock = rigid(docked[ch])
            q = Matrix((R_spin @ R_dock).tolist()).to_quaternion()
            locs = [R_spin @ t_dock + tetramer_offset(k, f) for f in range(FRAMES)]
            key_rigid(obj, np.array(locs), [q] * FRAMES)
            far_objects += [obj, *tag_o]

    # ------------------------------------------------------------------ the bilayer and the ions
    assembly_at_end = np.vstack([St.transform(extended[c], np.eye(4)) for c in TETRAMER_CHAINS])
    assembly_at_end = assembly_at_end + tetramer_offset(0, FRAMES - 1)
    # The headgroup plane is set by the 4HB's lipid-binding cluster, not by the lowest atom in the scene:
    # the last beat is about that face reaching the membrane, so the face has to arrive at it.
    cluster_z = float(np.mean([extended[c][np.isin(resi, SB.LIPID_CLUSTER)][:, 2].mean()
                               for c in TETRAMER_CHAINS])) - ASSEMBLY_SINK
    mem_z = cluster_z - 2.0
    mem = Mb.bilayer((-LIPID_BOUNDS, LIPID_BOUNDS, -LIPID_BOUNDS, LIPID_BOUNDS),
                     assembly_at_end - np.array([0.0, 0.0, mem_z]), seed=5, spacing=9.4, clearance=3.0)
    lip_xyz = mem['xyz'] + np.array([0.0, 0.0, mem_z])
    handles = Mb.lipid_handles(mem, np.random.default_rng(17), assembly_at_end - np.array([0.0, 0.0, mem_z]))
    head = mem['part'] == 'head'
    lip_col = np.where(head[:, None],
                       color.shade(rng, SB.LIPID_HEAD_RGB, len(head), 0.2, 1.0),
                       color.shade(rng, SB.LIPID_TAIL_RGB, len(head), 0.2, 1.0))
    lip_attrs = {'radius': ('FLOAT', St.radii(mem['element']) * 0.5), 'col': ('FLOAT_COLOR', lip_col),
                 'alpha': ('FLOAT', np.ones(len(head)))}
    for key, value in handles.items():
        lip_attrs[key] = ('FLOAT_VECTOR' if np.ndim(value) == 2 else 'FLOAT', value)
    lip_obj = mesh.points_mesh(PREFIX + 'Lipids', lip_xyz, None, lip_attrs, col_main)
    lipid_motion = groups.lipid_motion(PREFIX, clock_empty, {
        'head': SB.LIPID['head'], 'tail': SB.LIPID['tail'], 'axial': SB.LIPID['axial'],
        'wobble': SB.LIPID['wobble'], 'rattle': (0.35, 4.0), 'bob': (0.5, 3.0), 'flow': (0.6, 20.0, 40.0)})
    lip_ng = groups.spheres(PREFIX, thermal_group=lipid_motion, name='LipidSpheres')
    ctl_mem = SC.empty(PREFIX + 'Ctl_Mem', col_rig)
    md = lip_obj.modifiers.new('Fade', 'NODES')
    md.node_group = radius_fade_group(PREFIX)
    set_modifier_inputs(md, {'Control': ctl_mem})
    md = lip_obj.modifiers.new('Lipids', 'NODES')
    md.node_group = lip_ng
    set_modifier_inputs(md, {'Material': look.attr_material(PREFIX + 'LipidMat', roughness=0.5, specular=0.3,
                                                            alpha='alpha')})
    bake(ctl_mem, ramp(T['approach_mem'][0] - 20, T['approach_mem'][1]), 0)

    # Ions flooding through, sparse and irregular (illustrative).
    ion_start = np.column_stack([rng.uniform(-150, 150, ION_COUNT), rng.uniform(-150, 150, ION_COUNT),
                                 np.full(ION_COUNT, mem_z + 40.0)])
    ion_lo = np.tile([-170.0, -170.0, mem_z - 70.0], (ION_COUNT, 1))
    ion_hi = np.tile([170.0, 170.0, mem_z + 70.0], (ION_COUNT, 1))
    ion_tracks = Pt.brownian(np.random.default_rng(23), ion_start, times, rate * SB.ION_EXPOSURE,
                             SB.ION_D, ion_lo, ion_hi)
    ion_show = ramp(T['ions'][0], T['ions'][1])
    ion_tracks = ion_tracks + np.array([0.0, 0.0, -1.0])[None, None] * (1 - ion_show)[:, None, None] * 200.0
    ion_obj = mesh.frame_tracks(PREFIX + 'Ions', ion_tracks, {
        'radius': ('FLOAT', np.full(ION_COUNT, ION_RADIUS))}, col_main)
    md = ion_obj.modifiers.new('Ions', 'NODES')
    md.node_group = groups.frame_spheres(PREFIX, name='IonSpheres')
    visible(ion_obj, [(T['ions'][0], FRAMES)])
    set_modifier_inputs(md, {'Material': look.flat_material(PREFIX + 'IonMat', SB.ION_RGB, emission=0.3)})

    # ------------------------------------------------------------------ choreography
    bake(clock_empty, times, 0)
    mark_keys = [(1, 0.0)]
    for k, span in enumerate(T['transfer'], start=1):
        mark_keys += [(span[1] - 2, float(k) - 1.0), (span[1] + 4, float(k))]
    mark_keys.append((FRAMES, float(len(T['transfer']))))
    bake(ctl_mark, track(mark_keys), 0)
    ripk3_on = track([(1, 0.0), (T['ripk3_in'][0], 0.0), (T['ripk3_in'][1], 1.0), (T['release'][1] - 6, 1.0),
                      (T['release'][1] + 20, 0.0)])
    second = track([(1, 0.0), (T['second_copy'][0], 0.0), (T['second_copy'][1], 1.0), (T['second_away'][0], 1.0),
                    (T['second_away'][1], 0.0), (T['second_back'][0], 0.0), (T['second_back'][1], 1.0)])
    tag_on = {ch: ramp(T['tag_join'][ch][0], T['tag_join'][ch][0] + 14) * (second if ch == 'B' else 1.0) for ch in HERO}
    near_on = ramp(T['join'][0], T['join'][0] + 22)
    far_on = ramp(T['gather'][0], T['gather'][1])
    for ctl, values, objs in ((ctl_ripk3, ripk3_on, [r_obj]), (ctl_b, second, [objects['B']]),
                              (ctl_tag['A'], tag_on['A'], tag_objects['A'][:2]),
                              (ctl_tag['B'], tag_on['B'], tag_objects['B'][:2]),
                              (ctl_near, near_on, [o for c in 'CD' for o in (objects[c], *tag_objects[c][:2])]),
                              (ctl_far, far_on, far_objects)):
        bake(ctl, values, 0)
        visible_while(objs, values)
    visible_while([lip_obj], ramp(T['approach_mem'][0] - 20, T['approach_mem'][1]))

    # ------------------------------------------------------------------ world, lights, render settings
    world, _, _ = look.gradient_world(PREFIX + 'World', SB.BACKDROP_TOP, SB.BACKDROP_BOTTOM, SB.AMBIENT_RGB,
                                      SB.AMBIENT_STRENGTH)
    scene.world = world
    SC.sun(PREFIX + 'Key', SB.KEY_DIR, SB.KEY_STRENGTH, 28, col_rig, distance=2000)
    SC.sun(PREFIX + 'Rim', SB.RIM_DIR, SB.RIM_STRENGTH, 18, col_rig, distance=2000)
    SC.cycles_settings(scene, RES, FRAMES, FPS, samples=SAMPLES)
    look.bloom(scene, PREFIX + 'Bloom', **SB.BLOOM)
    scene.frame_set(1)
    SC.save_scene(scene, BLEND_PATH)

    # ------------------------------------------------------------------ labels
    def body_track(ch, mask):
        """Where the centre of the masked atoms is on each frame, in the conformation shown on that frame."""
        return np.array([np.array(q.to_matrix()) @ shape_at(ch, f, mask).mean(0) + loc
                         for f, (q, loc) in enumerate(poses[ch])])

    ca_only = name == 'CA'
    def domain(span):
        return (resi >= span[0]) & (resi <= span[1]) & ca_only

    psk_ca = {ch: body_track(ch, psk & ca_only) for ch in TETRAMER_CHAINS}
    linker_mid = (cterm_world['A'] + tag_local['A']['head']) / 2
    anchors = {
        'fourhb': body_track('A', domain(SB.FOURHB)), 'brace': body_track('A', domain(BRACE_LABEL)),
        'psk': psk_ca['A'], 'ripk3': np.repeat(ripk3_label[None], FRAMES, 0),
        'donor': chromophore_track['A'], 'acceptor': chromophore_track['B'],
        'fret': (chromophore_track['A'] + chromophore_track['B']) / 2,
        'anp': np.repeat(gamma_centre[None], FRAMES, 0),
        'interface': (psk_ca['A'] + psk_ca['B']) / 2,
        'linker': tag_point('A', St.transform(linker_mid[None], np.linalg.inv(docked['A']))[0]),
        'dimer_1': (psk_ca['A'] + psk_ca['B']) / 2, 'dimer_2': (psk_ca['C'] + psk_ca['D']) / 2,
        'core': np.mean([body_track(ch, domain(SB.FOURHB)) for ch in TETRAMER_CHAINS], axis=0),
        'bilayer': np.array([-150.0, 60.0, mem_z]),
        'lipid_cluster': body_track('A', np.isin(resi, SB.LIPID_CLUSTER) & ca_only),
    }
    for r, key in zip(SB.PHOSPHOSITES, ('s345', 's347', 't349')):
        anchors[key] = hydroxyl_track[r]
    anchors['chrom_d'], anchors['chrom_a'] = anchors['donor'], anchors['acceptor']
    spec = {k: v for k, v in SB.LABELS.items()}
    label_result = labels.label_pass(SCENE_NAME + '_Labels', PREFIX + 'L_', spec, path, anchors, RES, FRAMES,
                                     FPS, LABEL_BLEND)
    SC.show(scene)

    # ------------------------------------------------------------------ checks
    def clearance(a, b):
        return round(float(np.linalg.norm(np.asarray(a)[:, None] - np.asarray(b)[None], axis=2).min()), 2)
    dimer_contacts = {}
    human_iface = SB.DIMER_INTERFACE_HUMAN
    mouse_iface = [S.equivalent(mouse_to_human, r) for r in human_iface]
    for h, m in zip(human_iface, mouse_iface):
        if m is None:
            continue
        pa = extended['A'][(resi == m) & ca_only]
        pb = extended['B'][(resi == m) & ca_only]
        if len(pa) and len(pb):
            dimer_contacts[f'human {h} / mouse {m}'] = clearance(pa, extended['B'][psk])
    _ = pb

    dimer_sep = {f'{a}{b}': round(float(np.linalg.norm(cterm_world[a] - cterm_world[b])), 1)
                 for a, b in (('A', 'B'), ('C', 'D'))}
    op = St.assembly_operator(dim_lines, SB.DIMER_OPERATOR)
    dim_ca = St.select(dim, dim['name'] == 'CA')
    slz_sep = float(np.linalg.norm(dim_ca['xyz'][-1] - St.transform(dim_ca['xyz'], op)[-1]))

    hero_motion = protomer_motion['A']
    def measured_rmsf(a, b):
        thermal = np.stack([hero_motion['shapes'] @ hero_motion['q'][f] for f in range(a, b, 4)])
        return round(float(np.median(np.sqrt(((thermal - thermal.mean(0)) ** 2).sum(2).mean(0))[back])), 2)
    back = np.isin(name, ['N', 'CA', 'C', 'O'])

    def ca_gap(X, Y):
        return float(np.linalg.norm(X[:, None] - Y[None], axis=2).min())
    ca = {ch: extended[ch][ca_only] for ch in TETRAMER_CHAINS}
    first_dimer, second_dimer = np.vstack([ca['A'], ca['B']]), np.vstack([ca['C'], ca['D']])
    slide = [round(ca_gap(first_dimer, second_dimer + dimer_axis * d), 1) for d in (0, 3, 8, 15, 25, 40, 80, 160)]
    ripk3_ca = staged('A', ripk3['xyz'][ripk3['name'] == 'CA'])
    approach_gap = [round(ca_gap(ripk3_ca, shape_at('A', f, ca_only) @ np.array(q.to_matrix()).T + loc), 1)
                    for f, (q, loc) in enumerate(poses['A'])
                    if T['bind'][0] <= f + 1 <= T['release'][1] and (f + 1) % 14 == 0]

    def heading(v):
        return round(math.degrees(math.atan2(v[1], v[0])), 1)

    return {
        'blender': bpy.app.version_string, 'scene': scene.name, 'frames': FRAMES, 'fps': FPS,
        'structures': {
            SB.PDB_MLKL: {'method': St.method(mouse_lines), 'resolution_A': St.item(mouse_lines, '_refine.ls_d_res_high'),
                          'residues_modelled': int(np.unique(resi).size), 'atoms': n_body},
            SB.PDB_COMPLEX: {'method': St.method(cx_lines), 'resolution_A': St.item(cx_lines, '_refine.ls_d_res_high'),
                             'mlkl_chain_range': [int(mlkl_in_cx['resi'].min()), int(mlkl_in_cx['resi'].max())],
                             'fit_onto_4BTF_rmsd_A': round(rmsd_cx, 2), 'nucleotide': S.NUCLEOTIDE},
            SB.PDB_DIMER: {'method': St.method(dim_lines), 'resolution_A': St.item(dim_lines, '_refine.ls_d_res_high'),
                           'operator': SB.DIMER_OPERATOR, 'cterm_separation_A': round(slz_sep, 1)},
            SB.PDB_DONOR: {'resolution_A': St.item(don_lines, '_refine.ls_d_res_high'), 'chromophore': S.DONOR_CHROMOPHORE},
            SB.PDB_ACCEPTOR: {'resolution_A': St.item(acc_lines, '_refine.ls_d_res_high'), 'chromophore': S.ACCEPTOR_CHROMOPHORE},
            'supplied_tetramer': {'chains': TETRAMER_CHAINS, 'loops_modelled': human_report['A'],
                                  'chain_Rg_A': {ch: round(float(np.sqrt(((human[ch]['xyz'][human[ch]['name'] == 'CA']
                                                                          - human[ch]['xyz'][human[ch]['name'] == 'CA'].mean(0)) ** 2).sum(1).mean())), 1)
                                                 for ch in TETRAMER_CHAINS}}},
        'modelled_loops_4BTF': loop_report,
        'extension': extend_report,
        'interdomain_angle_deg': {
            'closed': round(S.interdomain_angle(closed, resi, SB.FOURHB, SB.PSEUDOKINASE), 1),
            'along_the_morph': [round(S.interdomain_angle(x, resi, SB.FOURHB, SB.PSEUDOKINASE), 1)
                                for x in chain_snaps['A'][::4]],
            'msm_path_not_used_as_coordinate': SB.ANGLE_PATH,
            'note': ('the morph extends the brace rather than turning one domain on the other, so this '
                     'measure is not monotonic along it: the bundle axis swings through its own reference '
                     'part-way. Reported for the two end states; the path is shown for honesty')},
        'dimer': {'cterm_separation_A': dimer_sep, '8SLZ_cterm_separation_A': round(slz_sep, 1),
                  'interface_residue_closest_approach_A': dimer_contacts,
                  'cross_dimer_cterm_A': {k: v for k, v in tag_report['cterm_separation_A'].items()
                                          if k not in ('AB', 'CD')}},
        'construct': tag_report,
        'phosphorylation': phosphate_report,
        'assembly': {'tetramers': SB.TETRAMERS,
                     'four_helix_bundle_contacts_A': {f'{a}{b}': clearance(
                         extended[a][(resi >= SB.FOURHB[0]) & (resi <= SB.FOURHB[1])],
                         extended[b][(resi >= SB.FOURHB[0]) & (resi <= SB.FOURHB[1])])
                         for a, b in (('A', 'B'), ('A', 'C'), ('A', 'D'), ('B', 'C'), ('B', 'D'), ('C', 'D'))},
                     'note': ('the supplied model is a closed assembly - all four bundles pack into one core - '
                              'so the oligomer beat gathers whole tetramers instead of chaining dimers (brief.md)')},
        'membrane': {'lipids': int(mem['count']), 'atoms': int(len(mem['element'])),
                     'plane_z_A': round(mem_z, 1), 'half_width_A': LIPID_BOUNDS,
                     'ions': ION_COUNT},
        'motion': {**hero_motion['report'], 'clock_ns_per_s': SB.CLOCK_NS, 'exposure_frames': SB.EXPOSURE,
                   'rmsf_by_state_A': SB.RMSF,
                   'rmsf_backbone_measured_A': {
                       'closed (alone + tagging)': measured_rmsf(0, B['tagging'][1]),
                       'extended (dimer)': measured_rmsf(T['approach'][0], B['dimer'][1]),
                       'oligomer (last two beats)': measured_rmsf(B['oligomer'][0], FRAMES)}},
        'staging': {'mlkl_to_ripk3_ca_gap_A': approach_gap, 'second_dimer_slide_ca_gap_A': slide,
                    'azimuth_that_puts_it_across_frame_deg': {
                        'mlkl <- ripk3': heading(off_ripk3), 'protomer A -> B': heading(cterm_world['B'] - cterm_world['A']),
                        'dimer 1 -> 2': heading(dimer_axis), 'entry A -> B': heading(entry_b[1] - released[1])}},
        'fret_staging': {
            'chromophore_separation_A': {'at_transfer': round(float(fret_separation[T['fret'][1] - 1]), 1),
                                         'range_over_the_beat': [round(float(fret_separation[B['dimer'][0] - 1:B['dimer'][1]].min()), 1),
                                                                 round(float(fret_separation[B['dimer'][0] - 1:B['dimer'][1]].max()), 1)]},
            'forster_R0_A': SB.FORSTER_R0,
            'dipole_arrow_length_A': DIPOLE_LENGTH, 'pulse_frames': DIPOLE_PULSE,
            'note': ('the arrows are transition dipoles and the arcs are their near-field coupling: a symbol, '
                     'slowed by ~1e14. No photon passes between the two barrels in FRET, and none is drawn. '
                     'No distance is shown on screen and none is compared with R0')},
        'camera': {'aims': sorted(points), 'aperture_ratio': SB.APERTURE_RATIO},
        'objects': len(scene.objects), 'blend': str(BLEND_PATH), 'labels': label_result,
    }


RESULT = build()
