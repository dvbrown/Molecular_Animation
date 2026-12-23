"""The MLKL-FRET project's own science: projects/mlkl-fret/mlkl.py.

These run without Blender. Tests that need a structure are skipped when the mmCIF is not in assets/pdb/
(`python pipeline.py pdb 4BTF 4M69 8SLZ`), so CI stays green on a bare checkout; the ones that need only
numpy always run.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'projects' / 'mlkl-fret')]

import mlkl as M  # noqa: E402
import storyboard as SB  # noqa: E402
from molanim import structure as St  # noqa: E402

PDB = ROOT / 'assets' / 'pdb'
TETRAMER = ROOT / 'projects' / 'mlkl-fret' / 'sources' / 'hFL_tet_minimized_Aarya_240323.pdb'
BREAKS_4BTF = [(79, 94), (118, 128), (171, 176), (351, 358)]


def have(*names):
    return all((PDB / f'{n}.cif').exists() for n in names)


needs_4btf = pytest.mark.skipif(not have('4BTF'), reason='4BTF not fetched')
needs_tetramer = pytest.mark.skipif(not TETRAMER.exists(), reason='supplied tetramer not present')


@pytest.fixture(scope='module')
def body():
    t, lines = St.read_mmcif(PDB / '4BTF.cif')
    t = St.first_conformer(St.select(t, t['model'] == t['model'].min()))
    t = St.select(t, (t['chain'] == 'A') & np.isin(t['resn'], list(M.AA3)))
    full, modelled, report = M.model_loops(t, BREAKS_4BTF)
    return full, modelled, report, lines


@pytest.fixture(scope='module')
def tetramer():
    return M.read_pdb(TETRAMER)


# --------------------------------------------------------------------------- pure geometry

def test_unit_and_axis_rotation():
    assert np.allclose(np.linalg.norm(M.unit([3.0, 4.0, 0.0])), 1.0)
    R = M.axis_rotation([0, 0, 1], np.pi / 2)
    assert np.allclose(R @ [1, 0, 0], [0, 1, 0], atol=1e-12)
    assert np.allclose(R.T @ R, np.eye(3), atol=1e-12)
    assert np.isclose(np.linalg.det(R), 1.0)


def test_rotation_between_maps_one_direction_onto_another():
    rng = np.random.default_rng(0)
    for _ in range(20):
        a, b = M.unit(rng.normal(size=3)), M.unit(rng.normal(size=3))
        assert np.allclose(M.rotation_between(a, b) @ a, b, atol=1e-12)


def test_rotation_between_handles_the_antiparallel_case():
    a = M.unit([0.2, -0.7, 0.4])
    assert np.allclose(M.rotation_between(a, -a) @ a, -a, atol=1e-12)


def test_rotation_vector_round_trips():
    rng = np.random.default_rng(1)
    for _ in range(50):
        axis, angle = M.unit(rng.normal(size=3)), rng.uniform(0.0, np.pi - 1e-3)
        v = M.rotation_vector(M.axis_rotation(axis, angle))
        assert np.isclose(np.linalg.norm(v), angle, atol=1e-9)
        assert np.allclose(M.unit(v), axis, atol=1e-7)


def test_rotation_vector_at_half_a_turn():
    axis = M.unit([1.0, -2.0, 0.5])
    v = M.rotation_vector(M.axis_rotation(axis, np.pi))
    assert np.isclose(abs(float(M.unit(v) @ axis)), 1.0, atol=1e-6)
    assert np.isclose(np.linalg.norm(v), np.pi, atol=1e-9)


def test_fit_recovers_a_known_transform():
    rng = np.random.default_rng(2)
    P = rng.normal(size=(40, 3)) * 10
    R, t = M.axis_rotation(M.unit([1.0, 2.0, -1.0]), 0.7), np.array([5.0, -3.0, 2.0])
    Q = P @ R.T + t
    T, rmsd = M.fit(P, Q)
    assert rmsd < 1e-9
    assert np.allclose(St.transform(P, T), Q, atol=1e-9)


# --------------------------------------------------------------------------- alignment

def test_align_matches_an_identical_sequence_end_to_end():
    pairs = M.align(list('ACDEFGHIK'), list('ACDEFGHIK'))
    assert pairs == [(k, k) for k in range(9)]


def test_align_skips_an_insertion():
    pairs = M.align(list('ACDEFG'), list('ACDXXEFG'))
    assert (0, 0) in pairs and (5, 7) in pairs
    assert all(b - a in (0, 2) for a, b in pairs)


def test_align_is_monotonic():
    rng = np.random.default_rng(4)
    letters = list('ACDEFGHIKLMNPQRSTVWY')
    a = list(rng.choice(letters, 80))
    b = a[:30] + list(rng.choice(letters, 7)) + a[35:]
    pairs = M.align(a, b)
    assert all(x < y for x, y in zip([p[0] for p in pairs], [p[0] for p in pairs][1:]))
    assert all(x < y for x, y in zip([p[1] for p in pairs], [p[1] for p in pairs][1:]))


def test_equivalent_reads_the_pair_list_the_right_way_round():
    assert M.equivalent([(10, 21), (11, 22)], 22) == 11
    assert M.equivalent([(10, 21)], 99) is None


# --------------------------------------------------------------------------- loop modelling

def test_arc_through_is_an_evenly_spaced_seed_that_bows_the_right_way():
    """`arc_through` only seeds a loop - `relax_loop` is what makes it fit - so what it must get right is
    even spacing and the side it bulges to."""
    a, b = np.array([0.0, 0.0, 0.0]), np.array([12.0, 0.0, 0.0])
    away = np.array([0.0, 1.0, 0.0])
    pts = M.arc_through(a, b, away, 8, M.CA_SPACING)
    assert len(pts) == 8
    steps = np.linalg.norm(np.diff(np.vstack([a, pts]), axis=0), axis=1)
    assert np.allclose(steps, steps[0], atol=1e-6)
    assert np.isclose(steps[0], M.CA_SPACING, rtol=0.02)
    assert float((pts @ away).max()) > 2.0, 'the loop must bulge away from the fold, not into it'


def test_chain_breaks_finds_the_missing_ranges():
    table = {'chain': np.full(6, 'A'), 'name': np.full(6, 'CA'),
             'resi': np.array([1, 2, 5, 6, 10, 11]), 'xyz': np.zeros((6, 3))}
    assert M.chain_breaks(table) == [(3, 4), (7, 9)]


@needs_4btf
def test_model_loops_closes_every_gap_without_stretching_the_chain(body):
    full, modelled, report, _ = body
    assert len(report) == len(BREAKS_4BTF)
    assert sum(r['modelled'] for r in report) == int(modelled.sum()) / 3  # CA, C and O per residue
    assert all(r['worst_ca_step_A'] < 0.05 for r in report), report
    ca = full['name'] == 'CA'
    order = np.argsort(full['resi'][ca])
    steps = np.linalg.norm(np.diff(full['xyz'][ca][order], axis=0), axis=1)
    assert steps.max() < 4.3, 'a gap this size would break the cartoon into separate segments'
    assert np.unique(full['resi']).size == 454


@needs_4btf
def test_modelled_loops_do_not_run_through_the_fold(body):
    _, _, report, _ = body
    assert all(r['closest_to_fold_A'] > 1.5 for r in report), report


# --------------------------------------------------------------------------- the morph

def test_relax_targets_puts_bonded_neighbours_back_at_the_bond_length():
    frames = {}
    for r in range(1, 21):
        p = np.array([r * 3.8, 0.0, 0.0])
        q = np.array([r * 3.8, 0.0, 0.0])
        if r >= 11:
            q = q + np.array([30.0, 0.0, 0.0])          # a hole opened between residue 10 and 11
        frames[r] = (np.eye(3), p, q)
    out, correction = M.relax_targets(frames)
    q = np.array([out[r][2] for r in sorted(out)])
    steps = np.linalg.norm(np.diff(q, axis=0), axis=1)
    assert steps.max() < 4.3, 'a step over 4.3 A would break the cartoon into separate segments'
    assert correction > 1.0


def test_close_chain_moves_whole_residues_only():
    resi = np.repeat(np.arange(1, 6), 3)
    name = np.tile(np.array(['N', 'CA', 'C']), 5)
    xyz = np.zeros((15, 3))
    xyz[:, 0] = resi * 3.8
    xyz[name == 'N', 1] = 1.0                            # an offset that must survive untouched
    xyz[resi >= 3, 0] += 9.0                             # pull the second half away
    out = M.close_chain(xyz, resi, name)
    for r in range(1, 6):
        inside_before = xyz[resi == r] - xyz[(resi == r) & (name == 'CA')]
        inside_after = out[resi == r] - out[(resi == r) & (name == 'CA')]
        assert np.allclose(inside_before, inside_after, atol=1e-9)
    ca = out[name == 'CA']
    assert np.linalg.norm(np.diff(ca, axis=0), axis=1).max() < 4.3


def test_fragment_morph_ends_where_the_frames_say_and_keeps_residues_rigid():
    rng = np.random.default_rng(5)
    resi = np.repeat(np.arange(1, 31), 4)
    name = np.tile(np.array(['N', 'CA', 'C', 'O']), 30)
    xyz = np.zeros((120, 3))
    xyz[:, 0] = resi * 3.8
    xyz += rng.normal(scale=0.4, size=xyz.shape)
    frames = {}
    for r in range(1, 31):
        p = xyz[(resi == r) & (name == 'CA')][0]
        R = M.axis_rotation([0, 0, 1], 0.02 * r)
        frames[r] = (R, p, p + np.array([0.0, 0.3 * r, 0.0]))
    snaps = M.fragment_morph(xyz, resi, frames, 8)
    assert len(snaps) == 9
    assert np.allclose(snaps[0], xyz, atol=1e-9)
    for r in range(1, 31):
        R, p, q = frames[r]
        assert np.allclose(snaps[-1][resi == r], (xyz[resi == r] - p) @ R.T + q, atol=1e-9)
    for snap in snaps:                                   # nothing inside a residue ever changes shape
        for r in (1, 15, 30):
            d0 = np.linalg.norm(xyz[resi == r][:, None] - xyz[resi == r][None], axis=2)
            d1 = np.linalg.norm(snap[resi == r][:, None] - snap[resi == r][None], axis=2)
            assert np.allclose(d0, d1, atol=1e-9)


def test_morph_bond_strain_sees_a_broken_chain():
    resi = np.repeat(np.arange(1, 11), 2)
    name = np.tile(np.array(['CA', 'C']), 10)
    xyz = np.zeros((20, 3))
    xyz[:, 0] = resi * 3.8
    torn = xyz.copy()
    torn[resi >= 6, 0] += 5.0
    assert M.morph_bond_strain([xyz], xyz, resi, name) < 1e-9
    assert np.isclose(M.morph_bond_strain([torn], xyz, resi, name), 5.0)


# --------------------------------------------------------------------------- the structures the film claims

@needs_4btf
def test_the_three_phosphosites_are_the_residues_the_brief_names(body):
    full, _, _, _ = body
    expect = {345: 'SER', 347: 'SER', 349: 'THR'}
    for r, resn in expect.items():
        assert str(full['resn'][full['resi'] == r][0]) == resn


@needs_4btf
def test_the_closed_body_is_compact_and_its_interdomain_angle_matches_the_brief(body):
    full, _, _, _ = body
    ca = full['name'] == 'CA'
    rg = float(np.sqrt(((full['xyz'][ca] - full['xyz'][ca].mean(0)) ** 2).sum(1).mean()))
    assert 24.0 < rg < 29.0
    angle = M.interdomain_angle(full['xyz'], full['resi'], (2, 125), (190, 464))
    assert 64.0 < angle < 69.0, angle


@needs_tetramer
def test_the_supplied_model_is_a_dimer_of_dimers(tetramer):
    sep = {}
    for a, b in (('A', 'B'), ('C', 'D'), ('A', 'C'), ('A', 'D'), ('B', 'C'), ('B', 'D')):
        pa = M.ca_map(tetramer, a)[469]
        pb = M.ca_map(tetramer, b)[469]
        sep[a + b] = float(np.linalg.norm(pa - pb))
    assert sep['AB'] == pytest.approx(41.0, abs=1.0)
    assert sep['CD'] == pytest.approx(41.0, abs=1.0)
    assert min(v for k, v in sep.items() if k not in ('AB', 'CD')) > 90.0


@needs_tetramer
def test_the_supplied_model_is_a_closed_assembly(tetramer):
    """The four bundles pack into one core, so no spare contact can chain another dimer on. This is why
    beat 5 gathers whole tetramers (brief.md, 2026-12-23)."""
    bundle = {ch: tetramer['xyz'][(tetramer['chain'] == ch) & (tetramer['resi'] <= 125)] for ch in 'ABCD'}
    gaps = [float(np.linalg.norm(bundle[a][:, None] - bundle[b][None], axis=2).min())
            for a, b in (('A', 'B'), ('A', 'C'), ('A', 'D'), ('B', 'C'), ('B', 'D'), ('C', 'D'))]
    assert max(gaps) < 5.0, gaps


@needs_tetramer
def test_the_supplied_model_extends_the_brace_rather_than_opening_the_angle(tetramer):
    """What ruled out the hinge as the beat-3 coordinate: the chains are nearly straight."""
    for ch in 'ABCD':
        one = M.calphas(tetramer, ch)
        rg = float(np.sqrt(((one['xyz'] - one['xyz'].mean(0)) ** 2).sum(1).mean()))
        assert rg > 60.0, (ch, rg)
        hb = one['xyz'][one['resi'] <= 125].mean(0)
        pk = one['xyz'][one['resi'] >= 190].mean(0)
        assert float(np.linalg.norm(hb - pk)) > 130.0


@pytest.mark.skipif(not have('8SLZ'), reason='8SLZ not fetched')
def test_the_back_to_back_dimer_needs_its_crystal_operator():
    t, lines = St.read_mmcif(PDB / '8SLZ.cif')
    t = St.first_conformer(St.select(t, t['model'] == t['model'].min()))
    assert np.unique(t['chain']).size == 1, 'the deposited asymmetric unit holds one chain'
    op = St.assembly_operator(lines, '2')
    ca = St.select(t, t['name'] == 'CA')
    partner = St.transform(ca['xyz'], op)
    sep = float(np.linalg.norm(ca['xyz'][-1] - partner[-1]))
    assert sep == pytest.approx(41.0, abs=1.5), sep
    for r in (223, 224, 258, 260, 264, 266, 315, 460):
        here = ca['xyz'][ca['resi'] == r]
        assert len(here)
        assert float(np.linalg.norm(here[0] - partner, axis=1).min()) < 12.0, r


@pytest.mark.skipif(not have('4M69'), reason='4M69 not fetched')
def test_the_complex_holds_the_nucleotide_and_only_mlkls_pseudokinase():
    t, _ = St.read_mmcif(PDB / '4M69.cif')
    t = St.first_conformer(St.select(t, t['model'] == t['model'].min()))
    mlkl = St.select(t, t['chain'] == 'B')
    assert int(mlkl['resi'].min()) >= 180 and int(mlkl['resi'].max()) <= 460
    anp = St.select(t, t['resn'] == M.NUCLEOTIDE)
    assert len(anp['name'])
    gamma = anp['xyz'][np.isin(anp['name'], M.GAMMA_PHOSPHATE)].mean(0)
    ser = mlkl['xyz'][np.isin(mlkl['resi'], [345, 347, 349]) & np.isin(mlkl['name'], ['OG', 'OG1'])]
    if len(ser):
        assert float(np.linalg.norm(ser - gamma, axis=1).min()) > 10.0, \
            'the film stages the transfer precisely because no hydroxyl is in reach here'


@needs_4btf
@needs_tetramer
def test_the_mouse_body_reaches_the_models_conformation_without_tearing(body, tetramer):
    full, _, _, _ = body
    one = St.select(tetramer, tetramer['chain'] == 'A')
    filled, _, _ = M.model_loops(one, M.chain_breaks(one, 'A'), 'A')
    al = M.align_residues(full, filled, None, 'A')
    assert al['identity'] > 0.55, al['identity']
    frames, report = M.residue_frames(full, filled, al['pairs'], 'A')
    assert report['carried_residues'] < 10
    frames, _ = M.relax_targets(frames)
    snaps = M.fragment_morph(full['xyz'], full['resi'], frames, 8, full['name'])
    assert M.morph_bond_strain(snaps, full['xyz'], full['resi'], full['name']) < 1.5
    ca = full['name'] == 'CA'
    start = float(np.sqrt(((snaps[0][ca] - snaps[0][ca].mean(0)) ** 2).sum(1).mean()))
    end = float(np.sqrt(((snaps[-1][ca] - snaps[-1][ca].mean(0)) ** 2).sum(1).mean()))
    assert start < 29.0 < 60.0 < end
    radii = [float(np.sqrt(((s[ca] - s[ca].mean(0)) ** 2).sum(1).mean())) for s in snaps]
    assert all(y >= x - 0.5 for x, y in zip(radii, radii[1:])), radii


# --------------------------------------------------------------------------- the construct

def test_helix_backbone_rises_at_the_rate_asked_for():
    ca, c, o = M.helix_backbone([0, 0, 0], [0, 0, 1], 15, rise=1.5, radius=2.3)
    assert len(ca) == len(c) == len(o) == 15
    assert np.allclose(np.diff(ca[:, 2]), 1.5, atol=1e-9)
    assert np.allclose(np.linalg.norm(ca[:, :2], axis=1), 2.3, atol=1e-9)
    assert np.linalg.norm(np.diff(ca, axis=0), axis=1).max() < 4.3


def test_local_frame_is_right_handed_and_rides_the_residue():
    resi = np.arange(1, 21)
    bow = 1.2 * np.sin(resi * 0.35)                      # a real backbone is never a straight line
    xyz = np.column_stack([resi * 3.8, bow, np.zeros(20)])
    origin, F = M.local_frame(xyz, resi, 10)
    assert np.allclose(origin, xyz[resi == 10][0])
    assert np.allclose(F @ F.T, np.eye(3), atol=1e-9)
    assert np.isclose(np.linalg.det(F), 1.0, atol=1e-9)
    # Turning the chain must turn the frame with it: that is the whole point - the barrel rides the
    # C-terminus, so a transform read in this frame has to be the same before and after.
    R = M.axis_rotation([0, 1, 0], 0.4)
    o2, F2 = M.local_frame(xyz @ R.T, resi, 10)
    assert np.allclose(o2, R @ origin, atol=1e-9)
    probe = np.array([1.3, -0.7, 2.1])
    assert np.allclose(F2.T @ probe, R @ (F.T @ probe), atol=1e-6)


def test_transfer_arc_bows_away_from_the_straight_line():
    a, b = np.array([0.0, 0.0, 0.0]), np.array([10.0, 0.0, 0.0])
    arc = M.transfer_arc(a, b, 11, bow=3.0)
    assert len(arc) == 11
    assert np.allclose(arc[0], a, atol=1e-6) and np.allclose(arc[-1], b, atol=1e-6)
    mid = arc[5]
    assert np.linalg.norm(mid - (a + b) / 2) > 1.0


def test_reach_offsets_only_move_the_loop_and_move_it_toward_the_target():
    resi = np.repeat(np.arange(330, 361), 2)
    name = np.tile(np.array(['CA', 'CB']), 31)
    xyz = np.column_stack([resi * 1.0, np.zeros(62), np.zeros(62)])
    target = np.array([345.0, -20.0, 0.0])
    off = M.reach_offsets(xyz, resi, (339, 352), target, 8.0)
    inside = (resi >= 339) & (resi <= 352)
    assert np.linalg.norm(off[inside], axis=1).max() > 1.0
    # Outside the loop the reach dies away rather than stopping dead, so the backbone is not kinked at the
    # ends of the span; far enough away nothing moves at all.
    assert np.linalg.norm(off[resi <= 332], axis=1).max() < 0.5
    assert (np.linalg.norm(off[resi == 336], axis=1).max()
            < np.linalg.norm(off[resi == 340], axis=1).max())
    before = np.linalg.norm(xyz[inside] - target, axis=1).mean()
    after = np.linalg.norm(xyz[inside] + off[inside] - target, axis=1).mean()
    assert after < before


def test_a_docked_loop_leaves_the_chain_whole():
    """A step at the ends of the span tore the ribbon and drew a straight bar across the protein (2026-12-23)."""
    resi = np.repeat(np.arange(320, 371), 2)
    name = np.tile(np.array(['CA', 'CB']), 51)
    xyz = np.column_stack([resi * 3.8, np.zeros(102), np.zeros(102)])
    moved = xyz + M.reach_offsets(xyz, resi, (339, 352), np.array([345 * 3.8, -40.0, 0.0]), 11.0)
    ca = M.close_chain(moved, resi, name)[name == 'CA']
    assert np.linalg.norm(np.diff(ca, axis=0), axis=1).max() < 4.3


def test_a_barrel_points_away_from_its_linker():
    rng = np.random.default_rng(6)
    n = 60
    xyz = rng.normal(size=(n, 3)) * [4.0, 4.0, 14.0]
    xyz[0] = [0.0, 0.0, 30.0]
    barrel = {'chain': np.full(n, 'A'), 'name': np.full(n, 'CA'), 'resi': np.arange(n), 'xyz': xyz}
    head, up = np.array([5.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0])
    T = M.barrel_placement(barrel, np.arange(n) == 5, head, up, np.array([50.0, 0.0, 0.0]))
    placed = St.transform(xyz, T)
    assert np.allclose(placed[0], head, atol=1e-6)
    assert placed.mean(0)[2] > 10.0


# --------------------------------------------------------------------------- the storyboard's promises (brief.md)

def seconds(beat):
    a, b = SB.BEATS[beat]
    return (b - a + 1) / SB.FPS


def test_beats_tile_a_film_of_at_most_35_seconds():
    spans = list(SB.BEATS.values())
    assert spans[0][0] == 1 and spans[-1][1] == SB.FRAMES
    assert all(b + 1 == c for (_, b), (c, _) in zip(spans, spans[1:]))
    assert SB.FRAMES / SB.FPS <= 35.0


def test_the_fret_beat_keeps_its_length_and_what_follows_is_shorter():
    assert seconds('dimer') == 7.5
    assert seconds('oligomer') < 6.0 and seconds('membrane') < 4.0          # as they were before 2026-12-23


def test_the_tetramer_is_coloured_as_two_identical_dimers():
    a, b, c, d = SB.MLKL_PROTOMER_RGB
    assert a == c and b == d and a != b


def test_the_first_beat_shows_no_tag_and_names_only_the_three_domains():
    first = [p for p in SB.LABELS['pointers'] if p[0] <= SB.BEATS['alone'][1]]
    assert {p[2] for p in first} == {'fourhb', 'brace', 'psk'}
    assert min(a for a, _ in SB.T['tag_join'].values()) > SB.BEATS['alone'][1]


# --------------------------------------------------------------------------- the FRET symbol

def test_orientation_factor_knows_the_textbook_geometries():
    assert M.orientation_factor([0, 0, 1], [0, 0, 1], [0, 0, 1]) == pytest.approx(4.0)   # head to tail
    assert M.orientation_factor([1, 0, 0], [1, 0, 0], [0, 0, 1]) == pytest.approx(1.0)   # parallel, side by side
    assert M.orientation_factor([1, 0, 0], [0, 1, 0], [0, 0, 1]) == pytest.approx(0.0)   # perpendicular
    assert M.orientation_factor([1, 0, 0], [-1, 0, 0], [0, 0, 1]) == pytest.approx(1.0)  # a dipole has no sign


@pytest.mark.skipif(not have('5LTR', '7ZCT'), reason='fluorophores not fetched')
def test_the_transition_dipole_follows_the_conjugated_ring_not_the_whole_residue():
    """What the whole-residue axis got wrong: NRQ's saturated tail swings it off the chromophore (2026-12-23)."""
    for pdb, resn in (('5LTR', M.DONOR_CHROMOPHORE), ('7ZCT', M.ACCEPTOR_CHROMOPHORE)):
        t, _ = St.read_mmcif(PDB / f'{pdb}.cif')
        t = St.first_conformer(St.select(t, (t['model'] == t['model'].min()) & (t['chain'] == 'A')))
        mask = t['resn'] == resn
        axis = M.transition_dipole(t, mask)
        ring = mask & np.isin(t['name'], M.CONJUGATED)
        ends = t['xyz'][mask & np.isin(t['name'], ['OH'])], t['xyz'][mask & np.isin(t['name'], ['C1', 'N2', 'C2'])]
        assert len(ends[0]), pdb
        along = M.unit(ends[0][0] - ends[1].mean(0))
        assert abs(float(axis @ along)) > 0.9, (pdb, axis, along)
        assert float(np.linalg.norm(np.ptp(t['xyz'][ring], axis=0))) > 6.0
        rotated = M.axis_rotation([0.2, -0.5, 0.84], 0.9)
        turned = M.transition_dipole({**t, 'xyz': t['xyz'] @ rotated.T}, mask)
        assert abs(float(turned @ (rotated @ axis))) == pytest.approx(1.0, abs=1e-6)


def test_the_dipole_arrow_keeps_its_proportions_at_any_size():
    """The radii are fractions of the length. Taken as absolute they made a 36 A arrow 0.085 A thick: a
    hairline that vanished in the render (2026-12-23)."""
    thin, thick = M.arrow_mesh(10.0), M.arrow_mesh(40.0)
    assert np.ptp(thick[0][:, 0]) == pytest.approx(4 * np.ptp(thin[0][:, 0]))
    assert np.ptp(M.arrow_mesh(30.0, shaft=0.1)[0][:, 0]) > 5.0


def test_the_dipole_arrow_is_closed_symmetric_and_points_both_ways():
    verts, faces = M.arrow_mesh(30.0)
    assert np.isclose(verts[:, 2].max(), 15.0) and np.isclose(verts[:, 2].min(), -15.0)
    assert np.allclose(verts.mean(0), 0.0, atol=1e-9)
    edges = {}
    for face in faces:
        for a, b in zip(face, face[1:] + face[:1]):
            edges[(min(a, b), max(a, b))] = edges.get((min(a, b), max(a, b)), 0) + 1
    assert set(edges.values()) == {2}, 'an open mesh would show its hollow inside'


def test_the_coupling_loops_enclose_both_chromophores_and_never_run_between_them():
    """A line from one chromophore to the other would read as something crossing the gap. In FRET nothing
    does: no photon is emitted or absorbed (Dan, 2026-12-23)."""
    loops = M.field_loops()
    for loop in loops:
        assert np.allclose(loop[0], loop[-1], atol=1e-9), 'a loop has to close'
        z = loop[:, 2]
        assert z.min() < -0.05 and z.max() > 1.05, 'the loop must go round both, not stop at them'
        across = np.linalg.norm(loop[:, :2], axis=1)
        assert across.max() > 0.1
        near_ends = across[(z > -0.02) & (z < 1.02)]
        assert len(near_ends) == 0 or near_ends.min() > 1e-9
    assert len({round(float(np.linalg.norm(x[:, :2], axis=1).max()), 3) for x in loops}) > 1


def test_a_tube_has_no_seam_and_keeps_its_radius():
    points = np.column_stack([np.sin(np.linspace(0, 2, 24)), np.zeros(24), np.linspace(0, 10, 24)])
    verts, faces = M.tube_mesh(points, 0.5, sides=8)
    assert len(verts) == 24 * 8 and len(faces) == 23 * 8
    for k, p in enumerate(points):
        ring = verts[k * 8:(k + 1) * 8]
        assert np.allclose(np.linalg.norm(ring - p, axis=1), 0.5, atol=1e-9)
