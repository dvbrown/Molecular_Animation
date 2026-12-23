"""MLKL science for the hetero-FRET film (projects/mlkl-fret/). Pure numpy on molanim; tested in
tests/test_mlkl_fret.py.

What lives here, and why each piece is needed:

- `read_pdb`          the supplied human tetramer is a plain PDB, not mmCIF.
- `align` / `align_residues`
                      the film's body is **mouse** (4BTF) and the assemblies are **human** (8SLZ, the supplied
                      tetramer). Mouse and human MLKL are numbered differently (mouse S345/S347/T349 are human
                      T357/S358's neighbourhood), so every cross-species placement goes through a
                      Needleman-Wunsch alignment of the two Calpha sequences and a Kabsch fit on the aligned
                      pairs. The RMSD of each fit is reported.
- `model_loops`       4BTF has four chain breaks (79-94, 118-128, 171-176, 351-358). They are filled with
                      modelled backbone so the chain reads as one molecule: a circular arc of the right contour
                      length, relaxed to keep 3.8 A between Calphas and to stay clear of the fold. Backbone
                      only, glycine placeholders, no side chains. **Illustrative** - the loops are not
                      observed, and `record.md` lists every filled segment with its worst spacing and its
                      closest approach.
- `interdomain_angle` / `hinge` / `rotate_hinge`
                      the beat-3 opening. The angle is the principal-axis angle between the four-helix bundle
                      and the pseudokinase domain (4BTF measures 66.7 deg by this definition, against the
                      mouse MSM path's 65.2 deg - different vector definitions, so the film applies the path's
                      *increments* to its own measured start). The opening itself is a rigid rotation of the
                      bundle about a hinge in the brace, weighted smoothly across the brace, so covalent
                      geometry is kept to within a reported deviation. **Illustrative.**
- `helix_backbone`    the (EAAAK)3 linker, drawn as the rigid alpha-helix it is designed to be.
- `barrel_placement`  where a fluorescent barrel sits on the end of that linker. **A staging choice**: no
                      structure fixes the orientation of a fluorophore on a flexible-ended fusion, and the film
                      draws the favourable one. No distance is measured on screen.

Units: A, radians unless a name says deg.
"""
import math

import numpy as np

from molanim import structure as St

# ----------------------------------------------------------------------------- structures and residues

MOUSE_PDB, COMPLEX_PDB, DIMER_PDB = '4BTF', '4M69', '8SLZ'
DONOR_PDB, ACCEPTOR_PDB = '5LTR', '7ZCT'
DONOR_CHROMOPHORE, ACCEPTOR_CHROMOPHORE = 'CR2', 'NRQ'
NUCLEOTIDE = 'ANP'                       # AMP-PNP in 4M69's RIPK3: the beat-2 phosphate donor
GAMMA_PHOSPHATE = ['PG', 'O1G', 'O2G', 'O3G']
AA3 = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO',
       'SER', 'THR', 'TRP', 'TYR', 'VAL', 'MSE', 'SEP', 'TPO', 'PTR'}
ONE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
       'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'MSE': 'M', 'PHE': 'F', 'PRO': 'P',
       'SER': 'S', 'SEP': 'S', 'THR': 'T', 'TPO': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V', 'PTR': 'Y'}
CA_SPACING = 3.8                         # A between consecutive Calphas


def unit(v):
    v = np.asarray(v, float)
    return v / max(float(np.linalg.norm(v)), 1e-12)


def axis_rotation(axis, angle):
    """Rotation matrix about `axis` (any length) by `angle` rad (Rodrigues)."""
    k = unit(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(angle) * K + (1 - math.cos(angle)) * K @ K


def rotation_between(a, b):
    """Rotation taking unit(a) to unit(b) (shortest arc; handles parallel and antiparallel)."""
    a, b = unit(a), unit(b)
    c = float(np.clip(a @ b, -1, 1))
    axis = np.cross(a, b)
    if np.linalg.norm(axis) < 1e-9:
        if c > 0:
            return np.eye(3)
        perp = np.cross(a, [1.0, 0.0, 0.0])
        if np.linalg.norm(perp) < 1e-9:
            perp = np.cross(a, [0.0, 1.0, 0.0])
        return axis_rotation(perp, math.pi)
    return axis_rotation(axis, math.acos(c))


def fit(P, Q):
    """Kabsch: the 4x4 that takes points P onto points Q, and the RMSD it leaves."""
    P, Q = np.asarray(P, float), np.asarray(Q, float)
    R, t = St.kabsch(P, Q)
    M = np.eye(4)
    M[:3, :3], M[:3, 3] = R, t
    rmsd = float(np.sqrt(((St.transform(P, M) - Q) ** 2).sum(1).mean()))
    return M, rmsd


def read_pdb(path, hydrogens=False):
    """A PDB file as a molanim atom table (the supplied tetramer is a plain PDB; molanim reads mmCIF)."""
    cols = {k: [] for k in ('chain', 'resi', 'resn', 'name', 'alt', 'element', 'occupancy', 'model')}
    xyz = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(('ATOM  ', 'HETATM')):
                continue
            element = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
            if not hydrogens and element in ('H', 'D'):
                continue
            cols['chain'].append(line[21])
            cols['resi'].append(int(line[22:26]))
            cols['resn'].append(line[17:20].strip())
            cols['name'].append(line[12:16].strip())
            cols['alt'].append(line[16].strip() or '.')
            cols['element'].append(element)
            cols['occupancy'].append(float(line[54:60] or 1.0))
            cols['model'].append(1)
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    table = {k: np.array(v) for k, v in cols.items()}
    table['resi'] = table['resi'].astype(int)
    table['model'] = table['model'].astype(int)
    table['occupancy'] = table['occupancy'].astype(float)
    table['xyz'] = np.asarray(xyz, float).reshape(-1, 3)
    return table


def calphas(table, chain=None):
    """The Calpha rows of one chain, in file order."""
    mask = table['name'] == 'CA'
    if chain is not None:
        mask = mask & (table['chain'] == chain)
    return St.select(table, mask)


def ca_map(table, chain=None):
    """{residue number: Calpha position} for one chain."""
    c = calphas(table, chain)
    return dict(zip(c['resi'].tolist(), c['xyz']))


def sequence(table, chain=None):
    """(residue numbers, one-letter sequence) of a chain's Calphas; unknown residues become 'X'."""
    c = calphas(table, chain)
    return c['resi'], ''.join(ONE.get(str(r), 'X') for r in c['resn'])


# ----------------------------------------------------------------------------- cross-species alignment

def align(a, b, match=2.0, mismatch=-1.0, gap=-2.0):
    """Needleman-Wunsch global alignment of two one-letter sequences, identity scoring, linear gap penalty.

    Returns the aligned index pairs [(i, j), ...] into a and b. Mouse and human MLKL are about two thirds
    identical, which identity scoring aligns without ambiguity; the fits built on it report their RMSD, which
    is the check that the alignment is right."""
    n, m = len(a), len(b)
    S = np.zeros((n + 1, m + 1))
    S[:, 0] = gap * np.arange(n + 1)
    S[0, :] = gap * np.arange(m + 1)
    A = np.array(list(a))[:, None] == np.array(list(b))[None, :] if n and m else np.zeros((n, m), bool)
    score = np.where(A, match, mismatch)
    for i in range(1, n + 1):
        row = S[i - 1]
        best = row[:-1] + score[i - 1]
        S[i, 1:] = best                                  # provisional: diagonal only
        S[i, 0] = gap * i
        for j in range(1, m + 1):                        # left gaps depend on the cell to their left
            S[i, j] = max(S[i, j], S[i, j - 1] + gap, S[i - 1, j] + gap)
    pairs, i, j = [], n, m
    while i > 0 and j > 0:
        if abs(S[i, j] - (S[i - 1, j - 1] + score[i - 1, j - 1])) < 1e-9:
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif abs(S[i, j] - (S[i - 1, j] + gap)) < 1e-9:
            i -= 1
        else:
            j -= 1
    return pairs[::-1]


def align_residues(a_table, b_table, a_chain=None, b_chain=None, keep=None):
    """Align two chains by sequence and fit the first onto the second on the aligned Calphas.

    `keep(resi_a)` restricts the fit to part of the molecule (e.g. the pseudokinase domain). Returns
    {'pairs': [(resi_a, resi_b)], 'matrix': 4x4, 'rmsd_A': float, 'identity': float, 'fitted': n}."""
    ra, sa = sequence(a_table, a_chain)
    rb, sb = sequence(b_table, b_chain)
    xa, xb = calphas(a_table, a_chain)['xyz'], calphas(b_table, b_chain)['xyz']
    idx = align(sa, sb)
    same = sum(1 for i, j in idx if sa[i] == sb[j])
    use = [(i, j) for i, j in idx if keep is None or keep(int(ra[i]))]
    M, rmsd = fit(xa[[i for i, _ in use]], xb[[j for _, j in use]])
    return {'pairs': [(int(ra[i]), int(rb[j])) for i, j in idx], 'matrix': M, 'rmsd_A': round(rmsd, 2),
            'identity': round(same / max(len(idx), 1), 3), 'fitted': len(use)}


def equivalent(pairs, resi_b):
    """The residue of the first chain aligned to residue `resi_b` of the second (None if there is none)."""
    for a, b in pairs:
        if b == resi_b:
            return a
    return None


# ----------------------------------------------------------------------------- the interdomain angle

def principal_axis(xyz, reference=None):
    """Unit long axis of a set of points (largest principal component). A principal axis has no sign of its
    own, so it is signed toward the set's farthest point, or - with `reference` - to agree with that vector.
    Carrying a reference is what makes the interdomain angle continuous as the molecule opens."""
    P = np.asarray(xyz, float)
    P = P - P.mean(0)
    _, v = np.linalg.eigh(P.T @ P)
    a = v[:, -1]
    if reference is not None:
        return a * (1.0 if float(a @ np.asarray(reference, float)) >= 0 else -1.0)
    return a * np.sign((P @ a)[np.argmax(np.abs(P @ a))])


def domain_axes(xyz, resi, bundle, kinase, refs=None):
    """The two domain axes, signed consistently. Without `refs` the signs are chosen so that the angle between
    them is acute, which is the convention that gives 4BTF 66.7 deg (brief.md); pass the pair back in as
    `refs` for every later state, so the angle keeps rising as the molecule opens instead of folding at 90."""
    xyz, resi = np.asarray(xyz, float), np.asarray(resi)
    ra, rb = (None, None) if refs is None else refs
    a = principal_axis(xyz[(resi >= bundle[0]) & (resi <= bundle[1])], ra)
    b = principal_axis(xyz[(resi >= kinase[0]) & (resi <= kinase[1])], rb)
    if refs is None and float(a @ b) < 0:
        a = -a
    return a, b


def interdomain_angle(xyz, resi, bundle, kinase, refs=None):
    """Angle (deg) between the four-helix bundle's long axis and the pseudokinase domain's.

    This is the definition that gives 4BTF 66.7 deg, which is the number brief.md quotes against the mouse
    Markov-state path's 65.2 deg. The two use different vectors, so it is a sanity check, not the same
    quantity: the film applies the path's *increments* to this measured start."""
    a, b = domain_axes(xyz, resi, bundle, kinase, refs)
    return math.degrees(math.acos(float(np.clip(a @ b, -1, 1))))


def hinge_weights(resi, first, last):
    """1 on the four-helix bundle, 0 on the pseudokinase domain, smoothstepped across the brace between
    residues `first` and `last`: the brace is what bends, so no residue is torn from its neighbour."""
    u = np.clip((np.asarray(resi, float) - first) / max(last - first, 1e-9), 0.0, 1.0)
    return 1.0 - u * u * (3 - 2 * u)


def hinge(xyz, resi, bundle, kinase, brace_span):
    """The hinge the bundle swings about: (pivot, axis, per-atom weight, reference axes).

    The pivot is the centroid of the Calphas at the bundle end of the brace; the axis is perpendicular to both
    domain axes, signed so that a positive rotation *opens* the molecule. The reference axes go back into
    `interdomain_angle` for every opened state."""
    xyz, resi = np.asarray(xyz, float), np.asarray(resi)
    pivot = xyz[(resi >= brace_span[0] - 6) & (resi <= brace_span[0] + 6)].mean(0)
    refs = domain_axes(xyz, resi, bundle, kinase)
    axis = unit(np.cross(*refs))
    w = hinge_weights(resi, brace_span[0], brace_span[1])
    before = interdomain_angle(xyz, resi, bundle, kinase, refs)
    after = interdomain_angle(rotate_hinge(xyz, pivot, axis, w, math.radians(5.0)), resi, bundle, kinase, refs)
    if after < before:
        axis = -axis
    return pivot, axis, w, refs


def rotate_hinge(xyz, pivot, axis, weight, angle):
    """Positions with each atom turned about the hinge by `angle` x its own weight. Weight 1 is a rigid turn of
    the bundle, weight 0 leaves the pseudokinase domain where it is, and the brace takes up the difference."""
    xyz = np.asarray(xyz, float)
    w = np.asarray(weight, float)
    out = xyz.copy()
    for value in np.unique(np.round(w, 4)):
        sel = np.round(w, 4) == value
        if value == 0.0:
            continue
        R = axis_rotation(axis, angle * float(value))
        out[sel] = (xyz[sel] - pivot) @ R.T + pivot
    return out


def open_angle(xyz, resi, pivot, axis, weight, bundle, kinase, target_deg, refs=None, limit_deg=75.0):
    """The hinge rotation (rad) whose interdomain angle is `target_deg`, by bisection on the measured angle.

    `limit_deg` stays well inside the range where the reference-signed axes are continuous (a rotation past 90
    deg flips the bundle's principal axis, and the measured angle would fold back); a film that needed more
    would have to carry the reference forward in steps."""
    def measured(angle):
        return interdomain_angle(rotate_hinge(xyz, pivot, axis, weight, angle), resi, bundle, kinase, refs)
    lo, hi = 0.0, math.radians(limit_deg)
    if measured(hi) < target_deg:
        raise ValueError(f'interdomain angle {target_deg:.1f} deg is beyond the hinge limit of {limit_deg} deg')
    for _ in range(50):
        mid = (lo + hi) / 2
        if measured(mid) < target_deg:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def hinge_strain(xyz, resi, name, pivot, axis, weight, angle):
    """Worst change (A) in a consecutive Calpha-Calpha distance caused by the weighted hinge rotation: the
    number that says whether the brace was bent or torn."""
    ca = np.asarray(name) == 'CA'
    X, Y = np.asarray(xyz, float)[ca], rotate_hinge(xyz, pivot, axis, weight, angle)[ca]
    order = np.argsort(np.asarray(resi)[ca])
    d0 = np.linalg.norm(np.diff(X[order], axis=0), axis=1)
    d1 = np.linalg.norm(np.diff(Y[order], axis=0), axis=1)
    near = d0 < 2 * CA_SPACING                                  # only bonded neighbours
    return float(np.abs(d1 - d0)[near].max())


# ----------------------------------------------------------------------------- modelled loops

def arc_through(a, b, away, n, spacing=CA_SPACING):
    """`n` points between anchors a and b on a circular arc of contour length spacing x (n + 1), bulging in the
    direction `away`. The arc's central angle is solved from its chord, so loops longer than a half-circle
    curl round instead of ballooning."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    chord = float(np.linalg.norm(b - a))
    want = spacing * (n + 1)
    if want <= chord * 1.001:                                   # the anchors are already far enough apart
        return a + (b - a) * (np.arange(1, n + 1) / (n + 1))[:, None]
    lo, hi = 1e-4, 2 * math.pi - 1e-4                           # theta with R theta = want, 2 R sin(theta/2) = chord
    for _ in range(80):
        mid = (lo + hi) / 2
        if chord * mid / (2 * math.sin(mid / 2)) < want:
            lo = mid
        else:
            hi = mid
    theta = (lo + hi) / 2
    radius = want / theta
    e1 = unit(b - a)
    e2 = np.asarray(away, float) - e1 * (np.asarray(away, float) @ e1)
    e2 = unit(e2) if np.linalg.norm(e2) > 1e-6 else unit(np.cross(e1, [0.31, 0.57, 0.76]))
    centre = (a + b) / 2 - e2 * math.sqrt(max(radius ** 2 - (chord / 2) ** 2, 0.0)) * (1 if theta < math.pi else -1)
    start = a - centre
    axis = unit(np.cross(start, b - centre)) * (1 if theta < math.pi else -1)
    if theta > math.pi:
        axis = -axis
    return np.array([centre + axis_rotation(axis, theta * (k / (n + 1))) @ start for k in range(1, n + 1)])


def _space(P, a, b, spacing, passes):
    """Project the chain a - P - b onto consecutive distances of exactly `spacing`, anchors fixed."""
    for _ in range(passes):
        chain = np.vstack([a, P, b])
        d = np.diff(chain, axis=0)
        length = np.linalg.norm(d, axis=1)[:, None]
        corr = d * (1 - spacing / np.maximum(length, 1e-9))
        move = np.zeros_like(chain)
        move[:-1] += corr * 0.5
        move[1:] -= corr * 0.5
        P = P + move[1:-1]
    return P


def relax_loop(points, a, b, obstacles, clearance=4.2, spacing=CA_SPACING, iterations=400, settle=300):
    """Push a modelled loop out of the fold and hold its Calpha spacing: repulsion from `obstacles` and a
    smoothing pass, each followed by projection back onto `spacing` (anchors fixed), then a longer run of the
    projection alone so the chain ends up evenly spaced whatever the repulsion did to it."""
    P = np.array(points, float)
    a, b = np.asarray(a, float), np.asarray(b, float)
    obstacles = np.asarray(obstacles, float)
    near = obstacles[np.linalg.norm(obstacles - (a + b) / 2, axis=1) < 90]
    for _ in range(iterations):
        if len(near):
            v = P[:, None] - near[None]
            dist = np.linalg.norm(v, axis=2)
            over = np.clip(clearance - dist, 0, None)
            if over.any():
                P = P + (v / np.maximum(dist, 1e-9)[..., None] * over[..., None]).sum(1) * 0.3
        if len(P) > 2:
            P[1:-1] = 0.86 * P[1:-1] + 0.07 * (P[:-2] + P[2:])   # keep it smooth
        P = _space(P, a, b, spacing, 6)
    return _space(P, a, b, spacing, settle)


def chain_breaks(table, chain=None):
    """Missing residue ranges [(first, last), ...] of a chain, from the gaps in its Calpha numbering."""
    present = sorted(ca_map(table, chain))
    out = []
    for a, b in zip(present, present[1:]):
        if b > a + 1:
            out.append((a + 1, b - 1))
    return out


def model_loops(table, breaks, chain=None, clearance=4.2):
    """4BTF's chain breaks filled with modelled backbone, so the molecule reads as one chain.

    Each gap gets one glycine per missing residue: a Calpha on a relaxed arc (`arc_through`, `relax_loop`),
    plus a C and an O so the cartoon builder can trace it. Backbone only - no side chains are invented.
    Returns (table with the modelled atoms appended, `modelled` atom mask, report)."""
    pos = ca_map(table, chain)
    present = sorted(pos)
    centre = np.asarray(table['xyz'], float).mean(0)
    obstacles = np.asarray(table['xyz'], float)
    added = {k: [] for k in ('chain', 'resi', 'resn', 'name', 'alt', 'element', 'occupancy', 'model')}
    xyz, report = [], []
    chain_id = chain if chain is not None else str(table['chain'][0])
    for lo, hi in breaks:
        missing = [r for r in range(lo, hi + 1) if r not in pos]
        if not missing:
            continue
        a_res, b_res = missing[0] - 1, missing[-1] + 1
        if a_res not in pos or b_res not in pos:
            continue
        a, b = pos[a_res], pos[b_res]
        away = unit((a + b) / 2 - centre)
        P = relax_loop(arc_through(a, b, away, len(missing)), a, b, obstacles, clearance)
        full = np.vstack([a, P, b])
        tangent = np.gradient(full, axis=0)
        for k, r in enumerate(missing, start=1):
            t = unit(tangent[k])
            perp = unit(np.cross(t, away)) if abs(float(t @ away)) < 0.98 else unit(np.cross(t, [0.3, 0.5, 0.8]))
            for name, element, p in (('CA', 'C', full[k]), ('C', 'C', full[k] + t * 1.52),
                                     ('O', 'O', full[k] + t * 1.52 + perp * 1.23)):
                added['chain'].append(chain_id)
                added['resi'].append(r)
                added['resn'].append('GLY')
                added['name'].append(name)
                added['alt'].append('.')
                added['element'].append(element)
                added['occupancy'].append(0.0)
                added['model'].append(int(table['model'][0]))
                xyz.append(p)
        steps = np.linalg.norm(np.diff(full, axis=0), axis=1)
        gaps = np.linalg.norm(P[:, None] - obstacles[None], axis=2).min()
        report.append({'residues': [missing[0], missing[-1]], 'modelled': len(missing),
                       'chord_A': round(float(np.linalg.norm(b - a)), 1),
                       'contour_A': round(float(steps.sum()), 1),
                       'worst_ca_step_A': round(float(np.abs(steps - CA_SPACING).max()), 2),
                       'closest_to_fold_A': round(float(gaps), 2)})
    if not xyz:
        return table, np.zeros(len(table['name']), bool), report
    out = {k: np.concatenate([table[k], np.array(added[k], dtype=table[k].dtype)]) for k in added}
    out['xyz'] = np.vstack([table['xyz'], np.array(xyz, float)])
    modelled = np.concatenate([np.zeros(len(table['name']), bool), np.ones(len(xyz), bool)])
    order = np.lexsort((np.array([{'CA': 0, 'C': 1, 'O': 2}.get(str(n), 3) for n in out['name']]), out['resi']))
    out = {k: v[order] for k, v in out.items()}
    return out, modelled[order], report


# ----------------------------------------------------------------------------- the construct

def rotation_vector(R):
    """Axis-angle vector of a rotation matrix (axis x angle, rad)."""
    c = float(np.clip((np.trace(R) - 1) / 2, -1, 1))
    angle = math.acos(c)
    if angle < 1e-9:
        return np.zeros(3)
    if math.pi - angle < 1e-6:                                  # 180 deg: the axis is the +1 eigenvector
        w, v = np.linalg.eigh((R + np.eye(3)) / 2)
        return unit(v[:, -1]) * angle
    axis = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) / (2 * math.sin(angle))
    return axis * angle


def residue_frames(table, target, pairs, target_chain=None, window=4):
    """A rigid transform per residue taking the film's body onto another chain's conformation.

    `pairs` are the aligned (this residue, that residue) numbers from `align_residues`. Each residue gets the
    Kabsch transform of the aligned Calphas in a +-`window` window about it, so the local fold is carried
    rigidly and only the relation between residues changes - which is what a conformational change is.
    Residues with no alignment (the modelled loops, the termini) take their nearest aligned neighbour's
    rotation, with their own Calpha as the pivot, so the chain stays continuous.

    Returns {resi: (rotation 3x3, pivot, target pivot)} and a report."""
    here, there = ca_map(table), ca_map(target, target_chain)
    aligned = [(a, b) for a, b in pairs if a in here and b in there]
    numbers = sorted(here)
    index = {a: k for k, (a, _) in enumerate(aligned)}
    frames, residual = {}, []
    for k, (a, b) in enumerate(aligned):
        lo, hi = max(0, k - window), min(len(aligned), k + window + 1)
        P = np.array([here[x] for x, _ in aligned[lo:hi]])
        Q = np.array([there[y] for _, y in aligned[lo:hi]])
        R, _ = St.kabsch(P, Q)
        frames[a] = (R, here[a], there[b])
        residual.append(float(np.linalg.norm(R @ (here[a] - P.mean(0)) + Q.mean(0) - there[b])))
    have = sorted(frames)
    for r in numbers:
        if r in frames:
            continue
        near = min(have, key=lambda x: abs(x - r))
        R, p, q = frames[near]
        frames[r] = (R, here[r], R @ (here[r] - p) + q)
    report = {'aligned_residues': len(aligned), 'carried_residues': len(numbers) - len(aligned),
              'window': window, 'worst_window_residual_A': round(max(residual) if residual else 0.0, 2),
              'index_unused': len(index) == len(aligned)}
    return frames, report


def relax_targets(frames, spacing=CA_SPACING, pull=0.02, iterations=600):
    """Pull a morph target's consecutive Calphas back to within `spacing` of each other.

    A cross-species alignment has insertions and deletions, and the model being matched has gaps of its own,
    so taking each residue straight to its aligned partner can leave neighbours too far apart, or too close,
    to be bonded. This puts every bonded pair back at `spacing` while holding each residue near the position
    the alignment gave it. Returns new frames and the worst correction applied."""
    order = sorted(frames)
    q = np.array([frames[r][2] for r in order])
    q0 = q.copy()
    gap = np.array([b - a for a, b in zip(order, order[1:])])
    bonded = gap == 1
    for k in range(iterations):
        for _ in range(6):                      # several projection passes per step, as relax_loop does
            d = np.diff(q, axis=0)
            length = np.linalg.norm(d, axis=1)
            over = np.where(bonded, (length - spacing) / np.maximum(length, 1e-9), 0.0)
            corr = d * over[:, None] * 0.5
            move = np.zeros_like(q)
            move[:-1] += corr
            move[1:] -= corr
            q = q + move
        # The pull toward the aligned positions is annealed to nothing, so it shapes where the chain ends up
        # without leaving a bond stretched at the end.
        q = q + (q0 - q) * pull * (1 - k / iterations)
    out = {r: (frames[r][0], frames[r][1], q[k]) for k, r in enumerate(order)}
    return out, float(np.linalg.norm(q - q0, axis=1).max())


def close_chain(Y, resi, name, spacing=CA_SPACING, pull=0.02, iterations=400):
    """Translate whole residues of one snapshot until no bonded Calpha pair is further apart than `spacing`.

    Two neighbouring residues that turn by very different amounts drift apart part-way through a morph even
    though both endpoints are sound. This closes those gaps without touching the geometry inside any residue
    (each one moves rigidly), and holds everything near where the morph put it."""
    Y, resi, name = np.array(Y, float), np.asarray(resi).astype(int), np.asarray(name)
    ca = name == 'CA'
    order = np.argsort(resi[ca])
    numbers = resi[ca][order]
    q = Y[ca][order].copy()
    q0 = q.copy()
    bonded = np.diff(numbers) == 1
    for _ in range(iterations):
        d = np.diff(q, axis=0)
        length = np.linalg.norm(d, axis=1)
        over = np.where(bonded, (length - spacing) / np.maximum(length, 1e-9), 0.0)
        if np.abs(over).max() < 1e-4:
            break
        corr = d * over[:, None] * 0.5
        move = np.zeros_like(q)
        move[:-1] += corr
        move[1:] -= corr
        q = q + move + (q0 - q) * pull * (1 - _ / iterations)
    shift = dict(zip(numbers.tolist(), q - q0))
    for r, s in shift.items():
        if np.linalg.norm(s) > 1e-9:
            Y[resi == r] += s
    return Y


def fragment_morph(xyz, resi, frames, steps, name=None):
    """Snapshots from the body's own conformation to the one `residue_frames` describes, in `steps` intervals.

    Every residue turns and travels rigidly along its own transform, so bond lengths and angles inside a
    residue never change and the only strain is between neighbouring residues - which `close_chain` then
    takes out and `morph_bond_strain` reports. Illustrative motion between two states, not a trajectory."""
    xyz, resi = np.asarray(xyz, float), np.asarray(resi)
    rot = {r: rotation_vector(frames[r][0]) for r in frames}
    out = []
    for k in range(steps + 1):
        u = k / steps
        u = u * u * (3 - 2 * u)
        Y = xyz.copy()
        for r in np.unique(resi):
            if r not in frames:
                continue
            sel = resi == r
            _, p, q = frames[r]
            theta = float(np.linalg.norm(rot[r]))
            R = axis_rotation(rot[r], u * theta) if theta > 1e-9 else np.eye(3)
            Y[sel] = (xyz[sel] - p) @ R.T + p + u * (q - p)
        out.append(Y if name is None else close_chain(Y, resi, name))
    return out


def morph_bond_strain(snapshots, xyz, resi, name):
    """Worst change (A) in a consecutive Calpha-Calpha distance anywhere along a fragment morph."""
    ca = np.asarray(name) == 'CA'
    order = np.argsort(np.asarray(resi)[ca])
    ref = np.linalg.norm(np.diff(np.asarray(xyz, float)[ca][order], axis=0), axis=1)
    near = ref < 2 * CA_SPACING
    worst = 0.0
    for Y in snapshots:
        d = np.linalg.norm(np.diff(Y[ca][order], axis=0), axis=1)
        worst = max(worst, float(np.abs(d - ref)[near].max()))
    return worst


def local_frame(ca_xyz, ca_resi, centre_resi, span=6):
    """A right-handed frame (origin, 3x3 whose rows are the axes) riding on one residue: the origin is its
    Calpha and the axes come from the Calphas within `span` residues of it. Used to carry the linker and its
    barrel on the C-terminus as the protein extends and breathes."""
    xyz, resi = np.asarray(ca_xyz, float), np.asarray(ca_resi).astype(int)
    near = xyz[np.abs(resi - centre_resi) <= span]
    order = np.argsort(resi[np.abs(resi - centre_resi) <= span])
    near = near[order]
    origin = xyz[resi == centre_resi].mean(0)
    axis = principal_axis(near, reference=near[-1] - near[0])
    # The roll comes from the way the window bows off its own axis, which turns with the chain. A perfectly
    # straight window has no roll to read, and only then is an arbitrary perpendicular used.
    helper = near[len(near) // 2] - (near[0] + axis * float((near[len(near) // 2] - near[0]) @ axis))
    e2 = helper - axis * float(helper @ axis)
    e2 = unit(e2) if np.linalg.norm(e2) > 1e-6 else unit(np.cross(axis, [0.31, 0.57, 0.76]))
    return origin, np.vstack([axis, e2, np.cross(axis, e2)])


def helix_backbone(start, direction, residues, rise=1.5, radius=2.3, turn_deg=100.0):
    """An ideal alpha-helix Calpha/C/O backbone of `residues` residues, starting at `start` and running along
    `direction`: the (EAAAK)3 linker, which is designed to be a rigid helix and is drawn as one."""
    d = unit(direction)
    e1 = unit(np.cross(d, [0.31, 0.57, 0.76]) if abs(d @ unit([0.31, 0.57, 0.76])) < 0.95
              else np.cross(d, [1.0, 0.0, 0.0]))
    e2 = np.cross(d, e1)
    ca, c, o = [], [], []
    for k in range(residues):
        ang = math.radians(turn_deg) * k
        p = np.asarray(start, float) + d * rise * k + (e1 * math.cos(ang) + e2 * math.sin(ang)) * radius
        ca.append(p)
        out = unit(p - (np.asarray(start, float) + d * rise * k))
        c.append(p + d * 1.0 + out * 0.6)
        o.append(p + d * 1.4 + out * 1.6)
    return np.array(ca), np.array(c), np.array(o)


def barrel_placement(barrel, chromophore_mask, head, direction, face):
    """Where a fluorescent barrel sits on the end of its linker: the 4x4 that puts the barrel's first residue
    at `head`, its long axis along `direction`, and its chromophore turned toward `face`.

    **A staging choice, not a measurement.** Nothing fixes the orientation of a barrel on a fusion's flexible
    end; the film draws the favourable one and `record.md` says so."""
    X = np.asarray(barrel['xyz'], float)
    first = calphas(barrel)['xyz'][0]
    axis = principal_axis(X, reference=X.mean(0) - first)      # away from the linker, never folded back over it
    R1 = rotation_between(axis, direction)
    Y = (X - first) @ R1.T
    chrom = Y[chromophore_mask].mean(0)
    d = unit(direction)
    across = chrom - d * float(chrom @ d)
    want = np.asarray(face, float) - np.asarray(head, float)
    want = want - d * float(want @ d)
    R2 = np.eye(3)
    if np.linalg.norm(across) > 1e-6 and np.linalg.norm(want) > 1e-6:
        a, b = unit(across), unit(want)
        angle = math.atan2(float(np.cross(a, b) @ d), float(a @ b))
        R2 = axis_rotation(d, angle)
    M = np.eye(4)
    M[:3, :3] = R2 @ R1
    M[:3, 3] = np.asarray(head, float) - M[:3, :3] @ first
    return M


def transfer_arc(start, end, frames, bow=3.5):
    """The path a transferred phosphate takes from the nucleotide to the hydroxyl oxygen it bonds to: a bowed
    arc, eased, one point per frame. Illustrative - the transfer is staged (brief.md)."""
    a, b = np.asarray(start, float), np.asarray(end, float)
    u = np.linspace(0.0, 1.0, frames)
    u = u * u * (3 - 2 * u)
    side = np.cross(b - a, [0.21, 0.73, 0.65])
    side = unit(side) if np.linalg.norm(side) > 1e-6 else unit(np.cross(b - a, [1.0, 0.0, 0.0]))
    return a[None] + (b - a)[None] * u[:, None] + side[None] * (bow * np.sin(math.pi * u))[:, None]


# The conjugated system of a GFP-family chromophore: the phenolate ring, the bridge and the imidazolinone.
# Its long axis is what the transition dipole runs along; the rest of the residue (CR2's and NRQ's tails,
# NRQ's methionine) is saturated and would tilt a whole-residue axis away from it.
CONJUGATED = ('CA2', 'CB2', 'CG2', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ', 'OH', 'C1', 'N2', 'N3', 'C2', 'O2')


def transition_dipole(barrel, chromophore_mask, matrix=None):
    """Unit transition-dipole direction of a fluorescent protein's chromophore: the long axis of its
    conjugated system (the phenolate ring through the imidazolinone), optionally after `matrix`.

    **An approximation, not a measurement.** The true S0-S1 dipole of a GFP-family chromophore lies a few
    degrees off this axis; nothing here is accurate enough to quote an angle from.
    """
    mask = np.asarray(chromophore_mask, bool)
    ring = mask & np.isin(np.asarray(barrel['name']), CONJUGATED)
    if ring.sum() < 6:
        raise ValueError(f'only {int(ring.sum())} conjugated atoms found: check the chromophore naming')
    X = np.asarray(barrel['xyz'], float)[ring]
    if matrix is not None:
        X = St.transform(X, matrix)
    return principal_axis(X)


def orientation_factor(donor_dipole, acceptor_dipole, separation):
    """kappa^2 for a donor and acceptor dipole separated by the vector `separation`: the orientation term of
    the Foerster rate. 4 is head to tail, 1 is parallel side by side, 0 is perpendicular, and 2/3 is the
    free-rotation average that FRET measurements usually assume."""
    d, a = unit(donor_dipole), unit(acceptor_dipole)
    r = unit(separation)
    return float(d @ a - 3.0 * (d @ r) * (a @ r)) ** 2


def arrow_mesh(length=1.0, shaft=0.055, head=0.17, head_width=0.13, sides=12):
    """A double-headed arrow of `length` along +Z, centred on the origin: the symbol this film uses for a
    transition dipole. Closed, so a glowing surface shows no hole.

    `shaft`, `head` and `head_width` are fractions of `length`, so an arrow keeps its proportions at any
    size. Returns (vertices, faces)."""
    half = length / 2
    shaft, head, head_width = shaft * length, head * length, head_width * length
    ring = np.array([[math.cos(t), math.sin(t), 0.0] for t in np.linspace(0, 2 * math.pi, sides, endpoint=False)])
    verts, faces = [], []

    def add_ring(radius, z):
        start = len(verts)
        verts.extend(ring * radius + [0.0, 0.0, z])
        return start

    def band(a, b, flip=False):
        for i in range(sides):
            j = (i + 1) % sides
            faces.append((a + j, a + i, b + i, b + j) if flip else (a + i, a + j, b + j, b + i))
    a = add_ring(shaft, -(half - head))
    b = add_ring(shaft, half - head)
    band(a, b)
    for sign, base in ((1.0, b), (-1.0, a)):
        flare = add_ring(head_width, sign * (half - head))
        band(base, flare, flip=sign < 0)                   # the annulus under each head closes the shaft
        tip = len(verts)
        verts.append([0.0, 0.0, sign * half])
        for i in range(sides):
            j = (i + 1) % sides
            faces.append((flare + i, flare + j, tip) if sign > 0 else (flare + j, flare + i, tip))
    return np.array(verts, float), faces


def tube_mesh(points, radius, sides=8):
    """A round tube swept along a polyline. Returns (vertices, faces)."""
    P = np.asarray(points, float)
    tangents = np.gradient(P, axis=0)
    tangents = tangents / np.linalg.norm(tangents, axis=1)[:, None]
    ref = np.array([0.31, 0.57, 0.76])
    up = unit(np.cross(tangents[0], ref if abs(tangents[0] @ unit(ref)) < 0.95 else [1.0, 0.0, 0.0]))
    verts, faces = [], []
    for k, (p, t) in enumerate(zip(P, tangents)):
        up = unit(up - t * (up @ t))                       # carry the frame along, so the tube does not twist
        side = np.cross(t, up)
        for i in range(sides):
            a = 2 * math.pi * i / sides
            verts.append(p + (up * math.cos(a) + side * math.sin(a)) * radius)
        if k:
            for i in range(sides):
                j = (i + 1) % sides
                here, before = k * sides, (k - 1) * sides
                faces.append((before + i, before + j, here + j, here + i))
    return np.array(verts, float), faces


def field_loops(semi_long=(0.66, 0.80, 0.96), semi_short=(0.17, 0.30, 0.44), planes=4, samples=56):
    """Closed loops for the near field shared by two coupled dipoles, in a canonical frame: one chromophore
    at the origin, the other at (0, 0, 1). Each loop encircles both, nested outwards, repeated around the
    axis in `planes` directions. Scale by the separation to place them.

    Loops, not arcs running end to end: an arc from one chromophore to the other reads as something
    travelling between them, and in FRET nothing does - no photon is emitted or absorbed. **A symbol.** The
    real near field is not a set of tubes, and nothing here is quantitative.
    """
    t = np.linspace(0.0, 2 * math.pi, samples)
    out = []
    for a, b in zip(semi_long, semi_short):
        for k in range(planes):
            phi = math.pi * k / planes
            e = np.array([math.cos(phi), math.sin(phi), 0.0])
            loop = e * (b * np.sin(t))[:, None]
            loop[:, 2] = 0.5 + a * np.cos(t)
            out.append(np.vstack([loop, loop[:1]]))
    return out


def reach_offsets(xyz, resi, loop_span, target, reach, falloff=4.0):
    """Per-atom offsets that bring an activation loop toward the kinase site: the loop's midpoint moves `reach`
    A toward `target`, residues either side follow with a Gaussian falloff from its ends, so nothing steps. Illustrative - 4M69's nearest MLKL
    serine is 17.1 A from the gamma-phosphate, so the docking is staged, not observed."""
    xyz, resi = np.asarray(xyz, float), np.asarray(resi)
    inside = (resi >= loop_span[0]) & (resi <= loop_span[1])
    mid, half = (loop_span[0] + loop_span[1]) / 2, (loop_span[1] - loop_span[0]) / 2
    w = np.exp(-(np.maximum(np.abs(resi.astype(float) - mid) - half, 0.0) / falloff) ** 2)
    w = np.where(inside, 1.0, w)
    direction = unit(np.asarray(target, float) - xyz[inside].mean(0))
    return direction[None] * (reach * w)[:, None]
