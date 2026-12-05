"""Internal coordinates: primitives, analytic Wilson B matrix, automatic non-redundant sets, VEDA .dd2 I/O.

Primitive conventions (all angles in radians, lengths in bohr; atom indices 0-based):
  stretch(a, b)        r = |x_b - x_a|
  bend(a, b, c)        angle a-b-c with b the apex, in [0, pi]
  linear_bend_i(a,b,c) component of unit(b->a) + unit(b->c) along the i-th transverse direction,
                       dimensionless (radian-equivalent for small deviations from 180 degrees)
  torsion(a, b, c, d)  dihedral between planes (a, b, c) and (b, c, d), in (-pi, pi]; IUPAC sign
  oop(a, b, c, d)      VEDA 'OUT A B C D': angle between the bond vector D->A and the plane (B, C, D);
                       D is the central atom; arcsin of the unit normal (B-D)x(C-D) dotted with the unit D->A
B-matrix rows are analytic first derivatives (docs/theory.md, section 2). Central finite differences of
`value` are used only in the tests, as an independent check.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import re
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from .constants import BOHR_TO_ANG, COVALENT_RADII

LINEAR_BENDS = ("linear_bend_1", "linear_bend_2")
LINEAR_ANGLE_DEG = 175.0
GREEK = {"stretch": "ν", "bend": "δ", "torsion": "τ", "oop": "γ", LINEAR_BENDS[0]: "δ₁", LINEAR_BENDS[1]: "δ₂"}
ASCII = {"stretch": "nu", "bend": "delta", "torsion": "tau", "oop": "gamma",
         LINEAR_BENDS[0]: "delta1", LINEAR_BENDS[1]: "delta2"}
NATOMS = {"stretch": 2, "bend": 3, "torsion": 4, "oop": 4, LINEAR_BENDS[0]: 3, LINEAR_BENDS[1]: 3}
DASH = "–"


@dataclass(frozen=True)
class Primitive:
    kind: str
    atoms: tuple[int, ...]
    axis: tuple[float, float, float] | None = None  # equilibrium transverse direction, fixed when taking derivatives

    def label(self, elements, ascii_only=False) -> str:
        names = [f"{elements[a]}{a + 1}" for a in self.atoms]
        if ascii_only:
            return f"{ASCII[self.kind]}({'-'.join(names)})"
        return f"{GREEK[self.kind]}({DASH.join(names)})"


@dataclass
class Coordinate:
    label: str
    kind: str
    components: list[tuple[Primitive, float]]
    rule: str = "primitive"
    id: str = ""

    @property
    def atoms(self) -> set[int]:
        return {a for p, _ in self.components for a in p.atoms}

    @property
    def is_cartesian(self) -> bool:
        return self.kind.startswith("cart")


# ----------------------------------------------------------------------------- values
def _unit(v):
    return v / np.linalg.norm(v)


def _linear_bend_axes(atoms, x):
    a, b, c = atoms
    u, v = x[a] - x[b], x[c] - x[b]
    if min(np.linalg.norm(u), np.linalg.norm(v)) < 1e-12:
        raise ValueError("a linear bend needs two nonzero bond lengths")
    left, right = _unit(u), _unit(v)
    if np.linalg.norm(left - right) < 1e-12:
        raise ValueError("a linear bend needs two distinct bond directions")
    longitudinal = _unit(left - right)
    reference = left + right
    if np.linalg.norm(reference) < 1e-10:
        reference = np.eye(3)[np.argmin(np.abs(longitudinal))]
    first = _unit(reference - (reference @ longitudinal) * longitudinal)
    return first, np.cross(longitudinal, first)


def _linear_bend_axis(p, x):
    if p.axis is not None:
        return np.asarray(p.axis)
    return _linear_bend_axes(p.atoms, x)[LINEAR_BENDS.index(p.kind)]


def has_linear_bend(c):
    return any(p.kind in LINEAR_BENDS for p, _ in c.components)


def bind_linear_bends(coords, x):
    """Rebuild the two reference directions from the equilibrium geometry of a loaded set.

    A collinear angle has no unique transverse azimuth. The native JSON stores the component and
    atom triple. Rebuilding on the target matches the coordinate convention in that geometry.
    """
    def bind(p):
        axes = _linear_bend_axes(p.atoms, x)
        return replace(p, axis=tuple(axes[LINEAR_BENDS.index(p.kind)]))

    return [replace(c, components=[(bind(p) if p.kind in LINEAR_BENDS else p, w) for p, w in c.components])
            if has_linear_bend(c) else c for c in coords]


def value(p: Primitive, x) -> float:
    a = p.atoms
    if p.kind == "stretch":
        return float(np.linalg.norm(x[a[1]] - x[a[0]]))
    if p.kind == "bend":
        u, v = x[a[0]] - x[a[1]], x[a[2]] - x[a[1]]
        c = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
        return float(math.acos(max(-1.0, min(1.0, c))))
    if p.kind in LINEAR_BENDS:
        u, v = x[a[0]] - x[a[1]], x[a[2]] - x[a[1]]
        return float(_linear_bend_axis(p, x) @ (_unit(u) + _unit(v)))
    if p.kind == "torsion":
        b1, b2, b3 = x[a[1]] - x[a[0]], x[a[2]] - x[a[1]], x[a[3]] - x[a[2]]
        n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
        return float(math.atan2(np.linalg.norm(b2) * np.dot(b1, n2), np.dot(n1, n2)))
    if p.kind == "oop":
        A, B, C, D = (x[i] for i in a)
        n = np.cross(B - D, C - D)
        return float(math.asin(max(-1.0, min(1.0, np.dot(_unit(n), _unit(A - D))))))
    raise ValueError(p.kind)


# ----------------------------------------------------------------------------- analytic B rows
def b_row(p: Primitive, x) -> np.ndarray:
    """d(value)/d(Cartesian), flattened to length 3N (bohr^-0 for stretches, rad/bohr for angles)."""
    row = np.zeros_like(x, dtype=float)
    a = p.atoms
    if p.kind == "stretch":
        e = _unit(x[a[1]] - x[a[0]])
        row[a[0]], row[a[1]] = -e, e
    elif p.kind == "bend":
        u, v = x[a[0]] - x[a[1]], x[a[2]] - x[a[1]]
        lu, lv = np.linalg.norm(u), np.linalg.norm(v)
        eu, ev = u / lu, v / lv
        c = float(np.dot(eu, ev))
        s = math.sqrt(max(1e-300, 1.0 - c * c))
        da = (c * eu - ev) / (lu * s)
        dc = (c * ev - eu) / (lv * s)
        row[a[0]], row[a[2]], row[a[1]] = da, dc, -(da + dc)
    elif p.kind in LINEAR_BENDS:
        u, v = x[a[0]] - x[a[1]], x[a[2]] - x[a[1]]
        lu, lv = np.linalg.norm(u), np.linalg.norm(v)
        eu, ev = u / lu, v / lv
        e = _linear_bend_axis(p, x)
        da, dc = (e - (e @ eu) * eu) / lu, (e - (e @ ev) * ev) / lv
        row[a[0]], row[a[2]], row[a[1]] = da, dc, -(da + dc)
    elif p.kind == "torsion":
        # Blondel & Karplus, J. Comput. Chem. 17, 1132 (1996): singularity-free form
        F, G, H = x[a[0]] - x[a[1]], x[a[1]] - x[a[2]], x[a[3]] - x[a[2]]
        A, B = np.cross(F, G), np.cross(H, G)
        A2, B2, Gn = A @ A, B @ B, np.linalg.norm(G)
        fg, hg = F @ G, H @ G
        row[a[0]] = -Gn / A2 * A
        row[a[1]] = Gn / A2 * A + fg / (A2 * Gn) * A - hg / (B2 * Gn) * B
        row[a[2]] = hg / (B2 * Gn) * B - fg / (A2 * Gn) * A - Gn / B2 * B
        row[a[3]] = Gn / B2 * B
    elif p.kind == "oop":
        A, B, C, D = (x[i] for i in a)
        u, v, w = A - D, B - D, C - D
        n = np.cross(v, w)
        nu, nn = np.linalg.norm(u), np.linalg.norm(n)
        s = float(n @ u) / (nn * nu)
        cos = math.sqrt(max(1e-300, 1.0 - s * s))
        ds_du = n / (nn * nu) - s * u / nu**2
        g = u / (nn * nu) - s * n / nn**2           # ds/dn
        row[a[0]] = ds_du / cos
        row[a[1]] = np.cross(w, g) / cos
        row[a[2]] = np.cross(g, v) / cos
        row[a[3]] = -(row[a[0]] + row[a[1]] + row[a[2]])
    else:
        raise ValueError(p.kind)
    return row.reshape(-1)


def b_row_numeric(p: Primitive, x, h=1e-5) -> np.ndarray:
    """Central finite differences of `value` (test oracle only)."""
    if p.kind in LINEAR_BENDS and p.axis is None:
        p = replace(p, axis=tuple(_linear_bend_axis(p, x)))
    flat = x.reshape(-1).astype(float)
    out = np.zeros(flat.size)
    for i in {3 * k + c for k in p.atoms for c in range(3)}:
        xp, xm = flat.copy(), flat.copy()
        xp[i] += h
        xm[i] -= h
        d = value(p, xp.reshape(x.shape)) - value(p, xm.reshape(x.shape))
        if p.kind == "torsion":
            d = (d + math.pi) % (2 * math.pi) - math.pi
        out[i] = d / (2 * h)
    return out


def coordinate_row(c: Coordinate, x) -> np.ndarray:
    if c.is_cartesian:
        row = np.zeros(x.size)
        atom, axis = c.components[0][0].atoms[0], "xyz".index(c.kind[-1])
        row[3 * atom + axis] = 1.0
        return row
    return sum(w * b_row(p, x) for p, w in c.components)


def b_matrix(coords: list[Coordinate], x) -> np.ndarray:
    return np.vstack([coordinate_row(c, x) for c in coords])


R_REF_BOHR = 1.0 / BOHR_TO_ANG   # angular rows (rad/bohr) are scaled by 1 angstrom for conditioning only


def row_scale(c: Coordinate) -> float:
    return 1.0 if c.is_cartesian or all(p.kind == "stretch" for p, _ in c.components) else R_REF_BOHR


def scaled_b_matrix(coords, x):
    return b_matrix(coords, x) * np.array([row_scale(c) for c in coords])[:, None]


def cartesian_coordinates(atoms, elements) -> list[Coordinate]:
    out = []
    for a in atoms:
        for ax in "xyz":
            out.append(Coordinate(f"{ax}({elements[a]}{a + 1})", f"cart_{ax}", [(Primitive("cart", (a,)), 1.0)],
                                  "environment_cartesian"))
    return out


# ----------------------------------------------------------------------------- connectivity
def infer_bonds(elements, xyz_bohr, atoms=None, scale=1.25) -> list[tuple[int, int]]:
    """Covalent bonds among `atoms` (all atoms if None): d <= scale * (r_i + r_j) with Cordero radii."""
    idx = np.arange(len(elements)) if atoms is None else np.array(sorted(atoms))
    xa = xyz_bohr[idx] * BOHR_TO_ANG
    r = np.array([COVALENT_RADII.get(elements[i], 1.5) for i in idx])
    d = np.linalg.norm(xa[:, None, :] - xa[None, :, :], axis=-1)
    lim = scale * (r[:, None] + r[None, :])
    ii, jj = np.nonzero(np.triu(d <= lim, 1))
    return [(int(idx[i]), int(idx[j])) for i, j in zip(ii, jj)]


def _neighbors(n, bonds):
    nb = [set() for _ in range(n)]
    for i, j in bonds:
        nb[i].add(j)
        nb[j].add(i)
    return nb


def fragments(atoms, bonds) -> list[list[int]]:
    """Connected components of the bond graph restricted to `atoms`."""
    atoms = set(atoms)
    adj = {a: set() for a in atoms}
    for i, j in bonds:
        if i in atoms and j in atoms:
            adj[i].add(j)
            adj[j].add(i)
    seen, out = set(), []
    for s in sorted(atoms):
        if s in seen:
            continue
        comp, stack = [], [s]
        seen.add(s)
        while stack:
            a = stack.pop()
            comp.append(a)
            for b in adj[a] - seen:
                seen.add(b)
                stack.append(b)
        out.append(sorted(comp))
    return sorted(out, key=len, reverse=True)


# ----------------------------------------------------------------------------- automatic coordinate set
def _angle_key(a, b, c):
    return (min(a, c), b, max(a, c))


def _long_torsions(x, neighbors, linear_angles, singular_angles, sin_cutoff):
    """Connect noncollinear ends across one or more consecutive linear bends."""
    torsions = set()
    for b, bonded in enumerate(neighbors):
        for a, c in itertools.permutations(sorted(bonded), 2):
            if _angle_key(a, b, c) in singular_angles:
                continue
            pending = [(b, c, {a, b, c})]
            while pending:
                previous, end, visited = pending.pop()
                for d in neighbors[end] - visited:
                    angle = _angle_key(previous, end, d)
                    if angle in linear_angles:
                        pending.append((end, d, visited | {d}))
                    elif previous != b and angle not in singular_angles:
                        axis = _unit(x[end] - x[b])
                        start_plane = np.linalg.norm(np.cross(_unit(x[a] - x[b]), axis))
                        end_plane = np.linalg.norm(np.cross(_unit(x[d] - x[end]), axis))
                        if min(start_plane, end_plane) > sin_cutoff:
                            atoms = (a, b, end, d)
                            torsions.add(min(atoms, atoms[::-1]))
    return [Primitive("torsion", atoms) for atoms in sorted(torsions)]


def primitive_candidates(elements, x, bonds, linear_deg=LINEAR_ANGLE_DEG) -> list[Primitive]:
    nb = _neighbors(len(elements), bonds)
    out = [Primitive("stretch", (i, j)) for i, j in bonds]
    linear_angles = set()
    singular_angles = set()
    threshold = math.radians(linear_deg) - 1e-12
    for b in sorted({a for bond in bonds for a in bond}):
        for a, c in itertools.combinations(sorted(nb[b]), 2):
            atoms = (a, b, c)
            bend = Primitive("bend", atoms)
            angle = value(bend, x)
            if angle >= threshold:
                linear_angles.add(atoms)
                singular_angles.add(atoms)
                out.extend(Primitive(kind, atoms, tuple(axis))
                           for kind, axis in zip(LINEAR_BENDS, _linear_bend_axes(atoms, x)))
            elif angle > math.pi - threshold:
                out.append(bend)
            else:
                singular_angles.add(atoms)
    for d in sorted({a for bond in bonds for a in bond}):
        if len(nb[d]) == 3:
            ring = sorted(nb[d])
            for k in range(3):
                a = ring[k]
                b, c = [r for r in ring if r != a]
                if _angle_key(b, d, c) not in singular_angles:
                    plane = np.cross(x[b] - x[d], x[c] - x[d])
                    if abs(_unit(plane) @ _unit(x[a] - x[d])) < 1 - 1e-12:
                        out.append(Primitive("oop", (a, b, c, d)))
    for b, c in bonds:
        for a in sorted(nb[b] - {c}):
            for d in sorted(nb[c] - {b}):
                if a != d and _angle_key(a, b, c) not in singular_angles and _angle_key(b, c, d) not in singular_angles:
                    out.append(Primitive("torsion", (a, b, c, d)))
    if linear_angles:
        out.extend(_long_torsions(x, nb, linear_angles, singular_angles, math.sin(math.pi - threshold)))
    return out


def natural_xh2(elements, bonds) -> list[Coordinate]:
    """Terminal X(H)2 groups on a two-coordinate center: symmetric/antisymmetric stretch and scissor."""
    nb = _neighbors(len(elements), bonds)
    s2 = 1 / math.sqrt(2)
    out = []
    for X in sorted({a for b in bonds for a in b}):
        Hs = sorted(h for h in nb[X] if elements[h] == "H" and len(nb[h]) == 1)
        if len(Hs) == 2 and len(nb[X]) == 2:
            h1, h2 = Hs
            tag = f"{elements[X]}{X+1}{DASH}{elements[h1]}{h1+1},{elements[h2]}{h2+1}"
            r1, r2 = Primitive("stretch", (X, h1)), Primitive("stretch", (X, h2))
            out += [Coordinate(f"νₛ({tag})", "stretch_sym", [(r1, s2), (r2, s2)], "XH2_terminal"),
                    Coordinate(f"νₐₛ({tag})", "stretch_antisym", [(r1, s2), (r2, -s2)], "XH2_terminal"),
                    Coordinate(f"δ({elements[h1]}{h1+1}{DASH}{elements[X]}{X+1}{DASH}{elements[h2]}{h2+1})",
                               "bend", [(Primitive("bend", (h1, X, h2)), 1.0)], "XH2_terminal")]
    return out


def _candidates(elements, x, bonds):
    prims = primitive_candidates(elements, x, bonds)
    ordinary_bends = {p.atoms for p in prims if p.kind == "bend"}
    nat = [c for c in natural_xh2(elements, bonds)
           if c.kind != "bend" or c.components[0][0].atoms in ordinary_bends]
    covered = {(p.kind, p.atoms) for c in nat for p, _ in c.components}
    order = {"stretch": 0, "bend": 1, LINEAR_BENDS[0]: 1, LINEAR_BENDS[1]: 1, "oop": 2, "torsion": 3}
    prims = sorted((p for p in prims if (p.kind, p.atoms) not in covered), key=lambda p: order[p.kind])
    stretches = [Coordinate(p.label(elements), p.kind, [(p, 1.0)], "bond_stretch") for p in prims if p.kind == "stretch"]
    rest = [Coordinate(p.label(elements), p.kind, [(p, 1.0)], "primitive_fill") for p in prims if p.kind != "stretch"]
    return [c for c in nat if c.kind.startswith("stretch")] + stretches + [c for c in nat if c.kind == "bend"] + rest


def select_nonredundant(coords, x, target, tol, cart_indices=None, motion_basis=None):
    """Greedy Gram-Schmidt on dimensionally scaled B rows, in chemical priority order."""
    B = scaled_b_matrix(coords, x)
    if cart_indices is not None:
        B = B[:, cart_indices]
    row_norms = np.linalg.norm(B, axis=1)
    if motion_basis is not None:
        B = B - (B @ motion_basis) @ motion_basis.T
    basis, kept = [], []
    for c, row, row_norm in zip(coords, B, row_norms):
        r = row.copy()
        for q in basis:
            r -= (r @ q) * q
        norm = np.linalg.norm(r)
        rel = norm / max(row_norm, 1e-300)
        if rel > tol:
            basis.append(r / norm)
            kept.append(c)
            if len(kept) == target:
                break
    return kept


TOL_CASCADE = (0.1, 0.05, 0.02, 0.01, 1e-3)


def build(elements, x, atoms=None, bonds=None, linear=None, motion_basis=None):
    """Automatic non-redundant set for `atoms` (all atoms if None). Returns (coordinates, report).

    Target size is 3n minus the fragment's rigid-motion rank. An optional motion_basis holds orthonormal
    Cartesian displacements of the selected atoms (arranged in the same order as atoms), using the caller's rank
    convention. The strictest tolerance in TOL_CASCADE that still gives a complete set is used."""
    atoms = list(range(len(elements))) if atoms is None else sorted(atoms)
    if len(atoms) < 2:
        raise ValueError("an internal-coordinate analysis requires at least two bonded atoms")
    if bonds is None:
        bonds = infer_bonds(elements, x, atoms)
    frs = fragments(atoms, bonds)
    if len(frs) > 1:
        raise ValueError(f"The selected atoms form {len(frs)} disconnected fragments (sizes {[len(f) for f in frs]}); "
                         "an automatic internal-coordinate set needs one bonded molecule")
    if motion_basis is None:
        from .harmonic import rigid_basis
        motion_basis = rigid_basis(x[atoms], np.ones(len(atoms)))
    rigid_rank = motion_basis.shape[1] if linear is None else (5 if linear else 6)
    target = 3 * len(atoms) - rigid_rank
    cand = _candidates(elements, x, bonds)
    if not cand:
        raise ValueError("there are no chemically defined coordinate candidates for the selected atoms")
    linear_count = sum(has_linear_bend(c) for c in cand)
    cart_indices = (3 * np.asarray(atoms)[:, None] + np.arange(3)).ravel() if linear_count else None
    tried = []
    for tol in TOL_CASCADE:
        kept = select_nonredundant(cand, x, target, tol, cart_indices, motion_basis if linear_count else None)
        tried.append({"tolerance": tol, "n_selected": len(kept)})
        if len(kept) == target:
            break
    else:
        raise ValueError(f"Could build only {len(kept)} independent internal coordinates; need {target}")
    for k, c in enumerate(kept, 1):
        c.id = f"S{k}"
    return kept, {"source": "automatic", "n_candidates": len(cand), "n_target": target, "tolerance": tol,
                  "linear_bend_candidates": linear_count, "linear_bend_coordinates": sum(has_linear_bend(c) for c in kept),
                  "cascade": tried, "n_bonds": len(bonds), "set_id": set_id(kept, elements)}


def set_id(coords, elements) -> str:
    canon = [[c.kind, [[p.kind, list(map(int, p.atoms)), round(float(w), 6)] for p, w in c.components]] for c in coords]
    return "cs-" + hashlib.sha256(json.dumps({"e": list(elements), "c": canon}).encode()).hexdigest()[:16]


# ----------------------------------------------------------------------------- VEDA .dd2 and JSON I/O
_DD2_KIND = {"STRE": "stretch", "BEND": "bend", "TORS": "torsion", "OUT": "oop"}
_KIND_DD2 = {v: k for k, v in _DD2_KIND.items()}


def can_export_dd2(coords) -> bool:
    return all(p.kind in _KIND_DD2 for c in coords if not c.is_cartesian for p, _ in c.components)


def _check(p, n):
    k = NATOMS.get(p.kind)
    if k is None:
        raise ValueError(f"unsupported coordinate primitive {p.kind!r}")
    if len(p.atoms) != k or len(set(p.atoms)) != k or not all(0 <= a < n for a in p.atoms):
        raise ValueError(f"invalid atoms {[a + 1 for a in p.atoms]} for {p.kind} with {n} atoms")


def remap_coordinate(c, atom_map, source_elements=None, target_elements=None):
    """Transfer atom indices and update generated primitive labels when both element lists are known."""
    source_count = len(atom_map) if source_elements is None else min(len(atom_map), len(source_elements))
    components = []
    for p, weight in c.components:
        if not all(0 <= a < source_count for a in p.atoms):
            raise ValueError(f"the atom map does not cover coordinate {c.label!r}")
        mapped = Primitive(p.kind, tuple(int(atom_map[a]) for a in p.atoms))
        if target_elements is not None:
            _check(mapped, len(target_elements))
        components.append((mapped, weight))
    label = c.label
    if (source_elements is not None and target_elements is not None and len(components) == 1
            and c.rule in {"bond_stretch", "primitive_fill"} and label == c.components[0][0].label(source_elements)):
        label = components[0][0].label(target_elements)
    return replace(c, label=label, components=components)


def import_dd2(path, elements, atom_map=None) -> list[Coordinate]:
    """VEDA4 .dd2: 's' and 'k' coordinate lines with optional coefficient continuation lines; everything after
    '****' or 'alternative' is ignored. `atom_map` (list: VEDA atom number - 1 -> target 0-based index) applies the
    set to the same molecule embedded in a larger structure."""
    n = len(elements)
    mp = (lambda a: a) if atom_map is None else (lambda a: int(atom_map[a]))
    coords, cur, last = [], None, None
    for line in Path(path).read_text(errors="replace").splitlines():
        if line.startswith("****") or line.startswith("alternative"):
            break
        m = re.match(r"^[sk]\s+(\d+)\s+(-?\d+\.\d+)\s+(STRE|BEND|TORS|OUT)\s+(.*)$", line)
        if m:
            last = _DD2_KIND[m.group(3)]
            atoms = tuple(mp(int(v) - 1) for v in m.group(4).split()[:NATOMS[last]])
            p = Primitive(last, atoms)
            _check(p, n)
            cur = Coordinate("", last, [(p, float(m.group(2)))], "veda_dd2", f"S{m.group(1)}")
            coords.append(cur)
            continue
        if line[:1].isalpha():
            cur = None
            continue
        m = re.match(r"^\s+(-?\d+\.\d+)\s+(?:(STRE|BEND|TORS|OUT)\s+)?(\d+(?:\s+\d+){1,3})\b", line)
        if m and cur is not None:
            if m.group(2):
                last = _DD2_KIND[m.group(2)]
            atoms = tuple(mp(int(v) - 1) for v in m.group(3).split()[:NATOMS[last]])
            p = Primitive(last, atoms)
            _check(p, n)
            cur.components.append((p, float(m.group(1))))
    if not coords:
        raise ValueError(f"no coordinate definitions found in {path}")
    for c in coords:
        c.label = " + ".join((f"{w:+.2f}·" if len(c.components) > 1 else "") + p.label(elements)
                             for p, w in c.components)
    return coords


def export_dd2(coords, elements, x, path=None) -> str:
    """Write a VEDA-readable .dd2 in VEDA's own column layout (as in the files VEDA 4.99 writes): the coordinate type
    only on the first line of a combination, values in angstrom (6 decimals) or degrees (2 decimals), CRLF line
    endings. Each combination is scaled so its largest coefficient is +-1 (TED and PED do not depend on the scale of a
    coordinate, theory section 5), so that VEDA's two-decimal coefficients keep symmetric combinations exact.
    Cartesian rows are skipped. Native JSON is required for linear-bend coordinates."""
    if not can_export_dd2(coords):
        raise ValueError("VEDA .dd2 export cannot represent linear bends; use PEDRO coordinate JSON")
    lines = []
    for k, c in enumerate([c for c in coords if not c.is_cartesian], 1):
        s = max(abs(w) for _, w in c.components) or 1.0
        for j, (p, w) in enumerate(c.components):
            w = w / s
            atoms = "".join(f"{a + 1:5d}" for a in p.atoms)
            v = value(p, x)
            v = f"{v * BOHR_TO_ANG:.6f}" if p.kind == "stretch" else f"{math.degrees(v):.2f}"
            tag = "".join(elements[a] for a in p.atoms)
            head = f"s {k:<4d}" if j == 0 else " " * 6
            kind = f"   {_KIND_DD2[p.kind]:<4s}" if j == 0 else " " * 7
            lines.append(f"{head}{w:6.2f}{kind}{atoms}   {tag:<6s}{v}")
    text = "\r\n".join(lines) + "\r\n****\r\n"
    if path is not None:
        Path(path).write_bytes(text.encode("ascii"))
    return text


FORMAT = "pedro-coordinate-set/1"


def export_json(coords, elements) -> dict:
    return {"format": FORMAT, "set_id": set_id(coords, elements), "elements": list(elements),
            "coordinates": [{"id": c.id, "label": c.label, "kind": c.kind, "rule": c.rule,
                             "components": [{"primitive": p.kind, "atoms_1based": [a + 1 for a in p.atoms],
                                             "coefficient": w} for p, w in c.components]}
                            for c in coords if not c.is_cartesian]}


def import_json(path, elements, atom_map=None) -> list[Coordinate]:
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    if d.get("format") != FORMAT:
        raise ValueError(f"{path}: not a {FORMAT} file")
    out = []
    for k, c in enumerate(d["coordinates"], 1):
        comps = []
        for comp in c["components"]:
            numbers = comp["atoms_1based"]
            if not all(type(a) is int and a >= 1 for a in numbers):
                raise ValueError(f"invalid 1-based atom numbers {numbers!r} in coordinate {c['label']!r}")
            p = Primitive(comp["primitive"], tuple(a - 1 for a in numbers))
            if atom_map is None:
                _check(p, len(elements))
            comps.append((p, float(comp["coefficient"])))
        coord = Coordinate(c["label"], c["kind"], comps, c.get("rule", "imported"), f"S{k}")
        out.append(coord if atom_map is None else remap_coordinate(coord, atom_map, d.get("elements"), elements))
    return out


def load_set(path, elements, atom_map=None) -> list[Coordinate]:
    if str(path).lower().endswith(".dd2"):
        return import_dd2(path, elements, atom_map)
    return import_json(path, elements, atom_map)


# ----------------------------------------------------------------------------- classification for summaries
def coordinate_class(c: Coordinate, elements) -> str:
    """Chemical class used for group totals, e.g. 'ν(C–O)', 'ν(C–H)', 'δ', 'τ', 'γ', 'environment'."""
    if c.is_cartesian:
        return "environment"
    kinds = {p.kind for p, _ in c.components}
    if kinds == {"stretch"}:
        pairs = {DASH.join(sorted((elements[p.atoms[0]], elements[p.atoms[1]]))) for p, _ in c.components}
        return f"ν({'/'.join(sorted(pairs))})"
    if kinds and kinds <= set(LINEAR_BENDS):
        return "δ (linear bend)"
    return {"bend": "δ (bend)", "torsion": "τ (torsion)", "oop": "γ (out-of-plane)"}.get(next(iter(kinds)), "mixed") \
        if len(kinds) == 1 else "mixed"
