"""Square coordinate bases for isolated molecules and for a subsystem embedded in a larger Hessian.

Cases (docs/theory.md, section 8):
  isolated  internal coordinates of the whole molecule, for the projected modes
  F         internals of subsystem S + independent environment Cartesians, for the projected modes
  Fprime    internals of S + rigid-body coordinates of S + Cartesians of E, for unprojected modes
  P         partial Hessian, mobile set M: internals and rigid-body coordinates of S + mobile environment Cartesians
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import qr

from . import coordinates as co
from .harmonic import rigid_basis


@dataclass
class Basis:
    case: str
    B: np.ndarray                    # (n_coords, 3N)
    labels: list[str]
    groups: list[str]                # group name per coordinate (for group totals)
    internal: list[co.Coordinate]    # internal coordinates of S, in basis order (first len(internal) rows)
    subsystem: np.ndarray            # 0-based atoms of S
    environment: np.ndarray          # 0-based atoms of E
    info: dict = field(default_factory=dict)
    n_rigid: int = 0

    @property
    def n_internal(self):
        return len(self.internal)

    @property
    def environment_start(self):
        return self.n_internal + self.n_rigid

    def group_index(self):
        out: dict[str, list[int]] = {}
        for i, g in enumerate(self.groups):
            out.setdefault(g, []).append(i)
        return {g: np.array(v) for g, v in out.items()}


def atom_ranges(atoms) -> str:
    """[0,1,2,5,7,8] -> '1-3,6,8-9' (1-based, as in Gaussian)."""
    a = sorted(int(x) + 1 for x in atoms)
    out, start = [], None
    for k, v in enumerate(a):
        if start is None:
            start = v
        if k + 1 == len(a) or a[k + 1] != v + 1:
            out.append(f"{start}" if start == v else f"{start}-{v}")
            start = None
    return ",".join(out)


def _formula(atoms, elements):
    c = {}
    for a in atoms:
        c[elements[a]] = c.get(elements[a], 0) + 1
    keys = ["C", "H"] + sorted(k for k in c if k not in ("C", "H")) if "C" in c else sorted(c)
    return "".join(f"{k}{c[k] if c[k] > 1 else ''}" for k in keys if k in c)


def _peptide_like(atoms, elements, bonds):
    """True if the fragment contains a peptide backbone motif N-C-C(=O): a protein piece, not a cofactor."""
    s = set(atoms)
    nb = {a: set() for a in s}
    for i, j in bonds:
        if i in s and j in s:
            nb[i].add(j)
            nb[j].add(i)
    for n in (a for a in s if elements[a] == "N"):
        for ca in (x for x in nb[n] if elements[x] == "C"):
            for c in (x for x in nb[ca] if elements[x] == "C" and x != n):
                if any(elements[o] == "O" and len(nb[o]) == 1 for o in nb[c]):
                    return True
    return False


def describe_fragments(job, atoms=None):
    """Bonded fragments (largest first) with formula, Gaussian atom numbers and a protein/water tag."""
    atoms = list(range(job.natoms)) if atoms is None else list(atoms)
    b = co.infer_bonds(job.elements, job.xyz_bohr, atoms)
    out = []
    for f in co.fragments(atoms, b):
        form = _formula(f, job.elements)
        tag = "water" if form == "H2O" else "peptide" if _peptide_like(f, job.elements, b) else ""
        out.append({"atoms": f, "n": len(f), "formula": form, "ranges": atom_ranges(f), "tag": tag})
    return out


def auto_subsystem(job, bonds=None):
    """Subsystem chosen without user input: the largest bonded fragment that is not water and has no peptide
    backbone (N-C-C=O), taken from the ONIOM high layer when layers are known. Returns (atoms, explanation,
    fragment list); the explanation and the list are printed so the choice can be overridden."""
    n = job.natoms
    scope = [i for i, l in enumerate(job.layers) if l == "H"] if job.layers else list(range(n))
    where = "ONIOM high layer" if job.layers else "structure"
    frs = describe_fragments(job, scope)
    if len(frs) == 1 and not job.layers:
        return np.arange(n), "whole structure (one bonded molecule)", frs
    pick = next((f for f in frs if not f["tag"]), frs[0])
    skipped = [f for f in frs[:frs.index(pick)]]
    why = (f"largest bonded fragment of the {where} that is not protein or water: {pick['formula']}, atoms "
           f"{pick['ranges']}" + (f" (skipped {', '.join(f['formula'] + ' [' + f['tag'] + ']' for f in skipped)})"
                                  if skipped else ""))
    return np.array(pick["atoms"]), why, frs


def rigid_rows(atoms, xyz, masses, n3, rigid_rank=None):
    """B rows of the 3 center-of-mass translations and available principal-axis rotations of `atoms`.
    Rotation rows are scaled by 1 angstrom so all rows have length units; TED does not depend on row scaling."""
    atoms = np.asarray(atoms)
    m = masses[atoms]
    M = m.sum()
    r = xyz[atoms] - np.average(xyz[atoms], axis=0, weights=m)
    if rigid_rank is None:
        rigid_rank = rigid_basis(xyz[atoms], m).shape[1]
    # Rotational-displacement singular values are the square roots of the principal moments.
    # This avoids subtracting nearly equal inertia components near the linear limit.
    rotations = np.cross(np.eye(3)[:, None, :], r[None, :, :])
    weighted = (rotations * np.sqrt(m)[None, :, None]).reshape(3, -1)
    axes, radii, _ = np.linalg.svd(weighted, full_matrices=False)
    rows = []
    labels = ["T_x(S)", "T_y(S)", "T_z(S)"]
    for e in np.eye(3):
        row = np.zeros((n3 // 3, 3))
        row[atoms] = (m / M)[:, None] * e[None, :]
        rows.append(row.reshape(-1))
    for k in range(rigid_rank - 4, -1, -1):
        # Each row returns the infinitesimal rotation angle about its principal axis.
        v = axes[:, k] / radii[k] ** 2
        row = np.zeros((n3 // 3, 3))
        row[atoms] = m[:, None] * np.cross(r, v[None, :]) * (-1.0)
        rows.append(row.reshape(-1) * co.R_REF_BOHR)
        labels.append(f"R_{3 - k}(S)")
    return np.vstack(rows), labels


def _env_group(a, job):
    if job.layers:
        return {"H": "environment: QM layer", "M": "environment: middle layer", "L": "environment: MM layer"}.get(
            job.layers[a], "environment")
    return "environment"


def _independent_environment_rows(rows, n_internal, mode_vectors):
    """Retain all internal rows and pivot the environment rows in the remaining vibrational directions."""
    n_modes = mode_vectors.shape[1]
    amplitudes = rows @ mode_vectors
    if n_internal:
        q, _ = np.linalg.qr(amplitudes[:n_internal].T)
        environment = amplitudes[n_internal:] - (amplitudes[n_internal:] @ q) @ q.T
    else:
        environment = amplitudes
    _, _, pivots = qr(environment.T, mode="economic", pivoting=True)
    pick = np.sort(pivots[:n_modes - n_internal]) + n_internal
    return np.r_[np.arange(n_internal), pick]


def build(job, case, internal, subsystem, mobile=None, user_groups=None, *, subsystem_rigid=None, mode_vectors=None):
    """Assemble the basis. `internal` are the internal coordinates of S (global atom indices)."""
    n = job.natoms
    n3 = 3 * n
    S = np.array(sorted(subsystem), dtype=int)
    E = np.array(sorted(set(range(n)) - set(S.tolist())), dtype=int)
    el = job.elements
    rows = [co.coordinate_row(c, job.xyz_bohr) for c in internal]
    labels = [c.label for c in internal]
    groups = [co.coordinate_class(c, el) for c in internal]
    info = {}
    n_rigid = 0
    if subsystem_rigid is None:
        subsystem_rigid = rigid_basis(job.xyz_bohr[S], job.masses[S])
    bend_rows = [row for row, coord in zip(rows, internal) if co.has_linear_bend(coord)]
    if bend_rows:
        # Near-linear bend axes are held fixed at the reference geometry. Remove the lab-frame
        # rotation component so the internal rows describe only motion relative to the subsystem.
        indices = (3 * S[:, None] + np.arange(3)).ravel()
        weights = np.repeat(np.sqrt(job.masses[S]), 3)
        for row in bend_rows:
            mass_weighted = row[indices] / weights
            row[indices] -= ((mass_weighted @ subsystem_rigid) @ subsystem_rigid.T) * weights
    if case in ("Fprime", "P"):
        R, names = rigid_rows(S, job.xyz_bohr, job.masses, n3, subsystem_rigid.shape[1])
        n_rigid = len(names)
        rows += list(R)
        labels += names
        groups += ["subsystem rigid-body"] * n_rigid
    if case == "isolated":
        if len(E):
            raise ValueError("isolated case requires the subsystem to be the whole structure")
    elif case in ("F", "Fprime"):
        env = E
    elif case == "P":
        mob = np.array(sorted(set(range(n)) if mobile is None else set(mobile)))
        if not set(S.tolist()) <= set(mob.tolist()):
            raise ValueError("the mobile set must contain the whole subsystem")
        env = np.array(sorted(set(mob.tolist()) - set(S.tolist())))
        info["mobile"] = mob.tolist()
    else:
        raise ValueError(f"unknown case {case!r}")
    if case != "isolated":
        for a in env:
            for k, ax in enumerate("xyz"):
                r = np.zeros(n3)
                r[3 * a + k] = 1.0
                rows.append(r)
                labels.append(f"{ax}({el[a]}{a + 1})")
                g = user_groups.get(int(a)) if user_groups else None
                groups.append(g or _env_group(a, job))
    matrix = np.vstack(rows)
    if case == "F" and mode_vectors is not None and len(rows) > mode_vectors.shape[1]:
        keep = _independent_environment_rows(matrix, len(internal), mode_vectors)
        info["omitted_environment_cartesians"] = [labels[i] for i in sorted(set(range(len(labels))) - set(keep))]
        matrix, labels, groups = matrix[keep], [labels[i] for i in keep], [groups[i] for i in keep]
    return Basis(case=case, B=matrix, labels=labels, groups=groups, internal=list(internal),
                 subsystem=S, environment=E, info=info, n_rigid=n_rigid)
