"""Coordinates, layer labels and harmonic modes for the desktop viewer."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from itertools import pairwise
from typing import TYPE_CHECKING

import numpy as np
from scipy.sparse import csr_matrix

from ..constants import BOHR_TO_ANG
from ..coordinates import LINEAR_BENDS, Primitive, b_row, infer_bonds, primitive_candidates

if TYPE_CHECKING:
    from ..pipeline import Result


@dataclass(frozen=True)
class VibrationData:
    xyz_angstrom: np.ndarray
    elements: tuple[str, ...]
    bonds: np.ndarray                    # zero-based pairs from the equilibrium geometry
    bond_source: str
    layers: tuple[str, ...] | None        # H/M/L/? in calculation atom order
    layer_source: str
    mobile_mask: np.ndarray              # atoms included in the PEDRO eigensystem
    input_frozen_mask: np.ndarray        # reported input flags, independent of the eigensystem
    freqs: np.ndarray
    scaled: np.ndarray
    ir_km_mol: np.ndarray | None
    _cartesian_modes: np.ndarray         # (3 * n_atoms, n_modes), already unweighted

    @classmethod
    def from_result(cls, result: Result) -> VibrationData:
        job, modes = result.job, result.modes
        layers = None
        layer_source = "No complete ONIOM layer metadata available"
        if job.layers is not None and len(job.layers) == job.natoms:
            layers = tuple(layer if layer in ("H", "M", "L") else "?" for layer in job.layers)
            layer_source = {
                "gaussian_log": "ONIOM layers from the Gaussian input echo",
                "fchk": "ONIOM layers from the formatted checkpoint or matching log",
            }.get(job.kind, "ONIOM layers from calculation metadata")

        mobile_mask = np.ones(job.natoms, dtype=bool)
        if modes.mobile is not None:
            mobile_mask.fill(False)
            mobile_mask[modes.mobile] = True
        input_frozen_mask = np.zeros(job.natoms, dtype=bool)
        input_frozen_mask[job.frozen] = True

        return cls(
            xyz_angstrom=job.xyz_bohr * BOHR_TO_ANG,
            elements=tuple(job.elements),
            bonds=np.asarray(infer_bonds(job.elements, job.xyz_bohr), dtype=int).reshape(-1, 2),
            bond_source="Bonds inferred from equilibrium distances and covalent radii",
            layers=layers,
            layer_source=layer_source,
            mobile_mask=mobile_mask,
            input_frozen_mask=input_frozen_mask,
            freqs=modes.freqs,
            scaled=result.scaled,
            ir_km_mol=modes.ir_km_mol,
            _cartesian_modes=modes.Lx,
        )

    def displacement(self, mode: int) -> np.ndarray:
        """Cartesian derivative ∂r/∂Q in u⁻½ for a zero-based PEDRO mode index.

        The returned column is a copy in the geometry frame and includes the full atom list.
        Apply a single display scale so atoms retain their relative displacement magnitudes
        and directions.
        """
        return self._cartesian_modes[:, mode].reshape(-1, 3).copy()

    @cached_property
    def _bond_deformation(self):
        """Sparse unit gradients of local coordinates and their displayed bond indices."""
        xyz = self.xyz_angstrom
        lengths = np.linalg.norm(xyz[self.bonds[:, 1]] - xyz[self.bonds[:, 0]], axis=1)
        bond_lookup = {tuple(self.bonds[i]): i for i in np.flatnonzero(lengths > 1e-8)}
        primitives = primitive_candidates(self.elements, xyz, list(bond_lookup))
        coefficients, rows, columns = [], [], []
        primitive_ids, bond_ids = [], []
        for idx, primitive in enumerate(primitives):
            atoms = np.asarray(primitive.atoms)
            points = xyz[atoms]
            local = Primitive(primitive.kind, tuple(range(len(atoms))), primitive.axis)
            gradient = b_row(local, points)
            if primitive.kind in LINEAR_BENDS:
                # Fixed transverse axes can retain a rotation component near 180 degrees.
                centered = points - points.mean(axis=0)
                rotations = np.cross(np.eye(3)[:, None, :], centered).reshape(3, -1).T
                gradient -= rotations @ np.linalg.lstsq(rotations, gradient, rcond=1e-10)[0]
            norm = np.linalg.norm(gradient)
            if not np.isfinite(norm) or norm <= 1e-12:
                continue
            coefficients.extend(gradient / norm)
            rows.extend([idx] * gradient.size)
            columns.extend((3 * atoms[:, None] + np.arange(3)).ravel())
            for a, b in _primitive_bonds(primitive, bond_lookup):
                pair = (min(a, b), max(a, b))
                if pair in bond_lookup:
                    primitive_ids.append(idx)
                    bond_ids.append(bond_lookup[pair])
        gradients = csr_matrix((coefficients, (rows, columns)), shape=(len(primitives), xyz.size))
        return gradients, np.asarray(primitive_ids, dtype=np.intp), np.asarray(bond_ids, dtype=np.intp)

    def bond_highlights(self, mode: int) -> np.ndarray:
        """Return up to six displayed bonds involved in the strongest local deformation."""
        gradients, primitive_ids, bond_ids = self._bond_deformation
        vector = self._cartesian_modes[:, mode]
        if not bond_ids.size or not np.isfinite(vector).all():
            return self.bonds[:0]
        # Unit gradients express stretches and angles on the same Cartesian displacement scale.
        # Use the strongest associated projection per bond to avoid counting redundant angles.
        deformation = np.abs(gradients @ vector)
        scores = np.zeros(len(self.bonds))
        np.maximum.at(scores, bond_ids, deformation[primitive_ids])
        peak = scores.max()
        if peak <= 1e-8 * np.linalg.norm(vector):
            return self.bonds[:0]
        ranked = np.argsort(-scores, kind="stable")
        return self.bonds[ranked[scores[ranked] >= 0.4 * peak][:6]]


def _primitive_bonds(primitive, bond_lookup):
    atoms = primitive.atoms
    if primitive.kind == "oop":
        return ((atoms[-1], atom) for atom in atoms[:-1])
    if primitive.kind == "torsion":
        center = tuple(sorted(atoms[1:3]))
        if center in bond_lookup:
            return (center,)
    return pairwise(atoms)
