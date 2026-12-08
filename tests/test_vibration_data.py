from dataclasses import replace

import numpy as np
import pytest

from pedro.constants import BOHR_TO_ANG
from pedro.gui.vibration_data import VibrationData
from pedro.pipeline import Options, analyze


@pytest.mark.parametrize("case", ["F", "P"])
def test_viewer_preserves_full_atom_order_and_cartesian_modes(embedded, case):
    job, _ = embedded
    job.layers = ["H", "H", "H", "M", "L", "L"]
    job.frozen = [2, 5]
    result = analyze(job, Options(case=case, subsystem=[0, 1, 2], mobile=[4], scale=0.97, screen=False))
    view = VibrationData.from_result(result)

    assert view.elements == tuple(job.elements)
    assert view.layers == ("H", "H", "H", "M", "L", "L")
    np.testing.assert_allclose(view.xyz_angstrom, job.xyz_bohr * BOHR_TO_ANG)
    np.testing.assert_array_equal(view.bonds, [[0, 1], [0, 2]])
    np.testing.assert_array_equal(view.input_frozen_mask, [False, False, True, False, False, True])
    np.testing.assert_array_equal(view.freqs, result.modes.freqs)
    np.testing.assert_allclose(view.scaled, view.freqs * 0.97)
    assert view.ir_km_mol is None

    # Read every mode from the same Cartesian columns used for PEDRO's analysis.
    displayed = np.stack([view.displacement(k) for k in range(len(view.freqs))], axis=-1)
    expected = result.modes.Lq.reshape(job.natoms, 3, -1) / np.sqrt(job.masses[:, None, None])
    np.testing.assert_allclose(displayed, expected)
    if case == "P":
        np.testing.assert_array_equal(view.mobile_mask, [True, True, True, False, True, False])
        np.testing.assert_array_equal(displayed[~view.mobile_mask], 0)
    else:
        assert np.all(view.mobile_mask)
        assert np.linalg.norm(displayed[3:]) > 0


def test_unlayered_molecule_does_not_gain_oniom_labels(water):
    job, _, _ = water
    result = analyze(job, Options(screen=False))
    view = VibrationData.from_result(result)

    assert view.layers is None
    assert "inferred" in view.bond_source
    np.testing.assert_array_equal(view.ir_km_mol, result.modes.ir_km_mol)


@pytest.mark.parametrize("offset", [0.0, 0.02])
def test_bond_glow_captures_a_linear_bend_and_excludes_rigid_motion(water, offset):
    job, _, _ = water
    view = VibrationData.from_result(analyze(job, Options(screen=False)))
    xyz = np.array([[0., 0., 0.], [-1., 0., 0.], [1., offset, 0.]])
    bend = np.array([[0., -2., 0.], [0., 1., 0.], [0., 1., 0.]])
    rigid_motion = np.cross([0.6, -0.1, 0.8], xyz) + np.array([1., -1., 0.5])
    view = replace(view, xyz_angstrom=xyz,
                   _cartesian_modes=np.column_stack([bend.ravel(), rigid_motion.ravel()]))

    assert {tuple(pair) for pair in view.bond_highlights(0)} == {(0, 1), (0, 2)}
    assert view.bond_highlights(1).shape == (0, 2)


def test_bond_glow_marks_the_axis_of_a_pure_torsion(water):
    job, _, _ = water
    view = VibrationData.from_result(analyze(job, Options(screen=False)))
    xyz = np.array([[0., 1., 0.], [0., 0., 0.], [1., 0., 0.], [1., -1., 0.]])
    torsion = np.zeros((4, 3))
    torsion[0, 2] = 1.0
    view = replace(view, xyz_angstrom=xyz, elements=("C",) * 4,
                   bonds=np.array([[0, 1], [1, 2], [2, 3]]), _cartesian_modes=torsion.reshape(-1, 1))

    np.testing.assert_array_equal(view.bond_highlights(0), [[1, 2]])
    no_bonds = replace(view, bonds=np.empty((0, 2), dtype=int))
    assert no_bonds.bond_highlights(0).shape == (0, 2)
