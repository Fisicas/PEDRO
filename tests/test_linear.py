"""Linear molecules and locally linear angles in PEDRO's normal workflow."""

from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import null_space
from scipy.spatial.transform import Rotation

import pedro
from pedro import coordinates as co, harmonic
from pedro.constants import ANG_TO_BOHR

from conftest import make_job


DATA = Path(__file__).parent / "data" / "linear"


def _bend_mask(result):
    return np.array([coord.kind.startswith("linear_bend_") for coord in result.basis.internal])


@pytest.mark.parametrize("name,n_modes,n_bends", [("co2", 4, 2), ("hcn", 4, 2), ("acetylene", 7, 4)])
def test_linear_orca_hessians(name, n_modes, n_bends):
    path = DATA / f"{name}.hess"
    result = pedro.analyze(path)
    modes = result.modes
    assert result.basis.case == "isolated"
    assert modes.n_rigid == 5
    assert modes.n == len(result.job.printed_freqs) == n_modes
    assert modes.n_imaginary == 0
    assert result.ted.shape == (n_modes, n_modes)
    assert result.checks["condition_L"] < 10
    np.testing.assert_allclose(modes.freqs, result.job.printed_freqs, atol=0.001, rtol=0)
    np.testing.assert_allclose(result.ted.sum(axis=0), 100, atol=1e-9, rtol=0)
    np.testing.assert_allclose(result.ted.sum(axis=1), 100, atol=1e-9, rtol=0)

    bends = _bend_mask(result)
    assert bends.sum() == n_bends
    totals = result.ted[:, bends].sum(axis=1)
    np.testing.assert_allclose(totals[:n_bends], 100, atol=1e-6, rtol=0)
    np.testing.assert_allclose(totals[n_bends:], 0, atol=1e-6, rtol=0)
    pair_frequencies = modes.freqs[:n_bends].reshape(-1, 2)
    assert np.all(np.diff(pair_frequencies, axis=1) < 0.001)
    pair_clusters = result.cluster_id[:n_bends].reshape(-1, 2)
    assert np.all(pair_clusters[:, 0] == pair_clusters[:, 1])
    assert len(np.unique(pair_clusters)) == n_bends // 2


def test_exact_co2_fixture_and_standard_exports(tmp_path):
    path = DATA / "co2.hess"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "e6d386ce412fbe16e42f0ccebc5867e91e92f3efec808c98c47d86b5bab5fabd"
    )
    result = pedro.analyze(path)
    out = result.write(tmp_path / "results")
    assert not (out / "coordinates.dd2").exists()
    assert not (out / "ped_veda_compatible.csv").exists()
    for name in ("coordinates.json", "modes.csv", "ted_subsystem.csv", "summary.txt", "report.html", "manifest.json"):
        assert (out / name).stat().st_size > 0
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["checks"]["n_modes"] == 4
    assert manifest["checks"]["n_rigid_removed"] == 5
    options = pedro.Options(coords=str(out / "coordinates.json"))
    imported = pedro.analyze(path, options)
    np.testing.assert_allclose(imported.ted, result.ted, atol=1e-9, rtol=0)


def test_legacy_sibling_dd2_does_not_prevent_automatic_linear_analysis(tmp_path):
    path = tmp_path / "co2.hess"
    path.write_bytes((DATA / "co2.hess").read_bytes())
    job = pedro.load(path)
    primitives = [co.Primitive("stretch", (0, 1)), co.Primitive("stretch", (1, 2)),
                  co.Primitive("bend", (0, 1, 2))]
    legacy = [co.Coordinate(p.label(job.elements), p.kind, [(p, 1.0)]) for p in primitives]
    dd2 = path.with_suffix(".dd2")
    co.export_dd2(legacy, job.elements, job.xyz_bohr, dd2)
    automatic = pedro.analyze(path)
    assert automatic.modes.n == 4
    assert Path(automatic.coord_report["ignored_dd2"]) == dd2
    with pytest.raises(ValueError, match="DD2|dd2"):
        pedro.analyze(path, pedro.Options(coords=str(dd2)))


def test_linear_coordinate_json_reuse_after_rigid_rotation_and_reordering(tmp_path):
    path = DATA / "acetylene.hess"
    original = pedro.analyze(path)
    output = original.write(tmp_path / "results")
    job = original.job
    rot = Rotation.from_rotvec([0.4, 1.1, -0.6]).as_matrix()
    order = np.array([0, 2, 1, 3])
    cart_transform = np.kron(np.eye(job.natoms)[order], rot)
    rotated = replace(job, source="rotated_acetylene.hess", elements=[job.elements[i] for i in order],
                      masses=job.masses[order], xyz_bohr=job.xyz_bohr[order] @ rot.T + [1., 4., -3.],
                      hessian=cart_transform @ job.hessian @ cart_transform.T, dipole_derivatives=None)
    options = pedro.Options(coords=str(output / "coordinates.json"), coords_molecule=str(path))
    imported = pedro.analyze(rotated, options)
    assert imported.coord_report["transfer"] is not None
    for coordinate in imported.basis.internal:
        primitive = coordinate.components[0][0]
        assert coordinate.label == primitive.label(rotated.elements)
    np.testing.assert_allclose(imported.modes.freqs, original.modes.freqs, atol=1e-9, rtol=0)
    # The arbitrary transverse directions can rotate within a degenerate pair.
    np.testing.assert_allclose(imported.ted[:, _bend_mask(imported)].sum(axis=1),
                               original.ted[:, _bend_mask(original)].sum(axis=1), atol=1e-8, rtol=0)


def test_isotope_mass_change_preserves_linear_bending_pair():
    path = DATA / "co2.hess"
    original = pedro.analyze(path)
    substituted = pedro.analyze(path, pedro.Options(mass_overrides={0: 17.9991596}))
    assert substituted.job.masses[0] == 17.9991596
    assert substituted.modes.n_rigid == 5
    assert substituted.modes.n == 4
    assert substituted.modes.freqs[0] < original.modes.freqs[0]
    assert abs(substituted.modes.freqs[1] - substituted.modes.freqs[0]) < 0.001
    np.testing.assert_allclose(substituted.ted[:2, _bend_mask(substituted)].sum(axis=1), 100, atol=1e-6, rtol=0)


def _synthetic_job(elements, xyz_angstrom):
    xyz = np.asarray(xyz_angstrom) * ANG_TO_BOHR
    job = make_job(elements, xyz, np.zeros((xyz.size, xyz.size)))
    vibrational = null_space(harmonic.rigid_basis(xyz, job.masses).T)
    hessian_mw = (vibrational * np.linspace(0.01, 0.05, vibrational.shape[1])) @ vibrational.T
    root_mass = np.repeat(np.sqrt(job.masses), 3)
    return replace(job, hessian=hessian_mw * np.outer(root_mass, root_mass))


@pytest.mark.parametrize("angle,n_bend_candidates,n_selected_bends,n_rigid", [
    (174.9, 0, 0, 6), (175.0, 2, 1, 6), (175.1, 2, 1, 6), (179.9, 2, 1, 6), (180.0, 2, 2, 5),
])
def test_linear_bend_threshold_is_distinct_from_molecular_linearity(angle, n_bend_candidates, n_selected_bends, n_rigid):
    theta = np.deg2rad(angle)
    job = _synthetic_job(["H", "C", "H"], [[1.09, 0, 0], [0, 0, 0], [1.09*np.cos(theta), 1.09*np.sin(theta), 0]])
    candidates = co.primitive_candidates(job.elements, job.xyz_bohr, [(0, 1), (1, 2)])
    bends = [p for p in candidates if p.kind.startswith("linear_bend_")]
    assert len(bends) == n_bend_candidates
    for bend in bends:
        np.testing.assert_allclose(co.b_row(bend, job.xyz_bohr), co.b_row_numeric(bend, job.xyz_bohr, 1e-6),
                                   atol=1e-9, rtol=0)
    result = pedro.analyze(job)
    assert result.modes.n_rigid == n_rigid
    assert result.modes.n == 9 - n_rigid
    assert _bend_mask(result).sum() == n_selected_bends


def test_nonlinear_molecule_with_linear_segment():
    # Acetonitrile geometry with a synthetic positive vibrational Hessian.
    methyl_h = [[0.99*np.cos(phi), 0.99*np.sin(phi), -0.37] for phi in np.arange(3) * (2 * np.pi / 3)]
    job = _synthetic_job(["C", "C", "N", "H", "H", "H"], [[0, 0, 0], [0, 0, 1.46], [0, 0, 2.62], *methyl_h])
    result = pedro.analyze(job)
    assert result.modes.n_rigid == 6
    assert result.modes.n == 12
    assert _bend_mask(result).sum() == 2
    np.testing.assert_allclose(result.ted.sum(axis=1), 100, atol=1e-9, rtol=0)


def test_report_flags_upstream_mode_count_mismatch_for_near_linear_geometry(tmp_path):
    job = _synthetic_job(["O", "C", "O"], [[-1.16, 0, 0], [0, 0, 0], [1.16, 0.01, 0]])
    # Mimic an upstream program that treated this slightly bent geometry as linear.
    job = replace(job, printed_freqs=np.array([600., 600., 1400., 2400.]))
    result = pedro.analyze(job)
    comparison = result.checks["reconstruction"]
    assert comparison["n_computed"] == 3
    assert comparison["n_printed"] == 4
    output = result.write(tmp_path / "results")
    summary = (output / "summary.txt").read_text(encoding="utf-8")
    assert "Frequency count differs (PEDRO 3, input 4)" in summary
    assert "max |PEDRO - printed| frequency" not in summary


def test_torsion_spans_linear_segment_with_off_axis_ends():
    job = _synthetic_job(["C"] * 5, [[1.4, 0, -1.9], [0, 0, -1.3], [0, 0, 0],
                                     [0, 0, 1.3], [0, 1.4, 1.9]])
    result = pedro.analyze(job)
    assert result.modes.n == 9
    torsions = [p.atoms for c in result.basis.internal for p, _ in c.components if p.kind == "torsion"]
    assert torsions in ([(0, 1, 3, 4)], [(4, 3, 1, 0)])
    np.testing.assert_allclose(result.ted.sum(axis=1), 100, atol=1e-9, rtol=0)


def test_diatomic_has_one_stretch_and_no_bend():
    job = _synthetic_job(["N", "N"], [[0, 0, 0], [0, 0, 1.10]])
    result = pedro.analyze(job)
    assert result.modes.n_rigid == 5
    assert result.modes.n == 1
    assert result.basis.internal[0].kind == "stretch"
    np.testing.assert_allclose(result.ted, [[100.0]], atol=1e-9, rtol=0)


@pytest.mark.parametrize("case,n_modes", [("F", 6), ("Fprime", 12), ("P", 9)])
def test_linear_subsystem_with_nonlinear_environment(case, n_modes):
    job = _synthetic_job(["O", "C", "O", "Ar"], [[0, 0, -1.16], [0, 0, 0], [0, 0, 1.16], [2, 2, 1]])
    result = pedro.analyze(job, pedro.Options(case=case, subsystem=[0, 1, 2], screen=False))
    assert result.ted.shape == (n_modes, n_modes)
    assert result.basis.n_internal == 4
    assert _bend_mask(result).sum() == 2
    np.testing.assert_allclose(result.ted.sum(axis=1), 100, atol=1e-9, rtol=0)
    if case != "F":
        assert result.checks["identity_max_dev_pp"] < 1e-8
