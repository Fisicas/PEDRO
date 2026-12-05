# Linear-molecule regression Hessians

These are unmodified Cartesian `.hess` files from ORCA 6.1.1 for isolated, neutral singlet molecules. Each job optimized the Cartesian geometry with symmetry enabled and then calculated an analytic harmonic Hessian. ORCA reported converged optimizations, five zero rigid-body frequencies, and normal termination. The raw Hessians use hartree/bohr², coordinates use bohr, and masses use the standard atomic weights written by ORCA. The positive frequencies below are unscaled and rounded to 0.01 cm⁻¹ from the ORCA output. They are regression reference values for the stated calculations.

| Fixture | Geometry | ORCA wavenumbers (cm⁻¹) |
| --- | --- | --- |
| `co2.hess` | O–C–O, D∞h | 676.65, 676.65, 1371.20, 2408.57 |
| `hcn.hess` | H–C–N, C∞v | 871.44, 871.44, 2439.57, 3629.36 |
| `acetylene.hess` | H–C–C–H, D∞h | 826.69, 826.69, 865.77, 865.77, 2221.03, 3562.12, 3672.85 |

`co2.hess` is a byte-for-byte copy of the original project `PEDRO_CO2_2026-12-05_v01/co2_sym.hess`. The new HCN and acetylene inputs, complete ORCA output, and original Hessians are in the workspace run directory `PEDRO_linear_fixtures_2026-12-05_v01/`. The input decks are reproduced below for use with the fixtures.

## ORCA input decks

**CO₂**

```text
! B3LYP def2-TZVP NORI VeryTightSCF COpt VeryTightOpt Freq DEFGRID3 UseSym
* xyz 0 1
O    0.000000    0.000000   -1.160000
C    0.000000    0.000000    0.000000
O    0.000000    0.000000    1.160000
*
```

**HCN**

```text
! HF def2-SVP NORI COpt TightOpt TightSCF Freq UseSym
* xyz 0 1
 H  0.000000  0.000000  -1.060000
 C  0.000000  0.000000   0.000000
 N  0.000000  0.000000   1.150000
*
```

**Acetylene**

```text
! HF def2-SVP NORI COpt TightOpt TightSCF Freq UseSym
* xyz 0 1
 H  0.000000  0.000000  -1.660000
 C  0.000000  0.000000  -0.600000
 C  0.000000  0.000000   0.600000
 H  0.000000  0.000000   1.660000
*
```

## SHA-256

```text
e6d386ce412fbe16e42f0ccebc5867e91e92f3efec808c98c47d86b5bab5fabd  co2.hess
4398489973f21ba33f02c58c39fc9fb17df33792162516d44f4d4f87dcda1a08  hcn.hess
028471477c0d9eeec4100a7d0f4ff342d0adb61c143d1ce9e928831bc9ffc831  acetylene.hess
```
