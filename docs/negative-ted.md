# Why TED can be negative

In methanol mode 6 at **1480.46 cm⁻¹**, the C₁–O₅ stretch has a total energy distribution (TED) entry of
**−2.413%**. The stretch has a positive diagonal contribution. The coupling terms assigned to its row are
negative in total and have a larger magnitude. Together, the signed entries for all coordinates still sum to 100%.

## Watch the stretch and bend move together

![Methanol mode 6 animation. The C₁–O₅ bond length and the H₂–C₁–H₃ angle increase together, then decrease together. Dashed outlines show the equilibrium geometry.](images/methanol-mode-6.gif)

[View the still frame](images/methanol-mode-6.png)

The motion follows one PEDRO Cartesian normal-mode eigenvector. The opening frame shows C₁–O₅ extended and
H₂–C₁–H₃ open. Half a cycle later, the bond contracts and the angle closes. Motion is slowed and amplified
for viewing. At the chosen normal-coordinate amplitude of 0.78 bohr·√u, the linearized traces start at
**+0.03270 Å** and **+16.321°**, respectively. They are first-order changes about equilibrium, calculated with
the Wilson B matrix. The outlines mark the equilibrium geometry.

## Where the negative sign comes from

Let $`L_{ik}`$ be the signed displacement of internal coordinate $`i`$ per unit normal coordinate of mode $`k`$.
For a complete independent coordinate basis, the kinetic metric is
$`\mathbf{G}^{-1}=\mathbf{L}^{-\mathsf T}\mathbf{L}^{-1}`$. The part of the kinetic TED assigned to row $`i`$
from coordinate $`j`$ is

```math
K_{ki}^{(j)} = 100\,L_{ik}\,(G^{-1})_{ij}\,L_{jk}.
```

For $`i=j`$, this is the diagonal contribution. For $`i\ne j`$, it is the row's share of the coupling. The other
coordinate receives the same share. In this mode, bond extension and angle opening have the same sign, so
$`L_{ik}L_{jk}>0`$ for the C₁–O₅ stretch and H₂–C₁–H₃ bend. The negative metric element makes the share assigned
to C₁–O₅ **−2.924 percentage points**. The symmetry-related H₂–C₁–H₄ bend gives the same rounded share. Reversing
the phase of the entire mode preserves the displacement product and the assigned share.

| C₁–O₅ row partition | Diagonal (pp) | Sum of assigned couplings (pp) | Signed TED (%) |
| --- | ---: | ---: | ---: |
| Kinetic metric | +4.998 | −7.411 | −2.413 |
| Potential force field | +2.581 | −4.994 | −2.413 |

Each coupling sum includes every partner in the C₁–O₅ row. The diagonal and coupling sums differ between the
two partitions, and the signed row total is the same. The individual shares depend on the chosen coordinates.
See the full derivation in section 4 of
[How PEDRO computes PED and TED](theory.md). Allen, Császár, and Horner discuss negative entries from
off-diagonal terms in equations 30–31 and the accompanying text. [J. Am. Chem. Soc. 114 (1992), 6834–6849](https://doi.org/10.1021/ja00043a032)

## Reproduce the example

This example uses the archived neutral singlet Gaussian 16 calculation at B3LYP/aug-cc-pVQZ with `Opt=Tight` and
`Int=UltraFine`. PEDRO 0.2.0b1 uses the isolated automatic coordinate set `cs-ed80b1245aac6567` and a frequency display
scale of 1.0. Atom numbers follow the Gaussian input. The calculation was made for the repository's comparison
with Jamróz's methanol example. [Gaussian input](../validation/published/jamroz2013_methanol/methanol.gjf) ·
[Gaussian log](../validation/published/jamroz2013_methanol/methanol.log) · [Jamróz, Spectrochim. Acta A 114 (2013), 220–230](https://doi.org/10.1016/j.saa.2013.05.096)

From the repository root, run the installed `pedro` command in PowerShell.

```powershell
pedro analyze .\validation\published\jamroz2013_methanol\methanol.log --case isolated --anharmonic off
```

The resulting `ted_subsystem.csv` contains the signed C₁–O₅ value for mode 6. With PEDRO and Matplotlib installed
in the same Python environment, regenerate the still and the loop in a separate output folder.

```powershell
python .\scripts\make_methanol_mode_animation.py --out-dir .\methanol-animation
```

The renderer uses the same input and eigenvector. [Animation source](../scripts/make_methanol_mode_animation.py)

[Back to the README](../README.md#the-method-in-one-paragraph)
