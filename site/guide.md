# Guide

## Assemble a model

Start with joint coordinates. Connect nodes by zero-based index. Assign a material and a
section to each member. The local x axis runs from the first joint to the second.
Restrain the supports in global coordinates. The six entries represent X, Y, Z, RX, RY, RZ.

## Choose units

Use N, mm and seconds with moduli in N/mm² and mass in tonnes. Enter moments in N·mm.
Rotations use radians. Convert catalog properties before mixing them with metre-based geometry.

## Select an analysis

Start with linear direct stiffness. Axial and torsional stiffness scale with EA/L and GJ/L.
Euler–Bernoulli bending uses the second moment about the bending axis.
Use P–Δ to account for axial forces acting through displaced geometry.
For dynamics supply mass and request modes before interpreting spectrum peaks.

Check the reaction sum against applied loads. Read member actions in local axes.
The methods describe structural response without prescribing design loads or a design code.

[API and formulation sources](./api.md) · [Validation](./validation.md) · [Changelog](./changelog.md)
