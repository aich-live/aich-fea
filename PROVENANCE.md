# Formulation references

The direct stiffness formulation follows *Matrix Structural Analysis*, second edition.
All element and solver routines are independently implemented.

- Spatial frame kinematics use a right-handed orthonormal basis and the same direction cosine block
  for translations and rotations at both ends. The transformation follows virtual work,
  with global stiffness TᵀKT and loads Tᵀp. Roll uses the two-dimensional rotation matrix.
- The prismatic element superposes axial EA/L, Saint-Venant torsion GJ/L and two Euler-Bernoulli
  bending planes. Integration of the curvature products of cubic Hermite basis functions gives
  12EI/L³, 6EI/L², 4EI/L and 2EI/L. Positive y slope is rotation about z. Positive z slope is
  negative rotation about y. Shear deformation, warping and geometric stiffness are omitted.
- Consistent loads follow virtual work with linear axial and cubic transverse interpolation.
  For each force component use moments Wj = integral of (x-t)^j q(t) dt up to the cut,
  j from 0 to 3. Point forces contribute P(x-a)^j. Expand around the loaded interval's right
  endpoint and integrate each monomial exactly. At x=L the left transverse shape integrates to
  3W2/L² - 2W3/L³ and its slope shape to W2/L - W3/L².
- Static condensation eliminates each released DOF by a scalar Schur complement on stiffness
  and consistent load. Reverse substitution restores the end displacement. End actions are Kd-p.
- Free-body equilibrium on the left segment gives the negative initial actions minus applied
  resultants, with moments transferred to the cut. Integrate N/EA, Mz/EIz and -My/EIy from
  the initial displacement and slopes. The transverse load correction is W3/(6EI).
- Direct assembly omits fixed rows and columns and adds grounded spring stiffness to the diagonal.
  Reaction recovery sums transformed end actions minus external nodal forces at restraints and
  uses -ku at free spring DOFs. Linear combinations use superposition on the load side.

Sparse elimination follows *Direct Methods for Sparse Linear Systems*, chapters on ordering and
Cholesky factorization. Minimum degree on node blocks connects remaining neighbors into a clique,
breaking ties by input index. The filled graph bounds scalar column storage. Serial left-looking
LDLᵀ avoids square roots, allows pivot diagnostics in original coordinates and reuses both triangular
factors for every case. A pivot at or below 1e-12 times its original diagonal indicates numerical
singularity. Very ill-conditioned but physically stable structures can also meet this criterion.

Determinism relies on fixed accumulation order, binary64 arithmetic, pure software trigonometry
and no parallel reductions. The digest test uses FNV-1a over round-trip JSON bytes.
