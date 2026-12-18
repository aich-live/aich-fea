# Formulation references

The direct stiffness formulation follows *Matrix Structural Analysis*, second edition.
All element and solver routines are independently implemented.

- Spatial frame kinematics use a right-handed orthonormal basis and the same direction cosine block
  for translations and rotations at both ends. The transformation follows virtual work,
  with global stiffness TᵀKT and loads Tᵀp. Roll uses the two-dimensional rotation matrix.
- The prismatic element superposes axial EA/L, Saint-Venant torsion GJ/L and two Euler-Bernoulli
  bending planes. Integration of the curvature products of cubic Hermite basis functions gives
  12EI/L³, 6EI/L², 4EI/L and 2EI/L. Positive y slope is rotation about z. Positive z slope is
  negative rotation about y. The default omits shear deformation and warping.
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

## Initial stress and free vibration

The energy formulations follow *Finite Element Procedures*, sections on nonlinear static
analysis and structural dynamics, and *Dynamics of Structures*, sections on modal response.
The eigensolvers use *Numerical Methods for Large Eigenvalue Problems*, second edition,
chapters 4 and 6 on projection and Krylov subspaces, and *The subspace iteration method
– Revisited* (2013). Element coefficients come from polynomial integration. Reference comparisons use
public analysis calls and matching conventions. No reference code is incorporated.

- At each update evaluate tension-positive N = EA(u₂ − u₁)/L from local axial extension.
  Use constant N per element. Integrating N times products of first derivatives of the
  transverse interpolation gives a bending block scaled by N/(30L), with first row
  [36, 3L, −36, 3L] in the positive-slope plane. Linear axial and twist interpolation
  contribute N/L and N(Iy+Iz)/(AL) times the two-node difference matrix.
  Condense releases after summing elastic and geometric stiffness. Recover translations
  using the elastic part of the actions and include the transverse offset times N in
  section moments. Subdivide members to resolve variations in axial force and curvature.
  Loss of positive definiteness is a discrete stability diagnostic. It depends on mesh
  resolution and the pivot threshold.
- The kinetic energy integral uses density times area and products of the interpolation
  functions. Linear axial and torsional blocks use diagonal weights 1/3 and off-diagonal
  weights 1/6, with J/A for torsional inertia by reference convention. Cubic bending
  gives the first row [156, 22L, 54, −13L] scaled by member mass over 420.
  Released coordinates use the static displacement transformation and its transpose.
- Factor K once, sharing the factor with response recovery. Apply K⁻¹M to a fixed-seed
  block and perform two full mass-inner-product orthogonalization passes each sweep. Symmetric plane rotations
  diagonalize the projected inverse. For each of the largest n inverse eigenvalues μ,
  require ‖K⁻¹Mφ − μφ‖₂ ≤ 1e−9 μ‖φ‖₂. Period is 2π√μ. With φᵀMφ = 1,
  participation is φᵀMr for a unit translation vector r over free coordinates. Its square is effective mass.
- Closed-form first bending frequencies use β²√(EI/(ρA))/(2πL²), with β = π for simple
  supports and the first positive root of cos(β)cosh(β) = −1 for a cantilever.

## Constraints, buckling and response spectra

Rigid arm kinematics follow small-rotation virtual work. At offset r the translation
is u + θ × r. Project onto the floor plane for diaphragm ties. Substitution of
u = Tq + u₀ gives TᵀKT and Tᵀ(f − Ku₀). The transpose transfers force and moment
to the retained coordinates. Subdivision restricts each linear load polynomial to
successive clear spans, keeping releases only at the outer faces.

For at least 96 free components before constraint reduction and up to eight requested modes,
retain successive Krylov spaces. Keeping earlier powers lets the projection choose polynomial
combinations to separate clusters instead of relying on decay of a single power. Cache operator
images and extend only the new rows and columns of the projection. Vibration advances a block
of n directions. Buckling advances a single direction until all n residuals pass, then adds a
fresh seed for each remaining chain and rechecks all n pairs in the combined space.
Independent starts allow multiple directions in a repeated eigenspace. Bound storage at
48 directions for vibration and 128 for signed buckling, where negative eigenvalues can
also have large magnitude. For other sizes, rank breakdown or an unsuccessful bounded search,
use inverse subspace iteration with up to 2n+6 starting directions.

For buckling, project −Kg against an elastic-energy orthonormal basis and invert
positive Ritz values. Store paired displacements u and loads p = Ku. For new blocks,
subtract earlier load directions using coefficients uᵀp before solving, then reorthogonalize
both fields together. Check ‖−Kgφ − μKφ‖₂ ≤ 1e−8 μ‖Kφ‖₂.
Apply released-coordinate recovery on both sides of Kg.
The Euler reference is π²EI/(KL)² with K equal to 1 for pinned ends and 0.5 for
fixed ends. A guided column with zero end rotations and free sway has K equal to 1.

Modal loads follow *Dynamics of Structures*, chapters on response spectrum analysis.
Each mass-normalized mode contributes MφΓSa. The equal-damping correlation follows
*A replacement for the SRSS method in seismic analysis* (1981), DOI 10.1002/eqe.4290090207.
For frequency ratio r ≤ 1 and damping ζ the coefficient is
8ζ²(1+r)r^(3/2) / ((1−r²)² + 4ζ²r(1+r)²). CQC takes the square root of the quadratic
form in signed modal responses. SRSS uses identity correlation.

## Shear flexibility and unilateral constraints

See *Theory of Elastic Stability*, second edition, and *Finite Element Procedures*,
chapters on beam elements and nonlinear analysis. The two-field beam follows
*On the correction for shear of the differential equation for transverse
vibrations of prismatic bars* (1921), DOI 10.1080/14786442108636264.
In each plane let t = 12EI/(GAs L²). Divide the bending block by 1+t and
replace rotational coefficients 4 and 2 by 4+t and 2−t. The left force
shape becomes the weighted mean of the cubic and linear shapes with weights
1 and t. Equilibrium and constant end rotation add half the corresponding
force change times length to each slope load. Integrating V/(GAs) adds the
shear displacement. The active set enforces the sign of extension on links
and the complementary reaction and gap conditions on supports.

## Elastic section facts

The small selection in `steel.rs` records individual dimensional and elastic
facts. No database files, table layouts or explanatory text are incorporated.

- W and square HSS use the 16th edition steel construction manual, part 1,
  wide flange and square hollow shape tables. Convert inches by 25.4 exactly.
  Standard pipe dimensions follow B36.10M, standard weight column.
- IPE, HE A, HE B and UPN use EN 10365:2017 series dimensions and the corresponding
  2018 European sections and merchant bars profile tables for section properties.
- Hot finished CHS, RHS and SHS use EN 10210-2:2006, annex B. For both circular
  families calculate A and I by subtracting the inner circle and use J = 2I.
- H uses JIS G 3192 H-section dimensions and section properties for the indicated
  nominal sizes. J is a thin plate estimate Σbt³/3 using the clear web height,
  neglecting fillets. It is approximate.

## Flat four-node surfaces

The MITC4 interpolation follows *A continuum mechanics based four-node shell element for
general nonlinear analysis*, Engineering Computations 1 (1984), 77–88,
[doi:10.1108/eb023562](https://doi.org/10.1108/eb023562). The implementation specializes
the kinematics to a flat midsurface and infinitesimal rotations. Sample each covariant shear
at the two parallel natural edge midpoints, interpolate across the element and apply the
inverse Jacobian. The shear correction is 5/6. A 2×2 integration rule also integrates the
plane-stress membrane, curvature and consistent inertia terms. The drilling penalty is
0.0001 Gt times the difference between normal rotation and in-plane continuum spin in
the generalized stress vector. Rigid spin therefore stores no energy.

The uniformly loaded square coefficients in *Theory of Plates and Shells*, second edition,
are 0.00406 for simple supports and 0.00126 for clamped edges, multiplying pressure times
side length to the fourth power divided by flexural rigidity. Tests use the more precise
0.004062 for simple supports and compare successive refinements independently of table rounding.
Thin-plate coefficients exclude the finite transverse shear compliance in this formulation.

## Building surfaces

- *Beams on Elastic Foundation* (1946), infinite beam with a concentrated force.
  With line modulus k and decay constant b = (k/(4 EI))^(1/4), centre settlement is Pb/(2k).
- *Theory of Elasticity*, third edition (1970), cantilever flexure and circular cylinder
  equilibrium. The rectangular wall check adds shear compliance with factor 5/6.
  The thin ring check uses radial expansion pR²/(Et) at zero Poisson ratio.
- *Theory of Plates and Shells*, second edition (1959), uniformly loaded simply supported
  square plate. The centre displacement coefficient is 0.004062.
- *The Finite Element Method for Solid and Structural Mechanics*, seventh edition (2013),
  virtual work and equivalent nodal loads. Wall cuts sum integrated lower edge actions,
  including drilling couples. Foundation springs use lumped tributary areas.

The Python comparison interface follows the 3.2.0 mesh and helper method signatures.
Grid clipping, periodic connectivity, spring assignment and cut recovery are independent
implementations. No reference implementation code is included.

## Shell initial stress

*Theory of Elastic Stability*, second edition (1961), buckling of rectangular plates.
For transverse displacement w, the initial stress energy per unit area is one half
of grad(w) transposed times the membrane resultant tensor times grad(w). A simply
supported unit square with unit bending rigidity under uniaxial compression has
critical line force 4π². The discrete tangent uses four quadrature points and
the reference surface normal for both equilibrium iterations and mode extraction.
