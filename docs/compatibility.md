# Structural interface compatibility with 3.2.0

**127 of 136 tests passed (93.38%)**, up from 47 (34.56%) on the initial wheel.
Run `python tools/parity/upstream.py` with the installed wheel, pytest and PyNiteFEA 3.2.0.
The source repository had no 3.2.0 tag. The runner downloads 30 test modules from release
commit `601eabc8c2e0d861e3dcede2e99c00e6a2793ab4` and verifies each SHA-256 before import.
It redirects FEModel3D imports, omits three graphics and reporting modules and removes
renderer operations and GUI backend selection. Structural assertions remain unchanged.
The denominator counts collected tests once, excluding nested subtests. It includes 19
material, section and combination helper tests plus one direct reference solver test.
Excluding those entire groups gives 107/116 (92.24%). Failures remain visible to pytest.

## Differences observed

- Three second-order column cases cross the unbraced weak-axis critical load. With the
  supplied properties, π²EI/(KL)² gives 130.3 for pinned ends and 32.6 for a cantilever.
  The second load steps apply 150 and 100 respectively. The tangent loses positive
  definiteness. `test_weak_axis_buckling` independently checks both limits and rejection.
- One spatial frame fails the rotational pivot check at E. The reference accepts it.
- Three shell comparisons miss tolerance. They cover two cylinder moment tests and the
  coarse clamped plate deflection under a central concentrated load. The two surface
  types share a transverse shear formulation. Coarse thin plates can be excessively stiff.
- Both plastic pushover tests require an unsupported constitutive model.

## Analysis notes

Static methods filter combinations by tag intersection. Both sparse settings use native
factorization. Logging prints selected cases and statics prints six global totals per case.
Stability diagnostics identify failed pivots. Disabling diagnostics keeps solver errors.
An unloaded free surface uses a temporary reference vertex and warns when checks are active.
Second-order facade analysis uses one tangent update. Direct model edits do not rebuild
diaphragms or generated query ranges. Surface vectors use global axes and tensors return
XX, YY and XY projections. Plate coordinates are dimensional and quad coordinates natural.

## Public API inventory

Each group covers public methods, properties and public fields initialized by the 3.2.0
constructors. Inherited entries apply unless overridden. PhysMember inherits Member3D.
Rectangle, annulus, cylinder and ring meshes inherit Mesh. FrustrumMesh inherits AnnulusMesh.
MatFoundation uses the rectangle interface in the reference. Unsupported concrete classes
also lack inherited operations. Supported denotes an implemented operation on the stated
model domain. It does not guarantee agreement on every input.

### FEModel3D

| Status | API | Notes |
| --- | --- | --- |
| Supported | `load_cases`, `add_node`, `add_material` |  |
| Supported | `add_section`, `add_spring`, `add_member` |  |
| Supported | `add_plate`, `add_quad`, `add_rectangle_mesh` |  |
| Supported | `add_shear_wall`, `add_mat_foundation`, `delete_spring` |  |
| Supported | `delete_member`, `def_support`, `def_support_spring` |  |
| Supported | `def_node_disp`, `def_releases`, `add_load_combo` |  |
| Supported | `add_node_load`, `add_member_pt_load`, `add_member_dist_load` |  |
| Supported | `add_member_self_weight`, `add_plate_surface_pressure`, `add_quad_surface_pressure` |  |
| Supported | `D`, `unique_name`, `orphaned_nodes` |  |
| Supported | `load_combos`, `mats`, `nodes` |  |
| Supported | `plates`, `quads`, `shear_walls` |  |
| Supported | `solution`, `springs` |  |
| Differs | `analyze_linear`, `analyze`, `analyze_PDelta` | Native sparse solver. See notes. |
| Differs | `analyze_modal` | Applied masses lumped at nodes. Self weight uses consistent inertia. |
| Differs | `add_steel_section` | Elastic properties only. |
| Differs | `add_annulus_mesh`, `add_cylinder_mesh` | Native subdivision and numbering. |
| Differs | `delete_loads` | Clears direct loads. Generated helper loads have separate state. |
| Differs | `merge_duplicate_nodes`, `delete_node`, `delete_mesh` | Direct connectivity edits only. |
| Differs | `Ke` | Frame matrices only. Sparse export needs scipy. |
| Differs | `members` | Also includes springs. |
| Differs | `meshes` | Generated helper registry differs. |
| Differs | `materials`, `sections` | Mapping-backed elastic properties. |
| Differs | `add_frustrum_mesh` | Constant circumferential count. |
| Out of scope | `plot_pushover_trace` |  |
| Unsupported | `Kg`, `Km`, `M` |  |
| Unsupported | `FER`, `P`, `get_pushover_trace` |  |
| Unsupported | `analyze_pushover`, `rename` |  |

### Node3D

| Status | API | Notes |
| --- | --- | --- |
| Supported | `distance`, `DX`, `DY` |  |
| Supported | `DZ`, `EnforcedDX`, `EnforcedDY` |  |
| Supported | `EnforcedDZ`, `EnforcedRX`, `EnforcedRY` |  |
| Supported | `EnforcedRZ`, `ID`, `NodeLoads` |  |
| Supported | `RX`, `RY`, `RZ` |  |
| Supported | `RxnFX`, `RxnFY`, `RxnFZ` |  |
| Supported | `RxnMX`, `RxnMY`, `RxnMZ` |  |
| Supported | `X`, `Y`, `Z` |  |
| Supported | `contour`, `model`, `name` |  |
| Differs | `spring_DX`, `spring_DY`, `spring_DZ` | Read via support definitions. |
| Differs | `spring_RX`, `spring_RY`, `spring_RZ` |  |
| Differs | `support_DX`, `support_DY`, `support_DZ` |  |
| Differs | `support_RX`, `support_RY`, `support_RZ` |  |
| Unsupported | `M` |  |

### Member3D

| Status | API | Notes |
| --- | --- | --- |
| Supported | `L`, `d`, `T` |  |
| Supported | `Ke`, `D`, `shear` |  |
| Supported | `max_shear`, `min_shear`, `shear_array` |  |
| Supported | `moment`, `max_moment`, `min_moment` |  |
| Supported | `moment_array`, `torque`, `max_torque` |  |
| Supported | `min_torque`, `torque_array`, `axial` |  |
| Supported | `max_axial`, `min_axial`, `axial_array` |  |
| Supported | `deflection`, `deflection_array`, `rel_deflection` |  |
| Supported | `rel_deflection_array`, `DistLoads`, `ID` |  |
| Supported | `PtLoads`, `Releases`, `comp_only` |  |
| Supported | `i_node`, `j_node`, `model` |  |
| Supported | `name`, `tension_only`, `rotation` |  |
| Supported | `ke`, `f` | `f` raises on a split physical member; use its sub-members. |
| Differs | `max_deflection`, `min_deflection` | 100 stations per span. |
| Differs | `active` | Subspan activation recovered separately. |
| Differs | `material`, `section` | Mapping-backed properties. |
| Out of scope | `plot_shear`, `plot_moment`, `plot_torque` |  |
| Out of scope | `plot_axial`, `plot_deflection`, `plot_rel_deflection` |  |
| Unsupported | `kg`, `km` |  |
| Unsupported | `consistent_m`, `lumped_m`, `m` |  |
| Unsupported | `M`, `lamb`, `fer` |  |
| Unsupported | `Kg`, `Km` |  |
| Unsupported | `F`, `FER`, `SegmentsX` |  |
| Unsupported | `SegmentsY`, `SegmentsZ`, `df_nonlin` |  |
| Unsupported | `f_nonlin`, `i_reversal`, `j_reversal` |  |

### PhysMember

| Status | API | Notes |
| --- | --- | --- |
| Supported | `shear`, `max_shear`, `min_shear` |  |
| Supported | `shear_array`, `moment`, `max_moment` |  |
| Supported | `min_moment`, `moment_array`, `torque` |  |
| Supported | `max_torque`, `min_torque`, `torque_array` |  |
| Supported | `axial`, `max_axial`, `min_axial` |  |
| Supported | `axial_array`, `deflection`, `rel_deflection` |  |
| Supported | `deflection_array`, `find_member` |  |
| Differs | `max_deflection`, `min_deflection` | 100 stations per span. |
| Differs | `sub_members` | Single spans reference the parent. |
| Out of scope | `plot_shear`, `plot_moment`, `plot_torque` |  |
| Out of scope | `plot_axial`, `plot_deflection` |  |
| Unsupported | `descritize` |  |

### Spring3D

| Status | API | Notes |
| --- | --- | --- |
| Supported | `L`, `d`, `T` |  |
| Supported | `Ke`, `D`, `axial` |  |
| Supported | `ID`, `active`, `comp_only` |  |
| Supported | `i_node`, `j_node`, `ks` |  |
| Supported | `load_combos`, `name`, `tension_only` |  |
| Unsupported | `ke`, `f`, `F` |  |

### Quad3D

| Status | API | Notes |
| --- | --- | --- |
| Supported | `d`, `D`, `T` |  |
| Supported | `E`, `ID`, `i_node` |  |
| Supported | `j_node`, `kx_mod`, `ky_mod` |  |
| Supported | `m_node`, `model`, `n_node` |  |
| Supported | `name`, `nu`, `pressures` |  |
| Supported | `t`, `type` |  |
| Differs | `shear`, `moment`, `membrane` | Bilinear interpolation. See notes. |
| Unsupported | `L_k`, `dir_cos`, `phi_k` |  |
| Unsupported | `N_i`, `P_k`, `Co` |  |
| Unsupported | `J`, `N_gamma`, `A_gamma` |  |
| Unsupported | `A_u`, `A_Delta_inv_DKMQ`, `A_phi_Delta` |  |
| Unsupported | `B_b_beta`, `B_b_Delta_beta`, `B_b` |  |
| Unsupported | `B_s`, `B_s_gamma`, `B_m` |  |
| Unsupported | `Hb`, `Hs`, `Cm` |  |
| Unsupported | `ke_b`, `ke_m`, `ke` |  |
| Unsupported | `f`, `fer`, `F` |  |
| Unsupported | `Ke`, `FER` |  |

### Plate3D

| Status | API | Notes |
| --- | --- | --- |
| Supported | `width`, `height`, `d` |  |
| Supported | `D`, `T`, `E` |  |
| Supported | `ID`, `i_node`, `j_node` |  |
| Supported | `kx_mod`, `ky_mod`, `m_node` |  |
| Supported | `model`, `n_node`, `name` |  |
| Supported | `nu`, `pressures`, `t` |  |
| Supported | `type` |  |
| Differs | `moment`, `shear`, `membrane` | Bilinear interpolation. See notes. |
| Unsupported | `Dm`, `Db`, `J` |  |
| Unsupported | `B_m`, `ke`, `ke_m` |  |
| Unsupported | `ke_b`, `f`, `fer` |  |
| Unsupported | `F`, `Ke`, `FER` |  |

### Mesh

| Status | API | Notes |
| --- | --- | --- |
| Supported | `element_type`, `elements`, `is_generated` |  |
| Supported | `kx_mod`, `ky_mod`, `material_name` |  |
| Supported | `model`, `needs_update`, `nodes` |  |
| Supported | `start_element`, `start_node`, `thickness` |  |
| Differs | `generate` | Implemented by concrete generators. |
| Differs | `max_shear`, `min_shear`, `max_moment` | Local centre and corner samples. |
| Differs | `min_moment`, `max_membrane`, `min_membrane` |  |
| Unsupported | `last_element`, `last_node` |  |

### RectangleMesh

| Status | API | Notes |
| --- | --- | --- |
| Supported | `node_local_coords`, `add_rect_opening`, `element_type` |  |
| Supported | `height`, `mesh_size`, `origin` |  |
| Supported | `plane`, `width`, `x_control` |  |
| Supported | `y_control` |  |
| Differs | `generate` | Native numbering and opening clipping. |
| Differs | `openings` | Bounds tuples. |

### RectOpening

| Status | API | Notes |
| --- | --- | --- |
| Unsupported | `height`, `width`, `x_left` |  |
| Unsupported | `y_bott` |  |

### AnnulusMesh

| Status | API | Notes |
| --- | --- | --- |
| Supported | `axis`, `mesh_size`, `origin` |  |
| Differs | `generate` | Native subdivision and numbering. |
| Unsupported | `inner_radius`, `num_quads_inner`, `num_quads_outer` |  |
| Unsupported | `outer_radius` |  |

### AnnulusRingMesh

| Status | API | Notes |
| --- | --- | --- |
| Unsupported | `generate`, `Xo`, `Yo` |  |
| Unsupported | `Zo`, `axis`, `inner_radius` |  |
| Unsupported | `n`, `outer_radius` |  |

### AnnulusTransRingMesh

| Status | API | Notes |
| --- | --- | --- |
| Unsupported | `generate`, `Xo`, `Yo` |  |
| Unsupported | `Zo`, `axis`, `inner_radius` |  |
| Unsupported | `n`, `outer_radius`, `r3` |  |

### FrustrumMesh

| Status | API | Notes |
| --- | --- | --- |
| Unsupported | `generate`, `height` |  |

### CylinderMesh

| Status | API | Notes |
| --- | --- | --- |
| Supported | `axis`, `element_type`, `mesh_size` |  |
| Supported | `origin` |  |
| Differs | `generate` | Native subdivision and numbering. |
| Unsupported | `h`, `num_elements`, `radius` |  |

### CylinderRingMesh

| Status | API | Notes |
| --- | --- | --- |
| Unsupported | `generate`, `Xo`, `Yo` |  |
| Unsupported | `Zo`, `axis`, `element_type` |  |
| Unsupported | `height`, `num_elements`, `radius` |  |

### ShearWall

| Status | API | Notes |
| --- | --- | --- |
| Supported | `add_shear`, `add_axial`, `H` |  |
| Supported | `L`, `elements`, `is_generated` |  |
| Supported | `ky_mod`, `mesh_size`, `model` |  |
| Supported | `name`, `needs_update`, `origin` |  |
| Supported | `plane` |  |
| Differs | `generate` | Opening-aligned strips. |
| Differs | `add_opening` | No ties. |
| Differs | `add_support`, `add_story` | Full widths and base supports only. |
| Differs | `stiffness` | Uses solved story shear and mean displacement. |
| Differs | `asign_material` | Assigned at element centroids. |
| Differs | `add_flange` | Must align with grid. |
| Differs | `coupling_beams`, `piers` | Vertical strips and lintels. |
| Out of scope | `draw_piers`, `draw_coupling_beams`, `screenshots` |  |
| Out of scope | `print_piers`, `print_coupling_beams` |  |

### MatFoundation

| Status | API | Notes |
| --- | --- | --- |
| Supported | `add_rect_opening`, `add_mat_pt_load`, `ks` |  |
| Supported | `name`, `needs_update` |  |
| Differs | `generate` | Native grid and tributary spring areas. |
| Differs | `soil_pressure` | Bilinear nodal interpolation. |
| Unsupported | `pt_loads` |  |
