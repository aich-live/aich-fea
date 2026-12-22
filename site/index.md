<script setup>
import Frame from './Frame.vue'
</script>

# aich-fea

Compute displacements, reactions, member forces and vibration modes of spatial frames and shells.

[Guide](./guide.md) · [API](./api.md) · [Examples](./examples.md) · [Validation](./validation.md) ·
[Performance](#performance) · [Changelog](./changelog.md)

<Frame />

Try removing the braces and compare the peak displacement and first frequency.
The dashed lines show the unloaded frame. Solid lines join the displaced joints.
The time covers the linear solve and three modes in a WebAssembly worker.

<details>
<summary>Geometry, loads and mass</summary>

Each 3.6 m storey has three 5 m bays along X and three 4 m bays along Z.
The bases are fixed. Each floor carries 500 kg/m² distributed to joints by tributary area.
Gravity acts downwards at 9.81 m/s². Wind acts along X on the left edge of each floor.
Changing wind affects the static response. The modes depend on stiffness and mass.

The diameter control changes the beams and columns. Braces have a 120 mm outside diameter
and cross without a joint. All tubes have 10 mm walls, E = 200 GPa and G = 80 GPa.
Member density (7,850 kg/m³) contributes to vibration mass. Gravity loads cover the floors only.

</details>

## Why use it

<!--@include: ../README.md#why-->

## Performance

<!--@include: ../README.md#performance-->

## Install

<!--@include: ../README.md#install-->

## Quick start

<!--@include: ../README.md#quick-->
