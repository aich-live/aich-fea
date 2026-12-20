# Examples

<script setup>
import PortalFrame from './PortalFrame.vue'
</script>

## Portal frame

Apply a horizontal force at the left roof joint of a 6 m span with two 3 m columns.
Both bases are fixed. Global X points right and global Y points up.
Local x runs up each column and right along the beam. Local y points left on the columns
and up on the beam. The two column base Fy values sum to the signed roof load.
All three members use E = 200 GPa, G = 80 GPa, A = 4,000 mm²,
Iy = 10⁷ mm⁴, Iz = 2 × 10⁷ mm⁴ and J = 10⁵ mm⁴.

<PortalFrame />

<!--@include: ../README.md#worked-->
