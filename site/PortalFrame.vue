<!-- Load the native WebAssembly module only in the browser.
     Report global joint motion and local member actions. -->
<script setup>
import { onMounted, ref, shallowRef, watchEffect } from 'vue'
import { portal } from './portal.mjs'

const load = ref(10)
const solver = shallowRef()
const result = shallowRef()
const error = ref('')
const labels = ['Left column', 'Beam', 'Right column']
const format = value => Number(value.toFixed(4))

onMounted(async () => {
  try {
    const path = '/wasm/index.js'
    solver.value = (await import(/* @vite-ignore */ path)).solve
  } catch (cause) {
    error.value = String(cause)
  }
})

watchEffect(() => {
  if (!solver.value) return
  try {
    result.value = portal(solver.value, load.value)
    error.value = ''
  } catch (cause) {
    error.value = String(cause)
  }
})
</script>

<template>
  <label>Roof load (kN)
    <input v-model.number="load" type="range" min="-25" max="25" step="1">
    <output>{{ load }}</output>
  </label>
  <p v-if="error" role="alert">{{ error }}</p>
  <section v-else-if="result" aria-live="polite">
    <table>
      <caption>Roof displacements</caption>
      <thead><tr><th>Joint</th><th>X (mm)</th><th>Y (mm)</th><th>Rz (mrad)</th></tr></thead>
      <tbody>
        <tr v-for="i in [1, 2]" :key="i">
          <th>{{ i === 1 ? 'Left' : 'Right' }}</th>
          <td>{{ format(result.displacements[i][0]) }}</td>
          <td>{{ format(result.displacements[i][1]) }}</td>
          <td>{{ format(result.displacements[i][5] * 1000) }}</td>
        </tr>
      </tbody>
    </table>
    <table>
      <caption>Local forces at column bases and left beam end</caption>
      <thead><tr><th>Member</th><th>Fx (kN)</th><th>Fy (kN)</th><th>Mz (kN·m)</th></tr></thead>
      <tbody>
        <tr v-for="(member, i) in result.members" :key="i">
          <th>{{ labels[i] }}</th>
          <td>{{ format(member.ends[0][0] / 1000) }}</td>
          <td>{{ format(member.ends[0][1] / 1000) }}</td>
          <td>{{ format(member.ends[0][5] / 1e6) }}</td>
        </tr>
      </tbody>
    </table>
  </section>
  <p v-else>Loading WebAssembly…</p>
</template>

<style scoped>
label { display: flex; align-items: center; gap: 1rem; }
input { accent-color: var(--vp-c-brand-1); flex: 1; }
td, output { font-variant-numeric: tabular-nums; text-align: right; }
caption { text-align: left; padding-bottom: .5rem; }
</style>
