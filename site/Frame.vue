<!-- Project nodal translations onto the same axes as the undeformed frame.
     Keep only the most recent slider position while the worker is solving. -->
<script setup>
import { computed, onMounted, onBeforeUnmount, reactive, ref, shallowRef, watch } from 'vue'
import { defaults, frame } from './frame.mjs'

const controls = reactive({ ...defaults })
const initial = frame()
const model = computed(() => result.value?.model ?? initial)
const result = shallowRef()
const error = ref('')
const busy = ref(false)
const view = ref(0)
const paused = ref(true)
const phase = ref(1)
let worker, pending, animation, submitted

function request() {
  if (!worker) return
  if (busy.value) {
    pending = true
    return
  }
  busy.value = true
  error.value = ''
  submitted = { ...controls }
  worker.postMessage(submitted)
}

function receive({ data }) {
  busy.value = false
  if (pending) {
    pending = false
    request()
    return
  }
  if (data.error) error.value = data.error
  else result.value = { ...data, model: frame(submitted), wind: submitted.wind }
}

onMounted(() => {
  paused.value = matchMedia('(prefers-reduced-motion: reduce)').matches
  worker = new Worker(new URL('./frame.worker.mjs', import.meta.url), { type: 'module' })
  worker.onmessage = receive
  worker.onerror = () => {
    worker.terminate()
    worker = null
    busy.value = false
    error.value = 'Could not load the frame solver.'
  }
  request()
})
watch(controls, request)
onBeforeUnmount(() => {
  worker?.terminate()
  cancelAnimationFrame(animation)
})

watch([view, paused], () => {
  cancelAnimationFrame(animation)
  phase.value = 1
  if (!view.value || paused.value) return
  const start = performance.now()
  function tick(now) {
    phase.value = Math.cos((now - start) * Math.PI / 1200)
    animation = requestAnimationFrame(tick)
  }
  animation = requestAnimationFrame(tick)
})

const current = computed(() => error.value ? null : result.value)
const mode = computed(() => current.value?.modes[view.value - 1])
const shape = computed(() => mode.value?.shape ?? current.value?.shape)
const peak = computed(() => Math.max(...shape.value.map(([x, y, z]) => Math.hypot(x, y, z))))
const scale = computed(() => mode.value ? 950 / peak.value : Math.min(200, 950 / peak.value))
const range = computed(() => Math.max(...current.value.forces.map(Math.abs)))

function project([x, y, z]) {
  return [210 + .026 * x - .014 * z, 260 + .005 * x - .03 * y + .009 * z]
}

const original = computed(() => model.value.nodes.map(node => project(node.xyz)))
const moved = computed(() => model.value.nodes.map(({ xyz }, i) => {
  if (!shape.value) return original.value[i]
  const factor = scale.value * phase.value
  return project(xyz.map((v, k) => v + factor * shape.value[i][k]))
}))

function segment(points, [i, j]) {
  return 'M' + points[i].join(' ') + 'L' + points[j].join(' ')
}

function colour(i) {
  if (!current.value || mode.value) return 'var(--vp-c-brand-1)'
  const force = current.value.forces[i]
  const intensity = 100 * Math.sqrt(Math.abs(force) / range.value)
  const hue = force < 0 ? 'var(--compression)' : 'var(--tension)'
  return 'color-mix(in srgb, ' + hue + ' ' + intensity + '%, var(--neutral))'
}
</script>

<template>
  <section class="frame" :aria-busy="busy" aria-label="Two-storey spatial frame">
    <div class="bar">
      <strong>{{ model.members.length }} members · 48 joints</strong>
      <span v-if="!error" role="status">
        {{ busy || !result ? 'Solving…' : result.elapsed.toFixed(1) + ' ms' }}
      </span>
    </div>
    <svg viewBox="0 0 642 480" role="img" aria-labelledby="frame-title">
      <title id="frame-title">
        {{ view ? 'Mode ' + view : 'Gravity and wind deflection' }} over the original grid
      </title>
      <path :d="model.members.map(m => segment(original, m.nodes)).join('')"
            stroke="currentColor" opacity=".45" stroke-dasharray="4 4" fill="none" />
      <path v-for="(member, i) in model.members" :key="i" :d="segment(moved, member.nodes)"
            :stroke="colour(i)" :stroke-width="member.section ? 2 : 4" stroke-linecap="round">
        <title v-if="current && !view">Member {{ i + 1 }} · {{ current.forces[i].toFixed(2) }} kN</title>
      </path>
      <circle v-for="([x, y], i) in original.slice(0, 16)" :key="'base'+i"
              :cx="x" :cy="y" r="5" fill="currentColor" />
      <g v-if="!view && (result?.wind ?? defaults.wind)" fill="currentColor" font-size="19">
        <text x="18" y="99">Wind</text>
        <path d="M18 111h66l-13 -6v12l13 -6" stroke="currentColor" stroke-width="2" />
      </g>
    </svg>
    <div class="bar">
      <button v-for="(name, i) in ['Static', 'Mode 1', 'Mode 2', 'Mode 3']" :key="name"
              :aria-pressed="view === i" @click="view = i">{{ name }}</button>
    </div>
    <div class="readout" aria-live="polite">
      <span v-if="error" role="alert">{{ error }}</span>
      <template v-else-if="mode">
        <div class="bar">
          <strong>{{ mode.frequency.toFixed(3) }} Hz</strong>
          <button @click="paused = !paused">{{ paused ? 'Play' : 'Pause' }}</button>
        </div>
        Normalized shape · slow playback
      </template>
      <template v-else-if="current">
        <strong>Peak joint motion {{ peak.toFixed(2) }} mm</strong> · drawn ×{{ scale.toFixed(1) }}
        <div class="bar">
          <span class="negative">Compression {{ Math.max(0, -Math.min(...current.forces)).toFixed(1) }}</span>
          <span class="positive">Tension {{ Math.max(0, ...current.forces).toFixed(1) }}</span>
        </div>
        Peak axial forces in kN · grey near zero
      </template>
    </div>
    <label>Wind per floor <output>{{ controls.wind }} kN</output>
      <input v-model.number="controls.wind" type="range" min="0" max="150" step="5">
    </label>
    <label>Tube diameter <output>{{ controls.diameter }} mm</output>
      <input v-model.number="controls.diameter" type="range" min="220" max="440" step="20">
    </label>
    <label>X-braced bays per face <output>{{ controls.braces }}</output>
      <input v-model.number="controls.braces" type="range" min="0" max="2">
    </label>
  </section>
</template>

<style scoped>
.frame {
  --compression: #b44016;
  --tension: #105fc2;
  --neutral: #87949e;
  font-size: 14px;
  line-height: 1.6;
}
:global(.dark .frame) {
  --compression: #ff9966;
  --tension: #73bdff;
}
.negative { color: var(--compression); }
.positive { color: var(--tension); }
svg { display: block; width: 100%; max-height: 44vh; margin: auto; }
.bar, label {
  display: flex;
  align-items: center;
  justify-content: space-between;
  flex-wrap: wrap;
  gap: 4px;
}
button {
  flex: 1;
  padding: 8px 3px;
  border: 1px solid var(--vp-c-divider);
  border-radius: 5px;
}
button[aria-pressed=true] {
  background: var(--vp-c-brand-soft);
  color: var(--vp-c-brand-1);
  border-color: currentColor;
}
.readout { min-height: 96px; padding: 10px 0; }
.readout button { flex: none; padding: 5px 15px; }
label { border-top: 1px solid var(--vp-c-divider); padding: 5px 0; }
output { font-weight: 600; }
input { appearance: auto; width: 100%; height: 24px; accent-color: var(--vp-c-brand-1); }
:is(button, input):focus-visible { outline: 2px solid var(--vp-c-brand-1); }
@media (min-width: 600px) {
  label { display: grid; grid-template-columns: 12em 5em 1fr; }
}
</style>
