// Run with node bench/site.mjs after npm run build.
// Time the same serial WebAssembly calls as the browser worker.
import assert from 'node:assert/strict'
import { arch, cpus, platform, release } from 'node:os'
import { solve, steel } from 'aich-fea'
import { frame, modalInput } from '../site/frame.mjs'

function cantilever(length, section, load) {
  return {
    nodes: [{ xyz: [0, 0, 0], fixed: Array(6).fill(true) }, { xyz: [length, 0, 0] }],
    materials: [{ e: 200000, g: 80000, nu: 0.25, density: 0 }],
    sections: [section],
    members: [{ nodes: [0, 1], material: 0, section: 0 }],
    cases: [{ name: 'Tip', nodal: [[1, [...load, 0, 0, 0]]] }],
  }
}

// Equivalent column in test_chord.py, AISC stability Example 1 (LRFD).
function sway() {
  const height = 162
  const stiffness = 195 / 0.703
  const gravity = 5250 / 0.85
  const i = stiffness * height ** 3 / (3 * 29000)
  const model = cantilever(height, { a: 500, iy: i, iz: i, j: i }, [195, -gravity, 0])
  model.nodes[1].xyz = [0, height, 0]
  model.members[0].reference = [-1, 0, 0]
  model.materials[0] = { e: 29000, g: 11200, nu: 0.2962962962962963, density: 78 }
  const [result] = solve({ ...model, analysis: 'pdelta', pdelta: { chord_only: true } })
  const expected = 0.703 / (1 - gravity / (height * stiffness))
  const actual = result.displacements[1][0]
  assert.ok(Math.abs(actual / expected - 1) < 1e-10)
  return [expected.toFixed(6), actual.toFixed(6)]
}

function checks() {
  const beam = cantilever(2000, { a: 4000, iy: 1e7, iz: 2e7, j: 1e5 }, [0, -1000, 0])
  const tie = cantilever(3000, { a: 2000, iy: 1e6, iz: 1e6, j: 2e6 }, [20000, 0, 0])
  const rows = [
    ['Cantilever tip (mm)', '-0.6667', solve(beam)[0].displacements[1][1].toFixed(4)],
    ['Tie extension (mm)', '0.150', solve(tie)[0].displacements[1][0].toFixed(3)],
    ['IPE200 stress (MPa)', '35.11', (100000 / steel('IPE200').section.a).toFixed(2)],
    ['AISC Example 1 sway (in)', ...sway()],
  ]
  for (const [name, expected, actual] of rows) assert.equal(actual, expected, name)
  return rows
}

function median(values) {
  values.sort((a, b) => a - b)
  const mid = Math.floor(values.length / 2)
  return (values[mid] + values[values.length - 1 - mid]) / 2
}

const rows = checks()
const model = frame()
const modal = modalInput(model)
assert.equal(model.members.length, 96)
assert.equal(solve(model)[0].members.length, model.members.length)
const modes = solve(modal)
assert.equal(modes.length, 3)
assert.ok(modes.every(m => Number.isFinite(m.frequency) && m.frequency > 0))

const linear = []
const vibration = []
const total = []
const deadline = performance.now() + 55000
do {
  const start = performance.now()
  solve(model)
  const middle = performance.now()
  solve(modal)
  const end = performance.now()
  linear.push(middle - start)
  vibration.push(end - middle)
  total.push(end - start)
} while (performance.now() < deadline)

console.log(`${cpus()[0].model.trim()}, ${platform()} ${release()} ${arch()}, Node.js ${process.version}`)
console.log(`\n${total.length} pairs after one warm-up pair.\n`)
console.log('| Analysis | Median (ms) | Median runs/s |')
console.log('| --- | ---: | ---: |')
for (const [label, times] of [['Linear', linear], ['Three modes', vibration], ['Both', total]]) {
  const rate = median(times.map(ms => 1000 / ms))
  console.log(`| ${label} | ${median(times).toFixed(3)} | ${rate.toFixed(2)} |`)
}
console.log('\n| Check | Reference | WebAssembly |')
console.log('| --- | ---: | ---: |')
for (const row of rows) console.log('| ' + row.join(' | ') + ' |')
