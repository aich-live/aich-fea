// Compare unmodified Rust serialization before JS normalizes negative zero.
// The pinned value is shared with tests/statics.rs.
import test from 'node:test'
import assert from 'node:assert/strict'
import {mesh, solve, steel} from './index.js'
import {run} from './pkg/frame.js'

const model = {
  nodes: [{xyz:[0,0,0], fixed:Array(6).fill(true)}, {xyz:[1,2,2]}],
  members: [{nodes:[0,1], material:0, section:0, roll:0.37}],
  materials: [{e:12,g:6,nu:0,density:1}],
  sections: [{a:2,iy:2,iz:1,j:2}],
  cases: [{name:'load', nodal:[[1,[1,2,3,4,5,6]]]}]
}

test('native digest', () => {
  const raw = run(JSON.stringify(model), 'linear')
  assert.deepEqual(solve({...model, analysis:'linear'}), JSON.parse(raw))
  let h = 0xcbf29ce484222325n
  for (const b of Buffer.from(raw.slice(1,-1))) {
    h = BigInt.asUintN(64, (h ^ BigInt(b)) * 1099511628211n)
  }
  assert.equal(h, 8933975379453706526n)
})

test('string, geometric and modal', () => {
  const [mode] = solve(JSON.stringify({...model, analysis:'modal'}))
  assert.ok(mode.frequency > 0)
  const [result] = solve({...model, analysis:'pdelta', cases:[{name:'zero'}]})
  assert.equal(result.name, 'zero')
})

test('invalid inputs', () => {
  assert.throws(() => solve({...model, analysis:'unknown'}), /unknown analysis/)
  assert.throws(() => solve({}))
})

test('example worker can solve twice without reinitialization', async () => {
  const {Worker} = await import('node:worker_threads')
  const {once} = await import('node:events')
  const example = new URL('../../examples/web/worker.js', import.meta.url)
  const bridge = `
    import {parentPort} from 'node:worker_threads'
    globalThis.onmessage = null
    globalThis.postMessage = value => parentPort.postMessage(value)
    await import('${example.href}')
    parentPort.on('message', data => onmessage({data}))
  `
  const worker = new Worker(new URL('data:text/javascript,' + encodeURIComponent(bridge)))
  try {
    for (const input of [model, JSON.stringify(model)]) {
      worker.postMessage(input)
      const [output] = await once(worker, 'message')
      assert.deepEqual(output, solve(model))
    }
  } finally {
    await worker.terminate()
  }
})

test('building analyses', () => {
  const frame = {...model, cases:[{name:'compression', nodal:[[1,[-1,-2,-2,0,0,0]]]}]}
  assert.ok(solve({...frame, analysis:'buckling'})[0].factor > 0)
  const spectrum = {table:[[0,1]], directions:[0,1], damping:0.05}
  const peaks = solve({...frame, analysis:'spectrum', spectrum, modes:2})
  assert.equal(peaks.length, 2)
  assert.ok(peaks[0].cqc.base_shear > 0)
})

test('catalog, shear and unilateral axial link', () => {
  assert.equal(steel('IPE 200').depth, 200)
  const data = structuredClone(model)
  data.sections = ['IPE200']
  data.members[0].shear_areas = [10, 20]
  data.members.push({nodes:[0,1], material:0, section:0, axial_spring:50, compression_only:true})
  data.cases[0].nodal[0][1] = [1,2,2,0,0,0]
  assert.ok(solve(data)[0].members[1].ends.flat().every(x => x === 0))
})

test('surface pressure and centre resultants', () => {
  const nodes = [[0,0,0],[1,0,0],[1,1,0],[0,1,0]].map(xyz => ({xyz, fixed:Array(6).fill(true)}))
  const shells = [{nodes:[0,1,2,3], material:0, thickness:0.1, plate:true}]
  const cases = [{name:'p', pressures:[[0,[1,1,1,1]]]}]
  const [s] = solve({...model, members:[], nodes, shells, cases})
  assert.equal(s.shells[0].length, 5)
  assert.ok(Math.abs(s.reactions[0][2]+0.25) < 1e-12)
})

test('foundation expansion preserves total force', () => {
  const shape = {kind:'mat', width:2, depth:2, ks:1, columns:[[[1,1],0,[0,-1,0,0,0,0]]]}
  const data = {nodes:[], members:[], sections:[], materials:model.materials, cases:[{name:'p'}],
                meshes:[{shape, size:1, thickness:0.3, material:0}]}
  const expanded = mesh(data)
  assert.equal(expanded.shells.length, 16)
  const [s] = solve(data)
  assert.deepEqual(solve(expanded)[0], s)
  assert.equal(s.surfaces[0].pressures.length, 25)
  assert.ok(Math.abs(s.reactions.reduce((v, r) => v+r[1], 0)-1) < 1e-9)
})
