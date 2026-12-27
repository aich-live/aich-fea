// Exercise the same module and asset layout served by VitePress.
// Check force balance and displacement symmetry under load reversal.
import assert from 'node:assert/strict'
import test from 'node:test'
import { solve } from '../site/public/wasm/index.js'
import { portal } from '../site/portal.mjs'

test('portal frame balances the roof load', () => {
  const frame = portal(solve, 10)
  const reverse = portal(solve, -10)
  assert.ok(frame.displacements[1][0] > 0)
  assert.equal(frame.displacements[1][0], -reverse.displacements[1][0])
  assert.equal(frame.members.length, 3)
  for (const [result, load] of [[frame, 10000], [reverse, -10000]]) {
    const shear = result.members[0].ends[0][1] + result.members[2].ends[0][1]
    assert.ok(Math.abs(shear - load) < 1e-6, `Expected ${load} N, got ${shear} N`)
  }
})

test('portal sway is zero without load and proportional to a fractional load', () => {
  const free = portal(solve, 0)
  const full = portal(solve, 10)
  const part = portal(solve, 2.5)
  for (const node of [1, 2]) {
    assert.equal(Math.abs(free.displacements[node][0]), 0)
    assert.ok(full.displacements[node][0] > 0)
    assert.ok(Math.abs(4 * part.displacements[node][0] - full.displacements[node][0]) < 1e-9)
  }
  for (const column of [0, 2]) {
    assert.equal(Math.abs(free.members[column].ends[0][1]), 0)
    const shear = part.members[column].ends[0][1]
    assert.ok(shear > 0)
    assert.ok(Math.abs(4 * shear - full.members[column].ends[0][1]) < 1e-6)
  }
})
