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
