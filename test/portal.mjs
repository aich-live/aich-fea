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
  const shear = frame.members[0].ends[0][1] + frame.members[2].ends[0][1]
  assert.ok(Math.abs(Math.abs(shear) - 10000) < 1e-6)
})
