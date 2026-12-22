// Use the same native module and adjacent Wasm binary as the portal example.
// Measure both solves after module initialization and model construction.
import { frame, modalInput } from './frame.mjs'

const path = '/wasm/index.js'
self.onmessage = async ({ data }) => {
  try {
    const { solve } = await import(/* @vite-ignore */ path)
    const model = frame(data)
    const modal = modalInput(model)
    const start = performance.now()
    const [result] = solve(model)
    const modes = solve(modal)
    const elapsed = performance.now() - start
    const forces = result.members.map(member => member.stations[0].forces[0] / 1000)
    self.postMessage({ elapsed, forces, modes, shape: result.displacements })
  } catch (error) {
    self.postMessage({ error: String(error) })
  }
}
