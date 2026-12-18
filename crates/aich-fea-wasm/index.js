// Module evaluation completes initialization before the first synchronous solve.
// Workers get their own serial instance.
import init, {run} from './pkg/frame.js'
const url = new URL('./pkg/frame_bg.wasm', import.meta.url)
if (url.protocol === 'file:' && globalThis.process?.versions?.node) {
  const {readFile} = await import('node:fs/promises')
  await init({module_or_path: await readFile(url)})
} else {
  await init()
}

export function solve(model) {
  const input = typeof model === 'string' ? JSON.parse(model) : model
  const {analysis = 'linear', ...data} = input
  if (typeof analysis !== 'string') throw new TypeError('analysis must be a string')
  return JSON.parse(run(JSON.stringify(data), analysis))
}

export function steel(name) {
  return JSON.parse(run(name, 'steel'))
}

export function mesh(model) {
  const {analysis, ...data} = model
  return JSON.parse(run(JSON.stringify(data), 'mesh'))
}
