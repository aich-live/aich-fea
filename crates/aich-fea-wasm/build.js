// Respect workspace and environment target settings.
// Generate one ES module for browsers and Node.
import {execFileSync} from 'node:child_process'
const metadata = execFileSync('cargo', ['metadata', '--no-deps', '--format-version', '1'])
const target = JSON.parse(metadata).target_directory
execFileSync('wasm-bindgen', [
  '--target', 'web', '--out-dir', 'pkg', '--out-name', 'frame',
  target + '/wasm32-unknown-unknown/release/aich_fea_wasm.wasm'
], {stdio: 'inherit'})
