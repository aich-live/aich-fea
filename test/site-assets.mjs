// Serve the package as native modules so wasm-bindgen resolves its sibling binary.
// Keep Node-only imports and top-level initialization outside the SSR bundle.
import { copyFileSync, mkdirSync } from 'node:fs'

mkdirSync('site/public/wasm/pkg', { recursive: true })
for (const file of ['index.js', 'pkg/frame.js', 'pkg/frame_bg.wasm']) {
  copyFileSync('crates/aich-fea-wasm/' + file, 'site/public/wasm/' + file)
}
