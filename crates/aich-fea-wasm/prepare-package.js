// Include the canonical documentation and license files in the archive.
// npm invokes this script from the package directory.
import { copyFileSync } from 'node:fs'

for (const file of ['README.md', 'LICENSE-MIT', 'LICENSE-APACHE', 'NOTICE']) {
  copyFileSync('../../' + file, file)
}
