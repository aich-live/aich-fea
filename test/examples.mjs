// Run the README examples shared by the site against the package export.
// Each example must have its own expected stdout block.
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { readFileSync } from "node:fs";
import test from "node:test";

const readme = readFileSync("README.md", "utf8").replaceAll("\r\n", "\n");
const pairs = [...readme.matchAll(/^```js\n([\s\S]*?)^```\n\n```text\n([\s\S]*?)^```$/gm)];
assert.equal(pairs.length, 2);
assert.equal(readme.match(/^```(?!sh$)\w+/gm).length, pairs.length * 2 + 2);
for (const [index, [, code, expected]] of pairs.entries()) {
  test(`README example ${index + 1}`, () => {
    const output = execFileSync(process.execPath, ["--input-type=module", "--eval", code], {
      encoding: "utf8",
    });
    assert.equal(output.replaceAll("\r\n", "\n"), expected);
  });
}
