// Linear portal in N and mm, with both columns directed upwards.
// Keep the calculation independent of Vue for the package smoke test.
export function portal(solve, load) {
  const fixed = Array(6).fill(true)
  const [result] = solve({
    nodes: [
      { xyz: [0, 0, 0], fixed }, { xyz: [0, 3000, 0] },
      { xyz: [6000, 3000, 0] }, { xyz: [6000, 0, 0], fixed },
    ],
    materials: [{ e: 200000, g: 80000, nu: 0.25, density: 0 }],
    sections: [{ a: 4000, iy: 1e7, iz: 2e7, j: 1e5 }],
    members: [
      { nodes: [0, 1], material: 0, section: 0, reference: [-1, 0, 0] },
      { nodes: [1, 2], material: 0, section: 0, reference: [0, 1, 0] },
      { nodes: [3, 2], material: 0, section: 0, reference: [-1, 0, 0] },
    ],
    cases: [{ name: 'Sway', nodal: [[1, [load * 1000, 0, 0, 0, 0, 0]]] }],
  })
  return result
}
