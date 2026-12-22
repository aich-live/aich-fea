// Two 3.6 m storeys on a 15 m by 12 m grid. Units are N, mm and s.
// Each floor joint carries a tributary share of the floor mass and gravity.
export const defaults = { wind: 60, diameter: 300, braces: 1 }

function tube(d) {
  const inner = d - 20
  const a = Math.PI * (d ** 2 - inner ** 2) / 4
  const i = Math.PI * (d ** 4 - inner ** 4) / 64
  return { a, iy: i, iz: i, j: 2 * i }
}

function braceFloor(connect, start, count) {
  for (const bay of [0, 2].slice(0, count)) {
    for (const offset of [0, 12]) cross(start + offset + bay, 1)
    for (const offset of [0, 3]) cross(start + offset + 4 * bay, 4)
  }

  function cross(i, step) {
    connect(i - 16, i + step, 1)
    connect(i + step - 16, i, 1)
  }
}

export function frame({ wind, diameter, braces } = defaults) {
  const nodes = []
  const members = []
  const nodal = []
  function connect(a, b, section = 0) {
    const reference = b - a === 16 ? [-1, 0, 0] : [0, 1, 0]
    members.push({ nodes: [a, b], material: 0, section, reference })
  }

  for (let level = 0; level <= 2; level++) {
    for (let z = 0; z < 4; z++) {
      for (let x = 0; x < 4; x++) {
        const i = nodes.length
        const xyz = [5000 * x, 3600 * level, 4000 * z]
        if (!level) {
          nodes.push({ xyz, fixed: Array(6).fill(true) })
          continue
        }
        const width = z === 0 || z === 3 ? 2 : 4
        const mass = width * (x === 0 || x === 3 ? 2.5 : 5) * 0.5
        nodes.push({ xyz, mass: [mass, mass, mass, 0, 0, 0] })
        const lateral = x === 0 ? wind * 1000 * width / 12 : 0
        nodal.push([i, [lateral, -9810 * mass, 0, 0, 0, 0]])
        connect(i - 16, i)
        if (x) connect(i - 1, i)
        if (z) connect(i - 4, i)
      }
    }
    if (level) braceFloor(connect, level * 16, braces)
  }
  return {
    nodes, members, cases: [{ name: 'Gravity and wind', nodal }],
    materials: [{ e: 200000, g: 80000, nu: 0.25, density: 7.85e-9 }],
    sections: [tube(diameter), tube(120)],
  }
}

export function modalInput(model) {
  return { ...model, analysis: 'modal', modes: 3 }
}
