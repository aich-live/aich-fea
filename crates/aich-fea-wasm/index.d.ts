// Frame model indices are zero-based. Stations are fractions of length.
// Output order follows input order, cases before combinations.
export type Three = [number, number, number]
export type Six = [...Three, ...Three]
type Flags = [boolean, boolean, boolean, boolean, boolean, boolean]
type Load = {member: number, global?: boolean, start: number, force: Three} &
  ({end: number, end_force: Three} | {end?: never, end_force?: never})

export interface Model {
  analysis?: 'linear' | 'pdelta' | 'modal'
  nodes: {xyz: Three, fixed?: Flags, mass?: Six, springs?: Six}[]
  materials: {e: number, g: number, nu: number, density: number}[]
  sections: {a: number, iy: number, iz: number, j: number}[]
  members: {nodes: [number, number], material: number, section: number,
            reference?: Three, releases?: [...Flags, ...Flags], roll?: number}[]
  cases?: {name: string, nodal?: [number, Six][], loads?: Load[]}[]
  combinations?: {name: string, factors: [number, number][]}[]
  stations?: number[]
  pdelta?: {max_iterations: number, tolerance: number}
  modes?: number
}

export interface Solution {
  name: string
  displacements: Six[]
  reactions: Six[]
  residual: Six
  members: {ends: [Six, Six], stations: {x: number, deflection: Three, forces: Six}[]}[]
}

export interface Mode {
  frequency: number
  period: number
  shape: Six[]
  participation: Three
  effective_mass: Three
}

export function solve(model: Model & {analysis: 'modal'}): Mode[]
export function solve(model: Model & {analysis?: 'linear' | 'pdelta'}): Solution[]
export function solve(model: Model | string): Solution[] | Mode[]
