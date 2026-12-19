// Frame model indices are zero-based. Stations are fractions of length.
// Output order follows input order, cases before combinations.
export type Three = [number, number, number]
export type Six = [...Three, ...Three]
type Flags = [boolean, boolean, boolean, boolean, boolean, boolean]
type Load = {member: number, global?: boolean, start: number, force: Three} &
  ({end: number, end_force: Three} | {end?: never, end_force?: never})

type Point = [number, number]
type Opening = [...Point, ...Point]
type Panel = {width: number, openings?: Opening[]}
export interface Generator {
  size: number
  material: number
  thickness: number
  axis?: 0 | 1 | 2
  origin?: Three
  kx_mod?: number
  ky_mod?: number
  plate?: boolean
  shape: {kind:'cylinder', radius:number, height:number, segments?:number}
    | {kind:'annulus', inner:number, outer:number, segments?:number}
    | {kind:'polygon', vertices:Point[], openings?:Opening[]}
    | (Panel & {kind:'wall', height:number, levels?:number[], fixed_base?:boolean, floors?:Point[]})
    | (Panel & {kind:'mat', depth:number, ks:number, compression_only?:boolean, stabilize?:boolean,
                columns?:[Point, number, Six][], controls?:[number[], number[]]})
}
export type Resultant = {span:Point, axial:number, shear:number, moment:number}

export interface Model {
  meshes?: Generator[]
  queries?: ({kind:'cut', start:number, end:number, axis:number, level:number}
           | {kind:'soil', areas:Point[]})[]
  analysis?: 'linear' | 'pdelta' | 'modal' | 'spectrum' | 'buckling'
  nodes: {xyz: Three, fixed?: Flags, mass?: Six, springs?: Six, support_sign?: Six}[]
  materials: {e: number, g: number, nu: number, density: number}[]
  sections: (Section | string)[]
  members: {nodes: [number, number], material: number, section: number,
            shear_areas?: [number, number], tension_only?: boolean, compression_only?: boolean,
            geometric?: boolean,
            axial_spring?: number, reference?: Three, releases?: [...Flags, ...Flags],
            offsets?: [number, number], roll?: number}[]
  shells?: {nodes: [number, number, number, number], material: number, thickness: number,
            plate?: boolean, kx_mod?: number, ky_mod?: number}[]
  cases?: {name: string, nodal?: [number, Six][], loads?: Load[],
           pressures?: [number, [number, number, number, number]][],
           gravity?: Three, enforced?: [number, number, number][]}[]
  combinations?: {name: string, factors: [number, number][]}[]
  stations?: number[]
  activation?: {max_iterations?: number, tolerance?: number}
  pdelta?: {max_iterations?: number, tolerance?: number, chord_only?: boolean}
  combination?: number
  diaphragms?: {master: number, slaves: number[], normal: number, lump?: boolean}[]
  spectrum?: {table: [number, number][], directions: number[], damping: number}
  modes?: number
}

export interface Solution {
  name: string
  displacements: Six[]
  reactions: Six[]
  residual: Six
  surfaces?: ({kind:'cut', level:number, storey:Resultant, piers:Resultant[]}
            | {kind:'soil', pressures:Point[]})[]
  shells?: [...Six, number, number][][]
  members: {ends: [Six, Six], stations: {x: number, deflection: Three, forces: Six}[]}[]
}

export interface Mode {
  frequency: number
  period: number
  shape: Six[]
  participation: Three
  effective_mass: Three
}

export interface BucklingMode {factor: number, shape: Six[]}
export interface Peak {base_shear: number, displacements: Six[], reactions: Six[], ends: [Six, Six][]}
export interface Directional {
  direction: number
  participation: number[]
  effective_mass: number[]
  srss: Peak
  cqc: Peak
}
export function mesh(model: Model): Model
export function solve(model: Model & {analysis: 'buckling'}): BucklingMode[]
export function solve(model: Model & {analysis: 'spectrum'}): Directional[]
export function solve(model: Model & {analysis: 'modal'}): Mode[]
export function solve(model: Model & {analysis?: 'linear' | 'pdelta'}): Solution[]
export function solve(model: Model | string): Solution[] | Mode[] | BucklingMode[] | Directional[]

export type Section = {a: number, iy: number, iz: number, j: number}
export function steel(name: string): {depth: number, width: number, section: Section}
