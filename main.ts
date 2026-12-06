// Rubik's Cube solver — two-phase search (Kociemba's algorithm), written from
// scratch for the make.fun "Build the best Rubik's Cube solver" bounty.
//
// Idea in one paragraph: a scrambled cube is first driven into the subgroup
// G1 = <U, D, R2, F2, L2, B2> (all corners and edges oriented, middle-slice
// edges back in the middle slice), then solved inside G1. Both phases are
// iterative-deepening searches (IDA*) guided by admissible pruning tables.
// The search is cut off by a fixed node budget, never by the clock, so two
// runs on the same cubes print byte-identical answers.
//
// Coordinates (all read off a cubie state, all built into move tables once):
//   phase 1 — corner twist (3^7 = 2187), edge flip (2^11 = 2048) and the
//     combination of the four middle-slice edges (C(12,4) = 495);
//   phase 2 — permutation of six corners (C(8,6)*6! = 20160), permutation of
//     six U/D edges (C(12,6)*6! restricted to G1 = 20160), the permutation of
//     the middle edges inside their slice (4! = 24), and corner parity.
// Move and pruning tables are built at runtime from these coordinates, so the
// repository stays far under the 1 MiB cap.
//
// Notation: faces U R F D L B in that order; a move is a face number times 3
// plus a power (0 = quarter turn clockwise, 1 = half turn, 2 = counter
// quarter). The facelet string is Kociemba's order, 54 letters, faces U, R,
// F, D, L, B, nine facelets each read row by row from outside the cube.

import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

// Search budget per cube, counted in search-tree nodes (never wall time).
export const NODE_BUDGET = 25_000_000;
// No solution longer than this is ever accepted.
const MAX_LEN = 22;

const FACE_LETTERS = 'URFDLB';

// ---------------------------------------------------------------------------
// The six quarter turns, as cubie data.
//
// A cubie state keeps, for each of the 8 corner slots and 12 edge slots,
// which cubie sits there (cp / ep) and how it is twisted (co / eo).
// A face turn is stored as one flat row of 40 numbers:
//   [corner sources 0..7] [corner twist deltas 8..15]
//   [edge sources 16..27] [edge flip deltas 28..39]
// "Source" means: the cubie now at slot `to` came from slot `source[to]`.
// Twist deltas are added (mod 3 for corners, mod 2 for edges) at the
// destination slot. The numbers below are the cube's own geometry — a
// clockwise quarter turn of each face, seen looking straight at that face:
// U cycles the four top corners and top edges, R the four right ones, and so
// on; U and D turns twist nothing, while R, F, L, B twist the corners they
// move and F and B also flip the edges they move.
const FACE_TURNS: readonly (readonly number[])[] = [
  // U: top layer cycles URF->UBR->ULB->UFL (clockwise from above).
  [3, 0, 1, 2, 4, 5, 6, 7, 0, 0, 0, 0, 0, 0, 0, 0,
   3, 0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  // R: right layer; URF and DRB twist one way, UBR and DFR the other.
  [4, 1, 2, 0, 7, 5, 6, 3, 2, 0, 0, 1, 1, 0, 0, 2,
   8, 1, 2, 3, 11, 5, 6, 7, 4, 9, 10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  // F: front layer; UFL and DFR twist one way, URF and DLF the other.
  // The four edges it moves (UF, FR, DF, FL) also flip.
  [1, 5, 2, 3, 0, 4, 6, 7, 1, 2, 0, 0, 2, 1, 0, 0,
   0, 9, 2, 3, 4, 8, 6, 7, 1, 5, 10, 11, 0, 1, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0],
  // D: bottom layer cycles DFR->DLF->DBL->DRB.
  [0, 1, 2, 3, 5, 6, 7, 4, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 1, 2, 3, 5, 6, 7, 4, 8, 9, 10, 11, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  // L: left layer; UFL and DBL twist one way, ULB and DLF the other.
  [0, 2, 6, 3, 4, 1, 5, 7, 0, 1, 2, 0, 0, 2, 1, 0,
   0, 1, 10, 3, 4, 5, 9, 7, 8, 2, 6, 11, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  // B: back layer; ULB and DRB twist one way, UBR and DBL the other.
  // The four edges it moves (UB, BR, DB, BL) also flip.
  [0, 1, 3, 7, 4, 5, 2, 6, 0, 0, 1, 2, 0, 0, 2, 1,
   0, 1, 2, 11, 4, 5, 6, 10, 8, 9, 3, 7, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 1],
];

// Binomial coefficients C[n][k] for n up to 12, via Pascal's triangle.
const BINOM: number[][] = (() => {
  const t: number[][] = [];
  for (let n = 0; n <= 12; n++) {
    t.push(new Array(13).fill(0));
    t[n][0] = 1;
    for (let k = 1; k <= n; k++) t[n][k] = t[n - 1][k - 1] + t[n - 1][k];
  }
  return t;
})();
const FACT = [1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800];

// ---------------------------------------------------------------------------
// Cubie state

export type CubieState = { cp: number[]; co: number[]; ep: number[]; eo: number[] };

export function solvedState(): CubieState {
  return {
    cp: [0, 1, 2, 3, 4, 5, 6, 7],
    co: [0, 0, 0, 0, 0, 0, 0, 0],
    ep: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
    eo: [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
  };
}

function resetState(st: CubieState): void {
  for (let i = 0; i < 8; i++) { st.cp[i] = i; st.co[i] = 0; }
  for (let i = 0; i < 12; i++) { st.ep[i] = i; st.eo[i] = 0; }
}

// Scratch space so a quarter turn allocates nothing.
const TMP_CP = new Array<number>(8);
const TMP_CO = new Array<number>(8);
const TMP_EP = new Array<number>(12);
const TMP_EO = new Array<number>(12);

/** Applies one clockwise quarter turn of face `face` (0 = U, 1 = R, ...). */
export function applyQuarter(st: CubieState, face: number): void {
  const t = FACE_TURNS[face];
  for (let to = 0; to < 8; to++) {
    TMP_CP[to] = st.cp[t[to]];
    TMP_CO[to] = (st.co[t[to]] + t[8 + to]) % 3;
  }
  for (let to = 0; to < 12; to++) {
    TMP_EP[to] = st.ep[t[16 + to]];
    TMP_EO[to] = (st.eo[t[16 + to]] + t[28 + to]) % 2;
  }
  for (let i = 0; i < 8; i++) { st.cp[i] = TMP_CP[i]; st.co[i] = TMP_CO[i]; }
  for (let i = 0; i < 12; i++) { st.ep[i] = TMP_EP[i]; st.eo[i] = TMP_EO[i]; }
}

/** Applies move `m` (face * 3 + power) to the state. */
export function applyMove(st: CubieState, m: number): void {
  const turns = (m % 3) + 1;
  for (let k = 0; k < turns; k++) applyQuarter(st, (m / 3) | 0);
}

export function isSolved(st: CubieState): boolean {
  for (let i = 0; i < 8; i++) if (st.cp[i] !== i || st.co[i] !== 0) return false;
  for (let i = 0; i < 12; i++) if (st.ep[i] !== i || st.eo[i] !== 0) return false;
  return true;
}

// ---------------------------------------------------------------------------
// Facelets: converting between the 54-letter string and cubie form.
//
// Corner slots in the order URF, UFL, ULB, UBR, DFR, DLF, DBL, DRB; each
// lists its three facelet indices (face * 9 + position, positions 1..9 read
// row by row), U/D facelet first. Edge slots in the order UR, UF, UL, UB,
// DR, DF, DL, DB, FR, FL, BL, BR; the first facelet of each pair carries the
// edge's "primary" colour (U/D for the eight U/D edges, F/B for the four
// middle-slice edges), which fixes the flip convention.
const CORNER_SPOTS: readonly (readonly number[])[] = [
  [8, 9, 20], [6, 18, 38], [0, 36, 47], [2, 45, 11],
  [29, 26, 15], [27, 44, 24], [33, 53, 42], [35, 17, 51],
];
const CORNER_NAMES = ['URF', 'UFL', 'ULB', 'UBR', 'DFR', 'DLF', 'DBL', 'DRB'];
const EDGE_SPOTS: readonly (readonly number[])[] = [
  [5, 10], [7, 19], [3, 37], [1, 46], [32, 16], [28, 25],
  [30, 43], [34, 52], [23, 12], [21, 41], [50, 39], [48, 14],
];
const EDGE_NAMES = ['UR', 'UF', 'UL', 'UB', 'DR', 'DF', 'DL', 'DB', 'FR', 'FL', 'BL', 'BR'];

const CORNER_ID = new Map<string, number>();
for (let j = 0; j < 8; j++) CORNER_ID.set(CORNER_NAMES[j], j);
const EDGE_ID = new Map<string, number>();
for (let j = 0; j < 12; j++) EDGE_ID.set(EDGE_NAMES[j], j);

/** The facelet string of a cubie state (inverse of stateFromFacelets). */
export function stateToFacelets(st: CubieState): string {
  const out = new Array<string>(54);
  for (let f = 0; f < 6; f++) out[9 * f + 4] = FACE_LETTERS[f];
  for (let i = 0; i < 8; i++) {
    const spot = CORNER_SPOTS[i];
    const name = CORNER_NAMES[st.cp[i]];
    for (let n = 0; n < 3; n++) out[spot[(n + st.co[i]) % 3]] = name[n];
  }
  for (let i = 0; i < 12; i++) {
    const spot = EDGE_SPOTS[i];
    const name = EDGE_NAMES[st.ep[i]];
    for (let n = 0; n < 2; n++) out[spot[(n + st.eo[i]) % 2]] = name[n];
  }
  return out.join('');
}

/**
 * The cubie state a facelet string names, or null when no cube can wear it:
 * wrong length or letters, a centre of the wrong colour, a duplicated or
 * missing cubie, or a string that does not round-trip through cubie form.
 */
export function stateFromFacelets(s: string): CubieState | null {
  if (typeof s !== 'string' || !/^[URFDLB]{54}$/.test(s)) return null;
  for (let f = 0; f < 6; f++) if (s[9 * f + 4] !== FACE_LETTERS[f]) return null;
  const st = solvedState();
  const seenC = new Uint8Array(8);
  for (let i = 0; i < 8; i++) {
    const spot = CORNER_SPOTS[i];
    let ori = 0;
    while (ori < 3 && s[spot[ori]] !== 'U' && s[spot[ori]] !== 'D') ori++;
    if (ori === 3) return null;
    const key = s[spot[ori]] + s[spot[(ori + 1) % 3]] + s[spot[(ori + 2) % 3]];
    const j = CORNER_ID.get(key);
    if (j === undefined || seenC[j]) return null;
    seenC[j] = 1;
    st.cp[i] = j;
    st.co[i] = ori;
  }
  const seenE = new Uint8Array(12);
  for (let i = 0; i < 12; i++) {
    const spot = EDGE_SPOTS[i];
    const a = s[spot[0]];
    const b = s[spot[1]];
    let j = EDGE_ID.get(a + b);
    let flip = 0;
    if (j === undefined) {
      j = EDGE_ID.get(b + a);
      flip = 1;
    }
    if (j === undefined || seenE[j]) return null;
    seenE[j] = 1;
    st.ep[i] = j;
    st.eo[i] = flip;
  }
  if (stateToFacelets(st) !== s) return null;
  return st;
}

// ---------------------------------------------------------------------------
// Coordinates.
//
// A "subset coordinate" tracks a chosen set of cubies: which slots they sit
// in, and in what order. Its value packs two ranks:
//   value = combinationRank * k! + permutationRank
// where combinationRank is the combinadic rank of the sorted slot list and
// permutationRank is the Lehmer rank of the cubies in slot order. Two
// flavours of combination rank exist: forward (slots counted from the front,
// so the set sitting in the first k slots ranks 0) and from-the-end (slots
// counted from the back, so the set sitting in the last k slots ranks 0).
// The middle-slice coordinate uses the from-the-end flavour, which makes a
// cube already in G1 — middle edges in the last four slots — rank 0 there,
// exactly what phase 2 wants to see.

function memberFlag(members: readonly number[], size: number): Uint8Array {
  const flag = new Uint8Array(size);
  for (const m of members) flag[m] = 1;
  return flag;
}

/**
 * Rank of a subset coordinate. `perm` is the full permutation array of that
 * piece kind, `members` the tracked cubie ids in ascending order, `nSlots`
 * how many slots count, `fromEnd` which combination flavour to use.
 */
export function subsetRank(
  perm: readonly number[],
  members: readonly number[],
  flag: Uint8Array,
  nSlots: number,
  fromEnd: boolean,
): number {
  const k = members.length;
  let comb = 0;
  const seq: number[] = [];
  if (fromEnd) {
    let found = 0;
    for (let s = nSlots - 1; s >= 0; s--) {
      const v = perm[s];
      if (flag[v]) {
        comb += BINOM[nSlots - 1 - s][found + 1];
        seq.push(v);
        found++;
      }
    }
    seq.reverse(); // Lehmer order is by increasing slot
  } else {
    let found = 0;
    for (let s = 0; s < nSlots; s++) {
      const v = perm[s];
      if (flag[v]) {
        comb += BINOM[s][found + 1];
        seq.push(v);
        found++;
      }
    }
  }
  let prm = 0;
  const rest = members.slice();
  for (let t = 0; t < k; t++) {
    const idx = rest.indexOf(seq[t]);
    prm = prm * (k - t) + idx;
    rest.splice(idx, 1);
  }
  return comb * FACT[k] + prm;
}

/**
 * The member slots of a subset coordinate, in increasing slot order.
 * (Combination part only; the permutation part is decoded separately.)
 */
export function subsetSlots(
  index: number,
  k: number,
  nSlots: number,
  fromEnd: boolean,
): number[] {
  let rest = (index / FACT[k]) | 0;
  const slots = new Array<number>(k);
  if (fromEnd) {
    // Work in q = nSlots - 1 - slot, which grows the same way the rank does.
    let prev = nSlots;
    for (let j = k; j >= 1; j--) {
      let q = j - 1;
      while (q + 1 < prev && BINOM[q + 1][j] <= rest) q++;
      slots[k - j] = nSlots - 1 - q; // j = k first: the smallest slot
      rest -= BINOM[q][j];
      prev = q;
    }
  } else {
    let prev = nSlots;
    for (let j = k; j >= 1; j--) {
      let s = j - 1;
      while (s + 1 < prev && BINOM[s + 1][j] <= rest) s++;
      slots[j - 1] = s; // j = k first: the largest slot
      rest -= BINOM[s][j];
      prev = s;
    }
  }
  return slots;
}

/**
 * Inverse of subsetRank: fills `perm` (length nSlots) with the tracked
 * members at their ranked slots and order, and the remaining cubies, in
 * increasing id order, in the slots left over.
 */
export function subsetUnrank(
  index: number,
  members: readonly number[],
  nSlots: number,
  fromEnd: boolean,
  total: number,
  perm: number[],
): void {
  const k = members.length;
  let prm = index % FACT[k];
  const slots = subsetSlots(index, k, nSlots, fromEnd);
  const rest = members.slice();
  const placed = new Array<number>(k);
  for (let t = 0; t < k; t++) {
    const f = FACT[k - 1 - t];
    const d = (prm / f) | 0;
    prm -= d * f;
    placed[t] = rest[d];
    rest.splice(d, 1);
  }
  const isMemberSlot = new Uint8Array(nSlots);
  for (const s of slots) isMemberSlot[s] = 1;
  const isMemberCubie = new Uint8Array(total);
  for (const m of members) isMemberCubie[m] = 1;
  let nextOther = 0;
  for (let s = 0; s < nSlots; s++) {
    if (isMemberSlot[s]) continue;
    while (isMemberCubie[nextOther]) nextOther++;
    perm[s] = nextOther;
    nextOther++;
  }
  for (let t = 0; t < k; t++) perm[slots[t]] = placed[t];
}

// The tracked sets. Middle edges FR, FL, BL, BR (ids 8..11); the six U/D
// edges UR..DF (0..5); its two halves; the six corners URF..DLF (0..5).
const MID_MEMBERS = [8, 9, 10, 11];
const MID_FLAG = memberFlag(MID_MEMBERS, 12);
const UD6_MEMBERS = [0, 1, 2, 3, 4, 5];
const UD6_FLAG = memberFlag(UD6_MEMBERS, 12);
const UD3A_MEMBERS = [0, 1, 2];
const UD3A_FLAG = memberFlag(UD3A_MEMBERS, 12);
const UD3B_MEMBERS = [3, 4, 5];
const UD3B_FLAG = memberFlag(UD3B_MEMBERS, 12);
const CORNER6_MEMBERS = [0, 1, 2, 3, 4, 5];
const CORNER6_FLAG = memberFlag(CORNER6_MEMBERS, 8);

// Coordinate readers. frToBr runs 0..11879 (= 495 * 24); in G1 its value is
// below 24, the permutation of the middle edges inside their slice.
export function frToBrOf(st: CubieState): number {
  return subsetRank(st.ep, MID_MEMBERS, MID_FLAG, 12, true);
}
export function urfToDlfOf(st: CubieState): number {
  return subsetRank(st.cp, CORNER6_MEMBERS, CORNER6_FLAG, 8, false);
}
export function urToDfOf(st: CubieState): number {
  return subsetRank(st.ep, UD6_MEMBERS, UD6_FLAG, 12, false);
}
export function urToUlOf(st: CubieState): number {
  return subsetRank(st.ep, UD3A_MEMBERS, UD3A_FLAG, 12, false);
}
export function ubToDfOf(st: CubieState): number {
  return subsetRank(st.ep, UD3B_MEMBERS, UD3B_FLAG, 12, false);
}

// Coordinate writers (used only while building the move tables).
function setFrToBr(st: CubieState, v: number): void {
  subsetUnrank(v, MID_MEMBERS, 12, true, 12, st.ep);
}
function setUrfToDlf(st: CubieState, v: number): void {
  subsetUnrank(v, CORNER6_MEMBERS, 8, false, 8, st.cp);
}
function setUrToDf(st: CubieState, v: number): void {
  subsetUnrank(v, UD6_MEMBERS, 12, false, 12, st.ep);
}
function setUrToUl(st: CubieState, v: number): void {
  subsetUnrank(v, UD3A_MEMBERS, 12, false, 12, st.ep);
}
function setUbToDf(st: CubieState, v: number): void {
  subsetUnrank(v, UD3B_MEMBERS, 12, false, 12, st.ep);
}

// Corner twist as a base-3 number over co[0..6]; co[7] follows from the
// twist sum being 0 mod 3. Edge flip as a base-2 number over eo[0..10];
// eo[11] follows from the flip sum being even.
export function twistOf(st: CubieState): number {
  let v = 0;
  for (let i = 0; i < 7; i++) v = v * 3 + st.co[i];
  return v;
}
export function setTwist(st: CubieState, v: number): void {
  let sum = 0;
  for (let i = 6; i >= 0; i--) {
    st.co[i] = v % 3;
    sum += st.co[i];
    v = (v / 3) | 0;
  }
  st.co[7] = (3 - (sum % 3)) % 3;
}
export function flipOf(st: CubieState): number {
  let v = 0;
  for (let i = 0; i < 11; i++) v = v * 2 + st.eo[i];
  return v;
}
export function setFlip(st: CubieState, v: number): void {
  let sum = 0;
  for (let i = 10; i >= 0; i--) {
    st.eo[i] = v % 2;
    sum += st.eo[i];
    v = (v / 2) | 0;
  }
  st.eo[11] = sum % 2;
}

/** Parity (0 even, 1 odd) of the corner permutation, by inversion count. */
export function cornerParityOf(st: CubieState): number {
  let s = 0;
  for (let i = 7; i >= 1; i--) {
    for (let j = i - 1; j >= 0; j--) if (st.cp[j] > st.cp[i]) s++;
  }
  return s % 2;
}

// ---------------------------------------------------------------------------
// Tables, built once at runtime.
//
// Move tables: for every value of a coordinate and every one of the 18
// moves, the coordinate's value after that move. Each is built by decoding
// the coordinate into a cubie state, turning one face three times (recording
// after each quarter turn), and turning it a fourth time to restore the
// state — so one state object serves the whole table.
//
// Pruning tables: breadth-first distances from the solved value of a pair
// of coordinates, used as admissible heuristics. The phase-1 pair is
// (slice, twist) and (slice, flip), where slice is the combination part of
// the middle-edge coordinate; the phase-2 pairs are (middle permutation,
// corner permutation, parity) and (middle permutation, U/D-edge permutation,
// parity). A table entry of 255 means "not reached yet" during the build.

const N_TWIST = 2187;
const N_FLIP = 2048;
const N_MID = 11880; // 495 slice combinations * 24 permutations
const N_SLICE = 495;
const N_MIDPERM = 24;
const N_CORNER6 = 20160;
const N_EDGE6 = 20160;
const N_EDGE3 = 1320;
const N_HALF3 = 336; // an edge triple inside G1: C(8,3) * 3!
const N_PARITY = 2;

/** Phase 2's moves: U, U2, U', R2, F2, D, D2, D', L2, B2. */
const G1_MOVES = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];
const IS_G1_MOVE = new Uint8Array(18);
for (const m of G1_MOVES) IS_G1_MOVE[m] = 1;

function buildMoveTable(
  size: number,
  setCoord: (st: CubieState, v: number) => void,
  getCoord: (st: CubieState) => number,
): Int32Array {
  const tab = new Int32Array(size * 18);
  const st = solvedState();
  for (let v = 0; v < size; v++) {
    resetState(st);
    setCoord(st, v);
    for (let f = 0; f < 6; f++) {
      for (let p = 0; p < 3; p++) {
        applyQuarter(st, f);
        tab[v * 18 + f * 3 + p] = getCoord(st);
      }
      applyQuarter(st, f);
    }
  }
  return tab;
}

function buildPruningTable(
  size: number,
  moves: readonly number[],
  next: (i: number, m: number) => number,
): Uint8Array {
  const tab = new Uint8Array(size).fill(255);
  tab[0] = 0;
  let done = 1;
  for (let depth = 0; done < size; depth++) {
    if (depth > 40) throw new Error('pruning table: unreachable states remain');
    for (let i = 0; i < size; i++) {
      if (tab[i] !== depth) continue;
      for (let k = 0; k < moves.length; k++) {
        const j = next(i, moves[k]);
        if (tab[j] === 255) {
          tab[j] = depth + 1;
          done++;
        }
      }
    }
  }
  return tab;
}

export type Tables = {
  twistTab: Int32Array;
  flipTab: Int32Array;
  midTab: Int32Array;
  cornerTab: Int32Array;
  edge6Tab: Int32Array;
  edge3aTab: Int32Array;
  edge3bTab: Int32Array;
  mergeTab: Int32Array;
  pruneSliceFlip: Uint8Array;
  pruneSliceTwist: Uint8Array;
  pruneCorner: Uint8Array;
  pruneEdge: Uint8Array;
};

export function buildTables(): Tables {
  const twistTab = buildMoveTable(N_TWIST, setTwist, twistOf);
  const flipTab = buildMoveTable(N_FLIP, setFlip, flipOf);
  const midTab = buildMoveTable(N_MID, setFrToBr, frToBrOf);
  const cornerTab = buildMoveTable(N_CORNER6, setUrfToDlf, urfToDlfOf);
  const edge6Tab = buildMoveTable(N_EDGE6, setUrToDf, urToDfOf);
  const edge3aTab = buildMoveTable(N_EDGE3, setUrToUl, urToUlOf);
  const edge3bTab = buildMoveTable(N_EDGE3, setUbToDf, ubToDfOf);

  // Merge: two edge triples (UR/UF/UL and UB/DR/DF) inside G1 combine into
  // the six-edge coordinate. A pair that claims the same slot is impossible.
  const mergeTab = new Int32Array(N_HALF3 * N_HALF3).fill(-1);
  for (let x = 0; x < N_HALF3; x++) {
    const slotsA = subsetSlots(x, 3, 12, false);
    for (let y = 0; y < N_HALF3; y++) {
      const slotsB = subsetSlots(y, 3, 12, false);
      const taken = new Uint8Array(8);
      let clash = false;
      for (const s of slotsA) taken[s] = 1;
      for (const s of slotsB) {
        if (taken[s]) { clash = true; break; }
      }
      if (clash) continue;
      // Rebuild a G1 edge state: triples in place, DL/DB (6, 7) filling the
      // free U/D slots in order, middle edges (8..11) in their own slots.
      const ep = new Array<number>(12);
      for (let s = 0; s < 8; s++) ep[s] = -1;
      for (let s = 8; s < 12; s++) ep[s] = s;
      const st = solvedState();
      subsetUnrank(x, UD3A_MEMBERS, 12, false, 12, st.ep);
      for (const s of slotsA) ep[s] = st.ep[s];
      subsetUnrank(y, UD3B_MEMBERS, 12, false, 12, st.ep);
      for (const s of slotsB) ep[s] = st.ep[s];
      let nextFree = 6;
      for (let s = 0; s < 8; s++) {
        if (ep[s] === -1) { ep[s] = nextFree; nextFree++; }
      }
      st.ep = ep;
      mergeTab[x * N_HALF3 + y] = urToDfOf(st);
    }
  }

  const allMoves = Array.from({ length: 18 }, (_, m) => m);
  // Phase-1 pruning: index = coord * 495 + slice. The slice after a move is
  // found from the representative middle coordinate slice * 24 (permutation
  // part 0): only the combination matters for where the slice edges land.
  const pruneSliceFlip = buildPruningTable(N_FLIP * N_SLICE, allMoves, (i, m) => {
    const slice = i % N_SLICE;
    const flip = (i / N_SLICE) | 0;
    return flipTab[flip * 18 + m] * N_SLICE + ((midTab[slice * 24 * 18 + m] / 24) | 0);
  });
  const pruneSliceTwist = buildPruningTable(N_TWIST * N_SLICE, allMoves, (i, m) => {
    const slice = i % N_SLICE;
    const twist = (i / N_SLICE) | 0;
    return twistTab[twist * 18 + m] * N_SLICE + ((midTab[slice * 24 * 18 + m] / 24) | 0);
  });
  // Phase-2 pruning: index = ((coord * 24 + midPerm) * 2 + parity). Inside
  // G1 the middle coordinate is just its permutation part (0..23), so the
  // move table can be indexed by it directly.
  const pruneCorner = buildPruningTable(N_CORNER6 * N_MIDPERM * N_PARITY, G1_MOVES, (i, m) => {
    const parity = i % 2;
    const mid = ((i / 2) | 0) % N_MIDPERM;
    const c = (i / 2 / N_MIDPERM) | 0;
    return (cornerTab[c * 18 + m] * N_MIDPERM + midTab[mid * 18 + m]) * 2 + (parity ^ ((m % 3 === 1) ? 0 : 1));
  });
  const pruneEdge = buildPruningTable(N_EDGE6 * N_MIDPERM * N_PARITY, G1_MOVES, (i, m) => {
    const parity = i % 2;
    const mid = ((i / 2) | 0) % N_MIDPERM;
    const c = (i / 2 / N_MIDPERM) | 0;
    return (edge6Tab[c * 18 + m] * N_MIDPERM + midTab[mid * 18 + m]) * 2 + (parity ^ ((m % 3 === 1) ? 0 : 1));
  });

  return {
    twistTab, flipTab, midTab, cornerTab, edge6Tab, edge3aTab, edge3bTab,
    mergeTab, pruneSliceFlip, pruneSliceTwist, pruneCorner, pruneEdge,
  };
}

let CACHED_TABLES: Tables | null = null;
export function tables(): Tables {
  if (CACHED_TABLES === null) CACHED_TABLES = buildTables();
  return CACHED_TABLES;
}

// ---------------------------------------------------------------------------
// The search.
//
// Two nested iterative-deepening searches. Phase 1 deepens its depth d1 from
// 0 upward; every time it reaches G1 it hands the state to phase 2, which
// deepens d2 from its heuristic minimum upward while the total stays below
// the best length found so far. A solution shorter than the best replaces
// it, and the search goes on until the node budget runs out — the first
// solution is almost never the shortest, and the extra nodes are what beat
// the house baseline, which stops at its first solution.
//
// Move order is fixed, so the search is deterministic. After a move of face
// f the next move may not repeat f, and may not use f's opposite face in
// the "wrong" order (D after U is allowed, U after D is not: opposite faces
// commute, so one order covers both). This prunes duplicate sequences
// without losing any solution.
const NEXT_MOVES_1: Int8Array[] = Array.from({ length: 7 }, (_, last) => {
  const out: number[] = [];
  for (let face = 0; face < 6; face++) {
    if (last === 6 || (face !== last && face !== last - 3)) {
      for (let p = 0; p < 3; p++) out.push(face * 3 + p);
    }
  }
  return Int8Array.from(out);
});
const NEXT_MOVES_2: Int8Array[] = Array.from({ length: 7 }, (_, last) =>
  Int8Array.from(G1_MOVES.filter((m) => last === 6 || (((m / 3) | 0) !== last && ((m / 3) | 0) !== last - 3))),
);

export type SolveResult = { moves: number[] | null; nodes: number };

/**
 * The shortest solution of `start` this search finds within `budget`
 * nodes and MAX_LEN moves, or null when none fits. The search counts
 * nodes, never the clock, so it is fully deterministic.
 */
export function solveCube(start: CubieState, budget: number): SolveResult {
  const t = tables();
  const flip0 = flipOf(start);
  const twist0 = twistOf(start);
  const mid0 = frToBrOf(start);
  const slice0 = (mid0 / 24) | 0;
  const parity0 = cornerParityOf(start);
  const corner0 = urfToDlfOf(start);
  const edgeA0 = urToUlOf(start);
  const edgeB0 = ubToDfOf(start);

  const path = new Int8Array(64);
  let best: number[] | null = null;
  let bestLen = MAX_LEN + 1;
  let spent = 0;
  let stopped = false;

  // Admissible distance-to-go estimates from the pruning tables.
  const dist1 = (flip: number, twist: number, slice: number): number => {
    const a = t.pruneSliceFlip[flip * N_SLICE + slice];
    const b = t.pruneSliceTwist[twist * N_SLICE + slice];
    return a > b ? a : b;
  };
  const dist2 = (edge6: number, corner: number, mid: number, parity: number): number => {
    const a = t.pruneEdge[(edge6 * N_MIDPERM + mid) * 2 + parity];
    const b = t.pruneCorner[(corner * N_MIDPERM + mid) * 2 + parity];
    return a > b ? a : b;
  };
  // A quarter turn of any face is a 4-cycle of corners (odd), a half turn
  // is even: parity flips exactly on the quarter turns.
  const flipParity = (parity: number, m: number): number =>
    parity ^ ((m % 3 === 1) ? 0 : 1);

  function phase2(
    depth: number, togo: number,
    edge6: number, corner: number, mid: number, parity: number, last: number,
  ): boolean {
    if (++spent > budget) { stopped = true; return false; }
    if (togo === 0) return dist2(edge6, corner, mid, parity) === 0;
    if (dist2(edge6, corner, mid, parity) > togo) return false;
    const next = NEXT_MOVES_2[last];
    for (let k = 0; k < next.length; k++) {
      const m = next[k];
      path[depth] = m;
      if (phase2(
        depth + 1, togo - 1,
        t.edge6Tab[edge6 * 18 + m], t.cornerTab[corner * 18 + m],
        t.midTab[mid * 18 + m], flipParity(parity, m), (m / 3) | 0,
      )) return true;
      if (stopped) return false;
    }
    return false;
  }

  function tryPhase2(d1: number): void {
    // Replay the phase-1 path through the tables to reach the G1 state.
    let corner = corner0;
    let mid = mid0;
    let parity = parity0;
    let edgeA = edgeA0;
    let edgeB = edgeB0;
    for (let i = 0; i < d1; i++) {
      const m = path[i];
      corner = t.cornerTab[corner * 18 + m];
      mid = t.midTab[mid * 18 + m];
      parity = flipParity(parity, m);
      edgeA = t.edge3aTab[edgeA * 18 + m];
      edgeB = t.edge3bTab[edgeB * 18 + m];
    }
    const edge6 = t.mergeTab[edgeA * N_HALF3 + edgeB];
    if (edge6 < 0) return; // not a G1 state after all
    const last = d1 === 0 ? 6 : (path[d1 - 1] / 3) | 0;
    const min2 = dist2(edge6, corner, mid, parity);
    for (let d2 = min2; d1 + d2 < bestLen; d2++) {
      if (phase2(d1, d2, edge6, corner, mid, parity, last)) {
        best = Array.from(path.subarray(0, d1 + d2));
        bestLen = d1 + d2;
        return;
      }
      if (stopped) return;
    }
  }

  function phase1(
    depth: number, togo: number,
    flip: number, twist: number, slice: number, last: number,
  ): void {
    if (++spent > budget) { stopped = true; return; }
    if (togo === 0) {
      // Reached G1. Skip when the last phase-1 move is itself a G1 move:
      // that solution is found again with a shorter phase 1.
      if (dist1(flip, twist, slice) === 0 &&
          (depth === 0 || !IS_G1_MOVE[path[depth - 1]])) {
        tryPhase2(depth);
      }
      return;
    }
    if (dist1(flip, twist, slice) > togo) return;
    const next = NEXT_MOVES_1[last];
    for (let k = 0; k < next.length; k++) {
      const m = next[k];
      path[depth] = m;
      phase1(
        depth + 1, togo - 1,
        t.flipTab[flip * 18 + m], t.twistTab[twist * 18 + m],
        (t.midTab[slice * 24 * 18 + m] / 24) | 0, (m / 3) | 0,
      );
      if (stopped) return;
    }
  }

  for (let d1 = 0; d1 < bestLen && !stopped; d1++) {
    phase1(0, d1, flip0, twist0, slice0, 6);
  }
  return { moves: best, nodes: Math.min(spent, budget) };
}

export function moveName(m: number): string {
  return FACE_LETTERS[(m / 3) | 0] + ['', '2', "'"][m % 3];
}

// ---------------------------------------------------------------------------
// Driver: one run answers every instance in the input directory.
//
// Layout: <input>/<id>/cube.txt in, <output>/<id>/solution.txt out, with
// <id> ranging over the sorted directory names (i001..i010 on a set). The
// directories come from MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR when set,
// else /input and /output. Progress goes to stderr; only the answer files
// are the program's output.

function runDriver(): void {
  const inputDir = process.env.MAKEFUN_INPUT_DIR ?? '/input';
  const outputDir = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
  tables(); // build once, before the first cube
  for (const id of readdirSync(inputDir).sort()) {
    const text = readFileSync(join(inputDir, id, 'cube.txt'), 'utf8').trim();
    const start = stateFromFacelets(text);
    if (start === null) throw new Error(`${id}/cube.txt names no cube`);
    const { moves, nodes } = solveCube(start, NODE_BUDGET);
    mkdirSync(join(outputDir, id), { recursive: true });
    writeFileSync(
      join(outputDir, id, 'solution.txt'),
      (moves ?? []).map(moveName).join(' ') + '\n',
    );
    process.stderr.write(
      `${id}: ${moves === null ? 'no solution' : `${moves.length} moves`} (${nodes} nodes)\n`,
    );
  }
}

// Run the driver only when this file is the program being executed, not
// when it is imported (tests import the solver above without solving).
const invokedDirectly =
  typeof process.argv[1] === 'string' &&
  (process.argv[1] === fileURLToPath(import.meta.url) ||
    process.argv[1].endsWith('/main.ts'));
if (invokedDirectly) runDriver();
