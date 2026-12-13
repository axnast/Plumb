import type { Kernel, KernelMesh } from './kernel';

type Point3 = [number, number, number];

function addFace(
  positions: number[],
  normals: number[],
  indices: number[],
  normal: Point3,
  corners: [Point3, Point3, Point3, Point3],
): void {
  const base = positions.length / 3;
  for (const corner of corners) {
    positions.push(corner[0], corner[1], corner[2]);
    normals.push(normal[0], normal[1], normal[2]);
  }
  indices.push(base, base + 1, base + 2, base, base + 2, base + 3);
}

function boxMesh(dx: number, dy: number, dz: number): KernelMesh {
  const hx = dx / 2;
  const hy = dy / 2;
  const hz = dz / 2;
  const positions: number[] = [];
  const normals: number[] = [];
  const indices: number[] = [];

  addFace(positions, normals, indices, [1, 0, 0], [
    [hx, -hy, -hz],
    [hx, hy, -hz],
    [hx, hy, hz],
    [hx, -hy, hz],
  ]);
  addFace(positions, normals, indices, [-1, 0, 0], [
    [-hx, -hy, hz],
    [-hx, hy, hz],
    [-hx, hy, -hz],
    [-hx, -hy, -hz],
  ]);
  addFace(positions, normals, indices, [0, 1, 0], [
    [-hx, hy, hz],
    [hx, hy, hz],
    [hx, hy, -hz],
    [-hx, hy, -hz],
  ]);
  addFace(positions, normals, indices, [0, -1, 0], [
    [-hx, -hy, -hz],
    [hx, -hy, -hz],
    [hx, -hy, hz],
    [-hx, -hy, hz],
  ]);
  addFace(positions, normals, indices, [0, 0, 1], [
    [-hx, -hy, hz],
    [hx, -hy, hz],
    [hx, hy, hz],
    [-hx, hy, hz],
  ]);
  addFace(positions, normals, indices, [0, 0, -1], [
    [-hx, hy, -hz],
    [hx, hy, -hz],
    [hx, -hy, -hz],
    [-hx, -hy, -hz],
  ]);

  return {
    positions: new Float32Array(positions),
    normals: new Float32Array(normals),
    indices: new Uint32Array(indices),
  };
}

function boxStl(dx: number, dy: number, dz: number): Uint8Array {
  const mesh = boxMesh(dx, dy, dz);
  const triangleCount = mesh.indices.length / 3;
  const buffer = new ArrayBuffer(84 + triangleCount * 50);
  const view = new DataView(buffer);
  const header = new TextEncoder().encode('Plumb binary STL (TypeScript fallback)');
  new Uint8Array(buffer, 0, 80).set(header.slice(0, 80));
  view.setUint32(80, triangleCount, true);

  let offset = 84;
  for (let t = 0; t < triangleCount; t += 1) {
    const ia = mesh.indices[t * 3]!;
    const ib = mesh.indices[t * 3 + 1]!;
    const ic = mesh.indices[t * 3 + 2]!;
    const a: Point3 = [
      mesh.positions[ia * 3]!,
      mesh.positions[ia * 3 + 1]!,
      mesh.positions[ia * 3 + 2]!,
    ];
    const b: Point3 = [
      mesh.positions[ib * 3]!,
      mesh.positions[ib * 3 + 1]!,
      mesh.positions[ib * 3 + 2]!,
    ];
    const c: Point3 = [
      mesh.positions[ic * 3]!,
      mesh.positions[ic * 3 + 1]!,
      mesh.positions[ic * 3 + 2]!,
    ];

    const ux = b[0] - a[0];
    const uy = b[1] - a[1];
    const uz = b[2] - a[2];
    const vx = c[0] - a[0];
    const vy = c[1] - a[1];
    const vz = c[2] - a[2];
    let nx = uy * vz - uz * vy;
    let ny = uz * vx - ux * vz;
    let nz = ux * vy - uy * vx;
    const length = Math.hypot(nx, ny, nz) || 1;
    nx /= length;
    ny /= length;
    nz /= length;

    view.setFloat32(offset, nx, true);
    view.setFloat32(offset + 4, ny, true);
    view.setFloat32(offset + 8, nz, true);
    offset += 12;
    for (const p of [a, b, c]) {
      view.setFloat32(offset, p[0], true);
      view.setFloat32(offset + 4, p[1], true);
      view.setFloat32(offset + 8, p[2], true);
      offset += 12;
    }
    view.setUint16(offset, 0, true);
    offset += 2;
  }

  return new Uint8Array(buffer);
}

interface ParsedSpec {
  type: string;
  params: number[];
}

function parseSpec(spec: unknown): ParsedSpec {
  if (typeof spec !== 'object' || spec === null) {
    throw new Error('primitive spec must be an object');
  }
  const record = spec as Record<string, unknown>;
  const type = typeof record.type === 'string' ? record.type : '';
  const rawParams = Array.isArray(record.params) ? record.params : [];
  const params = rawParams.map((value) => (typeof value === 'number' ? value : Number.NaN));
  return { type, params };
}

function paramAt(spec: ParsedSpec, index: number, fallback: number): number {
  const value = spec.params[index];
  return typeof value === 'number' && Number.isFinite(value) && value > 0 ? value : fallback;
}

/**
 * Box-only approximation of a primitive spec: returns box dimensions.
 *
 * The fallback renderer can only draw boxes, so non-box primitives are shown
 * as their bounding box (cylinder/cone: diameter by height, sphere:
 * diameter cube, torus: overall width by tube height). Missing or invalid
 * params fall back to the same defaults the UI uses.
 */
function approxBoxDims(spec: ParsedSpec): [number, number, number] {
  switch (spec.type) {
    case 'box':
      return [
        paramAt(spec, 0, 60),
        paramAt(spec, 1, 40),
        paramAt(spec, 2, 30),
      ];
    case 'cylinder': {
      const r = paramAt(spec, 0, 25);
      const h = paramAt(spec, 1, 60);
      return [2 * r, 2 * r, h];
    }
    case 'cone': {
      const r = Math.max(paramAt(spec, 0, 35), paramAt(spec, 1, 15));
      const h = paramAt(spec, 2, 60);
      return [2 * r, 2 * r, h];
    }
    case 'sphere': {
      const r = paramAt(spec, 0, 30);
      return [2 * r, 2 * r, 2 * r];
    }
    case 'torus': {
      const outer = paramAt(spec, 0, 40) + paramAt(spec, 1, 12);
      return [2 * outer, 2 * outer, 2 * paramAt(spec, 1, 12)];
    }
    default:
      throw new Error(`unknown primitive type: ${spec.type || '(missing)'}`);
  }
}

function primitiveMesh(spec: unknown): KernelMesh {
  const [dx, dy, dz] = approxBoxDims(parseSpec(spec));
  return boxMesh(dx, dy, dz);
}

function primitiveStl(spec: unknown): Uint8Array {
  const [dx, dy, dz] = approxBoxDims(parseSpec(spec));
  return boxStl(dx, dy, dz);
}

/**
 * Edge dress-up is not available in the fallback.
 *
 * The fallback renders primitives as bounding boxes and booleans as solid A
 * (no mesh CSG — see `booleanMesh`), so there is no B-rep or solid mesh to
 * fillet/chamfer. Throw the same explicit message `main.ts` uses in its
 * presence guard, so any caller gets this unsupported error through the
 * viewer's error label instead of a `TypeError` for a missing method.
 */
function dressupUnsupported(): never {
  throw new Error(
    'Edge dress-up needs the Rust/WASM kernel — the TypeScript fallback cannot fillet/chamfer.',
  );
}

function requestA(req: unknown): ParsedSpec {
  if (typeof req !== 'object' || req === null) {
    throw new Error('boolean request must be an object');
  }
  return parseSpec((req as Record<string, unknown>).a);
}

/**
 * Boolean fallback geometry: just solid A (as its box approximation).
 *
 * A real CSG is not attempted in TypeScript; the viewer shows the fallback
 * notice and the volume readout still gives the exact box/box answer below.
 */
function booleanMesh(req: unknown): KernelMesh {
  return primitiveMesh(requestA(req));
}

function booleanStl(req: unknown): Uint8Array {
  return primitiveStl(requestA(req));
}

/**
 * Analytic box/box CSG volume for axis-aligned boxes, or NaN when it does not
 * apply (non-box specs, a rotated B, or a malformed request) — the UI then
 * shows '—'. Boxes are centred at the origin; B is offset by `b_translation`.
 */
function booleanVolume(req: unknown): number {
  try {
    if (typeof req !== 'object' || req === null) {
      return Number.NaN;
    }
    const record = req as Record<string, unknown>;
    const op = record.op;
    if (op !== 'union' && op !== 'subtract' && op !== 'intersect') {
      return Number.NaN;
    }
    const a = parseSpec(record.a);
    const b = parseSpec(record.b);
    if (a.type !== 'box' || b.type !== 'box') {
      return Number.NaN;
    }
    const adims: [number, number, number] = [
      paramAt(a, 0, 60),
      paramAt(a, 1, 40),
      paramAt(a, 2, 30),
    ];
    const bdims: [number, number, number] = [
      paramAt(b, 0, 60),
      paramAt(b, 1, 40),
      paramAt(b, 2, 30),
    ];

    const rotation = record.b_rotation_deg;
    if (Array.isArray(rotation)) {
      const angle = typeof rotation[3] === 'number' ? rotation[3] : 0;
      if (angle !== 0) {
        return Number.NaN;
      }
    }

    const translation = Array.isArray(record.b_translation) ? record.b_translation : [];
    const offset = [0, 1, 2].map((axis) =>
      typeof translation[axis] === 'number' ? (translation[axis] as number) : 0,
    );

    let overlap = 1;
    for (let axis = 0; axis < 3; axis += 1) {
      const aHalf = adims[axis]! / 2;
      const bHalf = bdims[axis]! / 2;
      const centre = offset[axis]!;
      const lo = Math.max(-aHalf, centre - bHalf);
      const hi = Math.min(aHalf, centre + bHalf);
      overlap *= Math.max(0, hi - lo);
    }
    const volA = adims[0] * adims[1] * adims[2];
    const volB = bdims[0] * bdims[1] * bdims[2];
    switch (op) {
      case 'union':
        return volA + volB - overlap;
      case 'subtract':
        return volA - overlap;
      default:
        return overlap;
    }
  } catch {
    return Number.NaN;
  }
}

export function fallbackKernel(): Kernel {
  return {
    version: '0.4.0-ts',
    source: 'fallback',
    boxMesh,
    boxStl,
    primitiveMesh,
    booleanMesh,
    booleanVolume,
    booleanStl,
    primitiveStl,
    dressupMesh: dressupUnsupported,
    dressupStl: dressupUnsupported,
  };
}
