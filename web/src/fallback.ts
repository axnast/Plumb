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

export function fallbackKernel(): Kernel {
  return {
    version: '0.4.0-ts',
    source: 'fallback',
    boxMesh,
    boxStl,
  };
}
