export interface KernelMesh {
  positions: Float32Array;
  normals: Float32Array;
  indices: Uint32Array;
}

/** A primitive request, e.g. `{ type: 'cylinder', params: [25, 60] }`. */
export interface PrimitiveSpec {
  type: string;
  params: number[];
}

/** A boolean request between two primitives; B is placed by translation/rotation. */
export interface BooleanRequest {
  a: PrimitiveSpec;
  b: PrimitiveSpec;
  op: 'union' | 'subtract' | 'intersect';
  b_translation: [number, number, number];
  /** [axisX, axisY, axisZ, angleDegrees] */
  b_rotation_deg: [number, number, number, number];
}

/**
 * An edge dress-up request on one primitive.
 *
 * `size` is the fillet radius, or the equal-leg chamfer distance;
 * `distances` (chamfer only) gives the two legs [d1, d2] instead.
 * Eligible edges are chosen in Rust: box fillet rounds the four upright
 * edges, box chamfer cuts all twelve, cylinder/cone dress both rims;
 * sphere/torus are rejected with an error.
 */
export interface DressupRequest {
  spec: PrimitiveSpec;
  op: 'fillet' | 'chamfer';
  size: number;
  distances?: [number, number];
}

export interface Kernel {
  readonly version: string;
  readonly source: 'wasm' | 'fallback';
  boxMesh(dx: number, dy: number, dz: number): KernelMesh;
  boxStl(dx: number, dy: number, dz: number): Uint8Array;
  primitiveMesh(spec: unknown): KernelMesh;
  booleanMesh(req: unknown): KernelMesh;
  booleanVolume(req: unknown): number;
  booleanStl(req: unknown): Uint8Array;
  primitiveStl(spec: unknown): Uint8Array;
  /**
   * Optional: only the WASM kernel can dress edges. The TypeScript
   * fallback (`fallback.ts`) implements these as explicit unsupported
   * errors (its primitives are bounding-box approximations with no mesh
   * CSG to dress), and `loadKernel` does the same for a stale wasm build
   * without the exports. Callers should still check for presence and
   * surface a friendly error, as `main.ts` does.
   */
  dressupMesh?(req: unknown): KernelMesh;
  dressupStl?(req: unknown): Uint8Array;
}

interface WasmMesh {
  positions: Float32Array;
  normals: Float32Array;
  indices: Uint32Array;
}

interface WasmModule {
  default: () => Promise<unknown>;
  version: () => string;
  box_mesh: (dx: number, dy: number, dz: number) => WasmMesh;
  box_stl: (dx: number, dy: number, dz: number) => Uint8Array;
  // Optional: present only in wasm builds that export the primitive/boolean
  // API. A stale `public/wasm` build lacks them and we fall back per-method.
  primitive_mesh?: (spec: string) => WasmMesh;
  primitive_stl?: (spec: string) => Uint8Array;
  boolean_mesh?: (request: string) => WasmMesh;
  boolean_stl?: (request: string) => Uint8Array;
  boolean_volume?: (request: string) => number;
  dressup_mesh?: (request: string) => WasmMesh;
  dressup_stl?: (request: string) => Uint8Array;
}

function dressupUnavailable(): never {
  throw new Error(
    'edge dress-up needs a rebuilt WASM kernel (dressup_mesh export missing) — ' +
      'rebuild public/wasm with wasm-pack, or use the box/boolean controls',
  );
}

function toKernelMesh(mesh: WasmMesh): KernelMesh {
  return {
    positions: mesh.positions,
    normals: mesh.normals,
    indices: mesh.indices,
  };
}

/**
 * Load the Rust/WASM kernel if it was built into `public/wasm`, otherwise fall
 * back to a TypeScript box generator so the viewer always runs.
 *
 * If the wasm build predates the primitive/boolean exports (the copy in
 * `public/wasm` is stale until it is rebuilt with `wasm-pack`), the box calls
 * still use WASM and only the new methods use the TypeScript fallback.
 */
export async function loadKernel(): Promise<Kernel> {
  const url = `${import.meta.env.BASE_URL}wasm/plumb_wasm.js`;
  try {
    const module = (await import(/* @vite-ignore */ url)) as WasmModule;
    await module.default();
    if (typeof module.box_mesh !== 'function') {
      throw new Error('wasm module does not export box_mesh');
    }
    const version = module.version();

    const hasPrimitive = typeof module.primitive_mesh === 'function';
    const hasBoolean =
      typeof module.boolean_mesh === 'function' && typeof module.boolean_volume === 'function';
    const fallback =
      hasPrimitive && hasBoolean
        ? null
        : (await import('./fallback')).fallbackKernel();

    return {
      version,
      source: 'wasm',
      boxMesh: (dx, dy, dz) => toKernelMesh(module.box_mesh(dx, dy, dz)),
      boxStl: (dx, dy, dz) => module.box_stl(dx, dy, dz),
      primitiveMesh: hasPrimitive
        ? (spec) => toKernelMesh(module.primitive_mesh!(JSON.stringify(spec)))
        : (spec) => fallback!.primitiveMesh(spec),
      primitiveStl: hasPrimitive && typeof module.primitive_stl === 'function'
        ? (spec) => module.primitive_stl!(JSON.stringify(spec))
        : (spec) => fallback!.primitiveStl(spec),
      booleanMesh: hasBoolean
        ? (req) => toKernelMesh(module.boolean_mesh!(JSON.stringify(req)))
        : (req) => fallback!.booleanMesh(req),
      booleanVolume: hasBoolean
        ? (req) => module.boolean_volume!(JSON.stringify(req))
        : (req) => fallback!.booleanVolume(req),
      booleanStl: hasBoolean && typeof module.boolean_stl === 'function'
        ? (req) => module.boolean_stl!(JSON.stringify(req))
        : (req) => fallback!.booleanStl(req),
      // No TypeScript fallback for dress-up: a stale wasm build (or the
      // fallback kernel) surfaces an explicit error instead of a wrong shape.
      dressupMesh:
        typeof module.dressup_mesh === 'function'
          ? (req) => toKernelMesh(module.dressup_mesh!(JSON.stringify(req)))
          : dressupUnavailable,
      dressupStl:
        typeof module.dressup_stl === 'function'
          ? (req) => module.dressup_stl!(JSON.stringify(req))
          : dressupUnavailable,
    };
  } catch (error) {
    console.warn('[plumb] wasm kernel unavailable, using the TypeScript fallback:', error);
    const { fallbackKernel } = await import('./fallback');
    return fallbackKernel();
  }
}
