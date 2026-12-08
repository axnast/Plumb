export interface KernelMesh {
  positions: Float32Array;
  normals: Float32Array;
  indices: Uint32Array;
}

export interface Kernel {
  readonly version: string;
  readonly source: 'wasm' | 'fallback';
  boxMesh(dx: number, dy: number, dz: number): KernelMesh;
  boxStl(dx: number, dy: number, dz: number): Uint8Array;
}

interface WasmModule {
  default: () => Promise<unknown>;
  version: () => string;
  box_mesh: (dx: number, dy: number, dz: number) => KernelMesh;
  box_stl: (dx: number, dy: number, dz: number) => Uint8Array;
}

/**
 * Load the Rust/WASM kernel if it was built into `public/wasm`, otherwise fall
 * back to a TypeScript box generator so the viewer always runs.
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
    return {
      version,
      source: 'wasm',
      boxMesh: (dx, dy, dz) => {
        const mesh = module.box_mesh(dx, dy, dz);
        return {
          positions: mesh.positions,
          normals: mesh.normals,
          indices: mesh.indices,
        };
      },
      boxStl: (dx, dy, dz) => module.box_stl(dx, dy, dz),
    };
  } catch (error) {
    console.warn('[plumb] wasm kernel unavailable, using the TypeScript fallback:', error);
    const { fallbackKernel } = await import('./fallback');
    return fallbackKernel();
  }
}
