import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

import {
  loadKernel,
  type BooleanRequest,
  type DressupRequest,
  type Kernel,
  type KernelMesh,
  type PrimitiveSpec,
} from './kernel';
import './style.css';

const host = must<HTMLDivElement>('#viewport');
const wireframeInput = must<HTMLInputElement>('#wireframe');
const downloadButton = must<HTMLButtonElement>('#download');
const kernelLabel = must<HTMLElement>('#kernel');
const trianglesLabel = must<HTMLElement>('#triangles');
const volumeLabel = must<HTMLElement>('#volume');

function must<T extends Element>(selector: string): T {
  const element = document.querySelector<T>(selector);
  if (!element) {
    throw new Error(`missing required element: ${selector}`);
  }
  return element;
}

const renderer = new THREE.WebGLRenderer({ antialias: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
renderer.toneMapping = THREE.ACESFilmicToneMapping;
renderer.toneMappingExposure = 1.05;
host.append(renderer.domElement);

const scene = new THREE.Scene();
scene.background = new THREE.Color(0x0a0d12);

const camera = new THREE.PerspectiveCamera(42, 1, 0.1, 4000);
camera.position.set(125, 95, 155);

const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true;
controls.dampingFactor = 0.08;
controls.target.set(0, 20, 0);
controls.minDistance = 10;
controls.maxDistance = 1200;

scene.add(new THREE.HemisphereLight(0xc7ddff, 0x151b24, 1.2));

const keyLight = new THREE.DirectionalLight(0xffffff, 2.3);
keyLight.position.set(140, 220, 120);
scene.add(keyLight);

const rimLight = new THREE.DirectionalLight(0x6ea8fe, 0.9);
rimLight.position.set(-160, -30, -120);
scene.add(rimLight);

const grid = new THREE.GridHelper(400, 40, 0x25344a, 0x16202c);
grid.material.transparent = true;
grid.material.opacity = 0.75;
scene.add(grid);

const axes = new THREE.AxesHelper(35);
scene.add(axes);

const group = new THREE.Group();
scene.add(group);

const material = new THREE.MeshStandardMaterial({
  color: 0x8ab4f8,
  metalness: 0.12,
  roughness: 0.52,
  flatShading: true,
});

const edgeMaterial = new THREE.LineBasicMaterial({
  color: 0xd7e6ff,
  transparent: true,
  opacity: 0.45,
});

let kernel: Kernel | null = null;
let solid: THREE.Mesh | null = null;
let edgeLines: THREE.LineSegments | null = null;

function toGeometry(mesh: KernelMesh): THREE.BufferGeometry {
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(mesh.positions, 3));
  if (mesh.normals.length === mesh.positions.length) {
    geometry.setAttribute('normal', new THREE.BufferAttribute(mesh.normals, 3));
  } else {
    geometry.computeVertexNormals();
  }
  geometry.setIndex(new THREE.BufferAttribute(mesh.indices, 1));
  geometry.computeBoundingSphere();
  return geometry;
}

function signedVolume(mesh: KernelMesh): number {
  let volume = 0;
  for (let t = 0; t < mesh.indices.length; t += 3) {
    const ia = mesh.indices[t]! * 3;
    const ib = mesh.indices[t + 1]! * 3;
    const ic = mesh.indices[t + 2]! * 3;
    const ax = mesh.positions[ia]!;
    const ay = mesh.positions[ia + 1]!;
    const az = mesh.positions[ia + 2]!;
    const bx = mesh.positions[ib]!;
    const by = mesh.positions[ib + 1]!;
    const bz = mesh.positions[ib + 2]!;
    const cx = mesh.positions[ic]!;
    const cy = mesh.positions[ic + 1]!;
    const cz = mesh.positions[ic + 2]!;
    volume +=
      ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx);
  }
  return volume / 6;
}

// ---------------------------------------------------------------------------
// Primitive / boolean controls.
//
// These are built in code (rather than in index.html) and inserted at the top
// of the existing panel; the legacy box sliders are hidden and their section
// becomes the "View" section (it still holds the wireframe checkbox).
// ---------------------------------------------------------------------------

function el<K extends keyof HTMLElementTagNameMap>(tag: K, text?: string): HTMLElementTagNameMap[K] {
  const element = document.createElement(tag);
  if (text !== undefined) {
    element.textContent = text;
  }
  return element;
}

const SELECT_STYLE =
  'width:100%;padding:7px 9px;margin:0 0 12px;border-radius:8px;' +
  'border:1px solid rgba(138,180,248,0.35);background:#0d1420;color:#dbe6f5;' +
  'font:inherit;font-size:12px;';

interface ParamDef {
  name: string;
  def: number;
  min: number;
  max: number;
}

interface PrimDef {
  label: string;
  params: ParamDef[];
}

const PRIM_DEFS: Record<string, PrimDef> = {
  box: {
    label: 'Box',
    params: [
      { name: 'Width', def: 60, min: 5, max: 200 },
      { name: 'Depth', def: 40, min: 5, max: 200 },
      { name: 'Height', def: 30, min: 5, max: 200 },
    ],
  },
  cylinder: {
    label: 'Cylinder',
    params: [
      { name: 'Radius', def: 25, min: 1, max: 100 },
      { name: 'Height', def: 60, min: 5, max: 200 },
    ],
  },
  cone: {
    label: 'Cone (frustum)',
    params: [
      { name: 'Bottom radius', def: 35, min: 1, max: 120 },
      { name: 'Top radius', def: 15, min: 1, max: 120 },
      { name: 'Height', def: 60, min: 5, max: 200 },
    ],
  },
  sphere: {
    label: 'Sphere',
    params: [{ name: 'Radius', def: 30, min: 2, max: 100 }],
  },
  torus: {
    label: 'Torus',
    params: [
      { name: 'Major radius R', def: 40, min: 5, max: 120 },
      { name: 'Minor radius r', def: 12, min: 1, max: 80 },
    ],
  },
};

/** One labelled range row: `Name <output>` over a slider. */
function makeSliderRow(
  name: string,
  min: number,
  max: number,
  step: number,
  value: number,
  onInput: () => void,
): { row: HTMLLabelElement; input: HTMLInputElement; output: HTMLOutputElement; nameSpan: HTMLSpanElement } {
  const row = el('label');
  const span = el('span');
  const nameSpan = el('span', name);
  const output = el('output');
  output.textContent = String(value);
  span.append(nameSpan, document.createTextNode(' '), output);
  const input = el('input');
  input.type = 'range';
  input.min = String(min);
  input.max = String(max);
  input.step = String(step);
  input.value = String(value);
  input.addEventListener('input', () => {
    output.textContent = input.value;
    onInput();
  });
  row.append(span, input);
  return { row, input, output, nameSpan };
}

interface PrimControls {
  root: HTMLDivElement;
  getSpec: () => PrimitiveSpec;
}

/** Type select + up to three parameter sliders, relabelled per type. */
function createPrimControls(initialType: string, onChange: () => void): PrimControls {
  const root = el('div');
  const select = el('select');
  select.style.cssText = SELECT_STYLE;
  select.setAttribute('aria-label', 'primitive type');
  for (const [kind, def] of Object.entries(PRIM_DEFS)) {
    const option = el('option', def.label);
    option.value = kind;
    select.append(option);
  }
  select.value = initialType;

  const rows = [0, 1, 2].map(() => makeSliderRow('', 1, 200, 1, 10, onChange));
  for (const { row } of rows) {
    root.append(row);
  }

  function refreshRows(resetValues: boolean): void {
    const def = PRIM_DEFS[select.value]!;
    rows.forEach((parts, index) => {
      const param = def.params[index];
      if (!param) {
        parts.row.style.display = 'none';
        return;
      }
      parts.row.style.display = '';
      parts.nameSpan.textContent = param.name;
      parts.input.min = String(param.min);
      parts.input.max = String(param.max);
      parts.input.step = '1';
      if (resetValues) {
        parts.input.value = String(param.def);
      } else {
        const current = Number(parts.input.value);
        if (!Number.isFinite(current) || current < param.min || current > param.max) {
          parts.input.value = String(param.def);
        }
      }
      parts.output.textContent = parts.input.value;
    });
  }

  select.addEventListener('change', () => {
    refreshRows(true);
    onChange();
  });
  root.prepend(select);
  refreshRows(true);

  return {
    root,
    getSpec: () => {
      const def = PRIM_DEFS[select.value]!;
      return {
        type: select.value,
        params: rows.slice(0, def.params.length).map((parts) => Number(parts.input.value)),
      };
    },
  };
}

type BoolOpChoice = 'none' | BooleanRequest['op'];

const panel = must<HTMLElement>('.panel');
const primSection = el('section');
primSection.append(el('h2', 'Primitive A'));
const primHint = el('p', 'First solid.');
primHint.className = 'hint';
primSection.append(primHint);
const aControls = createPrimControls('box', () => rebuild());
primSection.append(aControls.root);

const boolSection = el('section');
boolSection.append(el('h2', 'Boolean'));
const opSelect = el('select');
opSelect.style.cssText = SELECT_STYLE;
opSelect.setAttribute('aria-label', 'boolean operation');
for (const [value, label] of [
  ['none', 'Primitive A only'],
  ['union', 'Union (A ∪ B)'],
  ['subtract', 'Subtract (A − B)'],
  ['intersect', 'Intersect (A ∩ B)'],
] as const) {
  const option = el('option', label);
  option.value = value;
  opSelect.append(option);
}
opSelect.value = 'union';
boolSection.append(opSelect);

const bWrap = el('div');
const bHint = el('p', 'Second solid (B), placed by the transform below.');
bHint.className = 'hint';
bWrap.append(bHint);
const bControls = createPrimControls('box', () => rebuild());
bWrap.append(bControls.root);

const translationX = makeSliderRow('B translation X', -100, 100, 1, 20, () => rebuild());
const translationY = makeSliderRow('B translation Y', -100, 100, 1, 0, () => rebuild());
const translationZ = makeSliderRow('B translation Z', -100, 100, 1, 0, () => rebuild());
const rotationX = makeSliderRow('B rotation about X (°)', -180, 180, 1, 0, () => rebuild());
bWrap.append(translationX.row, translationY.row, translationZ.row, rotationX.row);
boolSection.append(bWrap);

const renderButton = el('button', 'Render');
renderButton.type = 'button';
renderButton.addEventListener('click', () => rebuild());
boolSection.append(renderButton);

opSelect.addEventListener('change', () => {
  bWrap.style.display = opSelect.value === 'none' ? 'none' : '';
  rebuild();
});

panel.insertBefore(primSection, panel.firstElementChild);
panel.insertBefore(boolSection, primSection.nextSibling);

// Edge dress-up (fillet/chamfer) on Primitive A, via the WASM kernel.
type DressupChoice = 'none' | DressupRequest['op'];
let dressupOp: DressupChoice = 'none';

const dressupSection = el('section');
dressupSection.append(el('h2', 'Edge dress-up'));
const dressupHint = el(
  'p',
  'Applies to Primitive A only (set Boolean to “Primitive A only”). ' +
    'Box chamfer cuts all 12 edges; box fillet rounds the 4 upright edges; ' +
    'cylinder/cone dress both rims. Sphere/torus are not supported, and a ' +
    'box fillet can take a moment. Preview only: the displayed mesh and the ' +
    'STL download are coarse preview tessellations, not manufacturing-grade. ' +
    'Click the active button again to turn it off.',
);
dressupHint.className = 'hint';
dressupSection.append(dressupHint);

const dressupSize = makeSliderRow('Radius / distance (mm)', 0.5, 20, 0.5, 5, () => rebuild());
dressupSection.append(dressupSize.row);

const dressupButtons = el('div');
dressupButtons.className = 'button-row';
const filletButton = el('button', 'Fillet');
filletButton.type = 'button';
const chamferButton = el('button', 'Chamfer');
chamferButton.type = 'button';
dressupButtons.append(filletButton, chamferButton);
dressupSection.append(dressupButtons);

function refreshDressupButtons(): void {
  filletButton.setAttribute('aria-pressed', String(dressupOp === 'fillet'));
  chamferButton.setAttribute('aria-pressed', String(dressupOp === 'chamfer'));
}
refreshDressupButtons();

function setDressup(next: Exclude<DressupChoice, 'none'>): void {
  dressupOp = dressupOp === next ? 'none' : next;
  refreshDressupButtons();
  if (dressupOp === 'none') {
    rebuild(true);
    return;
  }
  // The WASM call is synchronous and a box fillet can take seconds:
  // show a working note and let the browser paint before blocking.
  errorLabel.textContent = 'Working…';
  setTimeout(() => rebuild(true), 30);
}
filletButton.addEventListener('click', () => setDressup('fillet'));
chamferButton.addEventListener('click', () => setDressup('chamfer'));

panel.insertBefore(dressupSection, boolSection.nextSibling);

// Hide the legacy box sliders; their section keeps only the wireframe toggle.
for (const id of ['#dx', '#dy', '#dz']) {
  const legacy = document.querySelector<HTMLElement>(`${id}`)?.closest('label');
  if (legacy) {
    legacy.style.display = 'none';
  }
}
const legacySection = document.querySelector<HTMLElement>('#dx')?.closest('section');
if (legacySection) {
  const heading = legacySection.querySelector('h2');
  if (heading) {
    heading.textContent = 'View';
  }
  const hint = legacySection.querySelector('.hint');
  if (hint instanceof HTMLElement) {
    hint.style.display = 'none';
  }
}

// Error line in the status block.
const statusBlock = must<HTMLElement>('.status-block');
const errorLabel = el('p');
errorLabel.style.cssText = 'color:#ff9d9d;font-size:12px;line-height:1.45;margin:10px 0 0;';
errorLabel.setAttribute('role', 'alert');
statusBlock.append(errorLabel);

function currentOp(): BoolOpChoice {
  return (opSelect.value as BoolOpChoice) ?? 'none';
}

function buildRequest(op: Exclude<BoolOpChoice, 'none'>): BooleanRequest {
  return {
    a: aControls.getSpec(),
    b: bControls.getSpec(),
    op,
    b_translation: [
      Number(translationX.input.value),
      Number(translationY.input.value),
      Number(translationZ.input.value),
    ],
    b_rotation_deg: [1, 0, 0, Number(rotationX.input.value)],
  };
}

function buildDressupRequest(op: Exclude<DressupChoice, 'none'>): DressupRequest {
  return {
    spec: aControls.getSpec(),
    op,
    size: Number(dressupSize.input.value),
  };
}

// Dress-up rebuilds can be slow (a box fillet especially), so while one is
// active, coalesce bursts of slider events into a single trailing rebuild.
// Button clicks pass `force` to rebuild immediately.
let dressupTimer: ReturnType<typeof setTimeout> | null = null;

function rebuild(force = false): void {
  if (!force && dressupOp !== 'none') {
    if (dressupTimer !== null) {
      clearTimeout(dressupTimer);
    }
    dressupTimer = setTimeout(() => {
      dressupTimer = null;
      rebuild(true);
    }, 300);
    return;
  }
  if (!kernel) {
    return;
  }
  try {
    const op = currentOp();
    let data: KernelMesh;
    let volumeText: string;
    if (dressupOp !== 'none') {
      if (op !== 'none') {
        throw new Error(
          'Edge dress-up applies to Primitive A only — set Boolean to “Primitive A only” to fillet/chamfer.',
        );
      }
      if (!kernel.dressupMesh) {
        throw new Error(
          'Edge dress-up needs the Rust/WASM kernel — the TypeScript fallback cannot fillet/chamfer.',
        );
      }
      data = kernel.dressupMesh(buildDressupRequest(dressupOp));
      volumeText = `${signedVolume(data).toFixed(1)} mm³ (mesh)`;
    } else if (op === 'none') {
      data = kernel.primitiveMesh(aControls.getSpec());
      volumeText = `${signedVolume(data).toFixed(1)} mm³`;
    } else {
      const request = buildRequest(op);
      data = kernel.booleanMesh(request);
      let volume = Number.NaN;
      try {
        volume = kernel.booleanVolume(request);
      } catch {
        volume = Number.NaN;
      }
      volumeText = Number.isFinite(volume) ? `${volume.toFixed(1)} mm³` : '—';
    }
    errorLabel.textContent = '';

    const geometry = toGeometry(data);
    if (solid) {
      solid.geometry.dispose();
      solid.geometry = geometry;
    } else {
      solid = new THREE.Mesh(geometry, material);
      group.add(solid);
    }

    const edgeGeometry = new THREE.EdgesGeometry(geometry, 20);
    if (edgeLines) {
      edgeLines.geometry.dispose();
      edgeLines.geometry = edgeGeometry;
    } else {
      edgeLines = new THREE.LineSegments(edgeGeometry, edgeMaterial);
      group.add(edgeLines);
    }

    group.position.set(0, 0, 0);
    geometry.computeBoundingBox();
    if (geometry.boundingBox) {
      controls.target.copy(geometry.boundingBox.getCenter(new THREE.Vector3()));
    }

    trianglesLabel.textContent = String(data.indices.length / 3);
    volumeLabel.textContent = volumeText;
  } catch (error: unknown) {
    errorLabel.textContent = error instanceof Error ? error.message : String(error);
    trianglesLabel.textContent = '—';
    volumeLabel.textContent = '—';
  }
}

wireframeInput.addEventListener('change', () => {
  material.wireframe = wireframeInput.checked;
  if (edgeLines) {
    edgeLines.visible = !wireframeInput.checked;
  }
});

downloadButton.addEventListener('click', () => {
  if (!kernel) {
    return;
  }
  try {
    const op = currentOp();
    let bytes: Uint8Array;
    let filename = `plumb-${op}.stl`;
    if (dressupOp !== 'none') {
      if (op !== 'none') {
        throw new Error(
          'Edge dress-up applies to Primitive A only — set Boolean to “Primitive A only” to fillet/chamfer.',
        );
      }
      if (!kernel.dressupStl) {
        throw new Error(
          'Edge dress-up needs the Rust/WASM kernel — the TypeScript fallback cannot fillet/chamfer.',
        );
      }
      bytes = kernel.dressupStl(buildDressupRequest(dressupOp));
      filename = `plumb-${dressupOp}.stl`;
    } else {
      bytes =
        op === 'none'
          ? kernel.primitiveStl(aControls.getSpec())
          : kernel.booleanStl(buildRequest(op));
    }
    errorLabel.textContent = '';
    const blob = new Blob([bytes.slice().buffer as ArrayBuffer], { type: 'model/stl' });
    const url = URL.createObjectURL(blob);
    const link = document.createElement('a');
    link.href = url;
    link.download = filename;
    link.click();
    URL.revokeObjectURL(url);
  } catch (error: unknown) {
    errorLabel.textContent = error instanceof Error ? error.message : String(error);
  }
});

function resize(): void {
  const width = host.clientWidth || window.innerWidth;
  const height = host.clientHeight || window.innerHeight;
  renderer.setSize(width, height, false);
  camera.aspect = width / Math.max(height, 1);
  camera.updateProjectionMatrix();
}

const observer = new ResizeObserver(resize);
observer.observe(host);
resize();

function animate(): void {
  controls.update();
  renderer.render(scene, camera);
  requestAnimationFrame(animate);
}
animate();

loadKernel()
  .then((loaded) => {
    kernel = loaded;
    kernelLabel.textContent = `${loaded.source === 'wasm' ? 'Rust · WASM' : 'TypeScript fallback'} · v${loaded.version}`;
    rebuild();
  })
  .catch((error: unknown) => {
    console.error('[plumb] failed to load kernel:', error);
    kernelLabel.textContent = 'failed to load';
  });
