import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

import { loadKernel, type Kernel, type KernelMesh } from './kernel';
import './style.css';

const host = must<HTMLDivElement>('#viewport');
const dxInput = must<HTMLInputElement>('#dx');
const dyInput = must<HTMLInputElement>('#dy');
const dzInput = must<HTMLInputElement>('#dz');
const dxOut = must<HTMLOutputElement>('#dx-out');
const dyOut = must<HTMLOutputElement>('#dy-out');
const dzOut = must<HTMLOutputElement>('#dz-out');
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

function rebuild(): void {
  if (!kernel) {
    return;
  }
  const dx = Number(dxInput.value);
  const dy = Number(dyInput.value);
  const dz = Number(dzInput.value);

  const data = kernel.boxMesh(dx, dy, dz);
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

  group.position.y = dz / 2;
  controls.target.set(0, dz / 2, 0);

  trianglesLabel.textContent = String(data.indices.length / 3);
  volumeLabel.textContent = `${signedVolume(data).toFixed(1)} mm³`;
}

for (const [input, output] of [
  [dxInput, dxOut],
  [dyInput, dyOut],
  [dzInput, dzOut],
] as const) {
  input.addEventListener('input', () => {
    output.textContent = input.value;
    rebuild();
  });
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
  const dx = Number(dxInput.value);
  const dy = Number(dyInput.value);
  const dz = Number(dzInput.value);
  const bytes = kernel.boxStl(dx, dy, dz);
  const blob = new Blob([bytes.slice().buffer as ArrayBuffer], { type: 'model/stl' });
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.href = url;
  link.download = `plumb-box-${dx}x${dy}x${dz}.stl`;
  link.click();
  URL.revokeObjectURL(url);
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
