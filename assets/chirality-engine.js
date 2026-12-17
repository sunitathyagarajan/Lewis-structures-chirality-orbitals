/* Chirality lesson engine: molecule builders, a symmetry finder and the 3D viewer.
   Exposes window.CH. The viewer follows the one in interactive-group-theory/point-groups.html. */
window.CH = (function(){
'use strict';
const DEG = Math.PI/180;
const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;

/* ---------- vector helpers (plain [x,y,z] arrays) ---------- */
const add = (a,b) => [a[0]+b[0], a[1]+b[1], a[2]+b[2]];
const sub = (a,b) => [a[0]-b[0], a[1]-b[1], a[2]-b[2]];
const mul = (a,s) => [a[0]*s, a[1]*s, a[2]*s];
const dot = (a,b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
const cross = (a,b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
const len = a => Math.hypot(a[0], a[1], a[2]);
const unit = a => mul(a, 1/len(a));
const canon = d => { const e = 1e-6, s = d[2] > e ? 1 : d[2] < -e ? -1 : d[1] > e ? 1 : d[1] < -e ? -1 : d[0] >= 0 ? 1 : -1; return mul(d, s); };
const gcd = (a,b) => b ? gcd(b, a % b) : a;
const ap = (M,p) => [M[0]*p[0]+M[1]*p[1]+M[2]*p[2], M[3]*p[0]+M[4]*p[1]+M[5]*p[2], M[6]*p[0]+M[7]*p[1]+M[8]*p[2]];
const mm = (A,B) => { const C = []; for (let r=0;r<3;r++) for (let c=0;c<3;c++) C.push(A[3*r]*B[c] + A[3*r+1]*B[3+c] + A[3*r+2]*B[6+c]); return C; };
function rotM(d, th){
  const [x,y,z] = unit(d), c = Math.cos(th), s = Math.sin(th), C = 1 - c;
  return [c+x*x*C, x*y*C-z*s, x*z*C+y*s,  y*x*C+z*s, c+y*y*C, y*z*C-x*s,  z*x*C-y*s, z*y*C+x*s, c+z*z*C];
}
function reflM(n){ const [x,y,z] = unit(n); return [1-2*x*x, -2*x*y, -2*x*z, -2*x*y, 1-2*y*y, -2*y*z, -2*x*z, -2*y*z, 1-2*z*z]; }
const OPS = {
  i: [-1,0,0, 0,-1,0, 0,0,-1],
  s: [1,0,0, 0,1,0, 0,0,-1],
  c2: beta => rotM([Math.cos(beta*DEG), Math.sin(beta*DEG), 0], Math.PI)
};

/* ---------- elements ----------
   La–Ld are generic ligands a–d; X is a generic central atom; M a generic metal; bb a chelate backbone; LP a lone pair */
const EL = {
  H:{c:0xe9eef3,r:.22}, C:{c:0x7d8896,r:.3}, N:{c:0x4f7cff,r:.3}, O:{c:0xe2564c,r:.3}, F:{c:0x8fe07a,r:.27},
  Cl:{c:0x3fcf6b,r:.36}, Br:{c:0xb5563c,r:.4}, I:{c:0x9b6bd6,r:.44}, Si:{c:0xd9b38c,r:.38}, P:{c:0xff9f40,r:.36},
  S:{c:0xf2d24b,r:.38}, B:{c:0xf2a0a0,r:.3}, Co:{c:0xf090a0,r:.44}, Pt:{c:0xc9cfdc,r:.46}, M:{c:0xc99a6b,r:.44},
  X:{c:0x9aa7b5,r:.34},
  La:{c:0xe8675a,r:.33,lab:'a'}, Lb:{c:0x5b9bff,r:.33,lab:'b'}, Lc:{c:0x4fcf7a,r:.33,lab:'c'}, Ld:{c:0xf2c94c,r:.33,lab:'d'},
  bb:{c:0x6f7c8a,r:.17}, LP:{c:0x9fd4ff,r:.2},
  G:{c:0xa98bf0,r:.46}   // the rest of a larger molecule (a ring, say) drawn as one ball; each one carries its own label
};
const NAME = {H:'H', C:'C', N:'N', O:'O', F:'F', Cl:'Cl', Br:'Br', I:'I', Si:'Si', P:'P', S:'S', B:'B', Co:'Co', Pt:'Pt', M:'M', X:'X',
  La:'ligand a', Lb:'ligand b', Lc:'ligand c', Ld:'ligand d', bb:'chelate backbone', LP:'lone pair', G:'rest of the molecule'};
const COV = {H:.31, C:.76, N:.71, O:.66, F:.57, Cl:1.02, Br:1.2, I:1.39, Si:1.11, P:1.07, S:1.05, B:.84, Co:1.26, Pt:1.36, M:1.3, X:.9,
  La:.75, Lb:.75, Lc:.75, Ld:.75, bb:.7, LP:.3, G:.85};
const BL = {'C-H':1.09, 'C-C':1.54, 'C-O':1.43, 'C=O':1.21, 'O-H':.96, 'C-N':1.47, 'N-H':1.01, 'C-F':1.35, 'C-Cl':1.77, 'C-Br':1.94,
  'C-I':2.14, 'Si-H':1.48, 'Si-F':1.59, 'Si-Cl':2.05, 'Si-Br':2.21, 'Si-C':1.87, 'S-C':1.81, 'S=O':1.49, 'P-C':1.85, 'P-H':1.42, 'C=C':1.31};
function bondLen(a, b, dbl){
  if (a === 'LP' || b === 'LP') return .62;
  const k = dbl ? '=' : '-';
  return BL[a + k + b] || BL[b + k + a] || (COV[a] + COV[b])*(dbl ? .9 : 1);
}

/* ---------- tree builder ----------
   N('C', [kids]) is an atom with substituents; plain strings are terminal atoms; L(el, id) is a terminal atom with an id.
   Children of a tetrahedral atom sit at 120° steps round the incoming bond, so the order of the kids sets the configuration. */
const N = (el, kids=[], opt={}) => Object.assign({el, kids:kids.map(k => typeof k === 'string' ? {el:k, kids:[]} : k)}, opt);
const L = (el, id, opt={}) => Object.assign({el, kids:[], id}, opt);
const D = (el, kids=[], opt={}) => N(el, kids, Object.assign({dbl:true}, opt));   // double-bonded to its parent

function placeKids(node, idx, pos, u, w, out){
  const kids = node.kids || []; if (!kids.length) return;
  const geom = node.geom || (kids.length === 2 && kids.some(k => k.dbl) ? 'trig' : 'tet');
  const off = geom === 'trig' ? 60 : 70.5288, step = geom === 'trig' ? 180 : 120;
  const v = cross(u, w), c = Math.cos(off*DEG), s = Math.sin(off*DEG);
  kids.forEach((k, i) => {
    const phi = (180 + (node.rot || 0) + step*i)*DEG;
    const d = unit(add(mul(u, c), mul(add(mul(w, Math.cos(phi)), mul(v, Math.sin(phi))), s)));
    const p = add(pos, mul(d, k.len || bondLen(node.el, k.el, k.dbl)));
    let wc = sub(mul(u, -1), mul(d, dot(mul(u, -1), d)));
    wc = len(wc) < 1e-6 ? w : unit(wc);
    grow(k, p, d, wc, out, idx);
  });
}
function grow(node, pos, u, w, out, parent){
  const idx = out.atoms.length;
  out.atoms.push(node.lab ? [node.el, pos, node.lab] : [node.el, pos]);
  if (node.id) out.ids[node.id] = idx;
  if (parent != null) out.bonds.push([parent, idx, node.dbl ? 2 : 1]);
  placeKids(node, idx, pos, u, w, out);
  return idx;
}
function tree(root, opt={}){
  const out = {atoms:[], bonds:[], ids:{}};
  const d0 = unit(opt.d0 || [0,0,1]);
  let w0 = opt.w0 || [1,0,0]; w0 = unit(sub(w0, mul(d0, dot(w0, d0))));
  out.atoms.push([root.el, [0,0,0]]); if (root.id) out.ids[root.id] = 0;
  const [first, ...rest] = root.kids;
  grow(first, mul(d0, first.len || bondLen(root.el, first.el, first.dbl)), d0, w0, out, 0);
  placeKids(Object.assign({}, root, {kids:rest, geom:root.geom || (root.kids.length === 3 ? 'trig' : 'tet')}), 0, [0,0,0], mul(d0, -1), w0, out);
  return out;
}
/* two tetrahedral carbons on the z axis (Ca on top). top/bottom: [[node, azimuth°], …].
   bottom may instead be a 3×3 matrix (OPS.i, OPS.s, OPS.c2(β)) that builds the lower half as the image of the upper half. */
function two(top, bottom, opt={}){
  const z = (opt.cc || 1.54)/2, out = {atoms:[['C',[0,0,z]], ['C',[0,0,-z]]], bonds:[[0,1,1]], ids:{ca:0, cb:1}, halves:[[0],[1]]};
  const h = Math.sqrt(8)/3;
  const side = (list, ci, sz) => list.forEach(([node, az]) => {
    const d = [h*Math.cos(az*DEG), h*Math.sin(az*DEG), sz/3];
    const toward = [0,0,-sz], wc = unit(sub(toward, mul(d, dot(toward, d))));
    const start = out.atoms.length;
    grow(node, add(out.atoms[ci][1], mul(d, node.len || bondLen('C', node.el, node.dbl))), d, wc, out, ci);
    for (let k=start;k<out.atoms.length;k++) out.halves[ci].push(k);
  });
  side(top, 0, 1);
  if (Array.isArray(bottom) && Array.isArray(bottom[0])) side(bottom, 1, -1);
  else {
    const M = bottom, map = {0:1}, nTop = out.atoms.length;
    for (let k=2;k<nTop;k++){ map[k] = out.atoms.length; out.atoms.push([out.atoms[k][0], ap(M, out.atoms[k][1])]); out.halves[1].push(map[k]); }
    out.bonds.slice(1).forEach(([a,b,o]) => out.bonds.push([map[a], map[b], o]));
    Object.entries(out.ids).forEach(([id, k]) => { if (k >= 2) out.ids[id + "'"] = map[k]; });
  }
  return out;
}

/* ---------- molecules ---------- */
function autoBonds(atoms){
  const B = [];
  for (let i=0;i<atoms.length;i++) for (let j=i+1;j<atoms.length;j++){
    const a = atoms[i], b = atoms[j];
    if (a.el === 'LP' || b.el === 'LP') continue;
    if (len(sub(a.p, b.p)) < 1.15*(COV[a.el] + COV[b.el])) B.push([i, j, 1]);
  }
  return B;
}
// def: {build() → {atoms:[[el,p]], bonds?, ids?, halves?}, …}; returns the def with centred atoms added
function make(def){
  if (def.atoms) return def;
  const b = def.build();
  const c = mul(b.atoms.reduce((s,a) => add(s, a[1]), [0,0,0]), 1/b.atoms.length);
  def.atoms = b.atoms.map(([el,p,lab]) => lab ? {el, p:sub(p, c), lab} : {el, p:sub(p, c)});
  def.bonds = b.bonds || autoBonds(def.atoms);
  def.ids = b.ids || {};
  def.halves = b.halves || null;
  return def;
}
const ix = (m, k) => typeof k === 'number' ? k : m.ids[k];
function mirrorMol(m, n=[1,0,0]){
  make(m);
  const R = reflM(n);
  return Object.assign({}, m, {atoms:m.atoms.map(a => Object.assign({}, a, {p:ap(R, a.p)})), sym:null, mirrorOf:m, rsCache:null});
}
function withAtoms(m, atoms){ return Object.assign({}, m, {atoms, sym:null}); }
// CIP label from geometry: prio = four atoms (ids or indices), highest priority first
function rsOf(m, c, prio){
  const C = m.atoms[ix(m,c)].p, [a,b,d] = prio.slice(0,3).map(k => sub(m.atoms[ix(m,k)].p, C));
  return dot(cross(a, b), d) < 0 ? 'R' : 'S';
}
const neighbours = (m, i) => m.bonds.filter(b => b[0] === i || b[1] === i).map(b => ({j:b[0] === i ? b[1] : b[0], o:b[2]}));

/* ---------- symmetry finder (from point-groups.html) ---------- */
function analyse(atoms){
  const P = atoms.map(a => a.p), Np = P.length, tol2 = .02**2;
  const byEl = {}; atoms.forEach((a,i) => (byEl[a.el] = byEl[a.el] || []).push(i));
  const maps = M => {
    for (let i=0;i<Np;i++){
      const q = ap(M, P[i]); let ok = false;
      for (const j of byEl[atoms[i].el]){ const d = sub(q, P[j]); if (dot(d,d) < tol2){ ok = true; break; } }
      if (!ok) return false;
    }
    return true;
  };
  const inv = maps(OPS.i);
  const ax0 = unit(sub(P[1], P[0]));
  if (P.every(p => len(cross(sub(p, P[0]), ax0)) < 1e-3)) return {linear:true, inv, axes:[{d:ax0, n:Infinity}], planes:[], Sax:[]};
  const cand = [[1,0,0],[0,1,0],[0,0,1]], push = v => { const L = len(v); if (L > 1e-4) cand.push(mul(v, 1/L)); };
  P.forEach(push);
  for (let i=0;i<Np;i++) for (let j=i+1;j<Np;j++){
    push(cross(P[i], P[j]));
    if (atoms[i].el === atoms[j].el){ push(add(P[i], P[j])); push(sub(P[i], P[j])); }
  }
  const dirs = [];
  cand.forEach(d => { if (!dirs.some(e => Math.abs(dot(d,e)) > 1 - 1e-6)) dirs.push(canon(d)); });
  const ops = [], same = (A,B) => A.every((x,k) => Math.abs(x - B[k]) < 1e-6);
  const tryOp = (M, info) => { if (!ops.some(o => same(o.M, M)) && maps(M)) ops.push(Object.assign({M}, info)); };
  for (const d of dirs){
    for (let n=2;n<=6;n++) for (let k=1;k<n;k++) if (gcd(k,n) === 1) tryOp(rotM(d, 2*Math.PI*k/n), {type:'C', d, n});
    tryOp(reflM(d), {type:'s', d});
    for (let n=3;n<=8;n++) for (let k=1;k<n;k++) if (gcd(k,n) === 1) tryOp(mm(reflM(d), rotM(d, 2*Math.PI*k/n)), {type:'S', d, n});
  }
  const collect = type => {
    const out = [];
    ops.filter(o => o.type === type).forEach(o => { const a = out.find(a => Math.abs(dot(a.d, o.d)) > 1 - 1e-6); if (a) a.n = Math.max(a.n, o.n); else out.push({d:canon(o.d), n:o.n}); });
    return out;
  };
  return {linear:false, inv, axes:collect('C').sort((a,b) => b.n - a.n), planes:ops.filter(o => o.type === 's').map(o => canon(o.d)), Sax:collect('S')};
}
// symmetry elements pass through the centroid, which moves when part of a molecule is turned
function symOf(m){
  make(m);
  if (!m.sym){
    const c = mul(m.atoms.reduce((s, a) => add(s, a.p), [0,0,0]), 1/m.atoms.length);
    m.sym = analyse(m.atoms.map(a => ({el:a.el, p:sub(a.p, c)}))); m.sym.c = c;
  }
  return m.sym;
}
const isChiral = m => { const s = symOf(m); return !s.inv && !s.planes.length && !s.Sax.length; };
// drawable symmetry elements; S axes are drawn only when nothing simpler explains the achirality
function symItems(m, at0=[0,0,0]){
  const s = symOf(m), items = [], at = add(at0, s.c);
  s.axes.forEach(a => items.push({k:'axis', d:a.d, n:a.n, at}));
  s.planes.forEach(p => items.push({k:'plane', d:p, at}));
  if (s.inv) items.push({k:'inv', at});
  if (!s.planes.length && !s.inv) s.Sax.forEach(a => items.push({k:'saxis', d:a.d, n:a.n, at}));
  return items;
}
const SUBN = '₀₁₂₃₄₅₆₇₈₉';
const subTxt = n => String(n).split('').map(c => SUBN[c] || c).join('');
function symSummary(m){
  const s = symOf(m), bits = [];
  const nC = {}; s.axes.forEach(a => nC[a.n] = (nC[a.n] || 0) + 1);
  Object.keys(nC).sort((a,b) => b - a).forEach(n => bits.push(`${nC[n] > 1 ? nC[n] + ' ' : ''}<i>C</i><sub>${n === 'Infinity' ? '∞' : n}</sub>`));
  if (s.planes.length) bits.push(`${s.planes.length > 1 ? s.planes.length + ' ' : ''}mirror plane${s.planes.length > 1 ? 's' : ''} σ`);
  if (s.inv) bits.push('a centre of inversion <i>i</i>');
  if (!s.planes.length && !s.inv && s.Sax.length) bits.push(s.Sax.map(a => `<i>S</i><sub>${a.n}</sub>`).join(', '));
  return bits;
}

/* ---------- 3D viewer ---------- */
const hex = c => '#' + c.toString(16).padStart(6, '0');
const AXC = {2:0x5cc2ea, 3:0x45d0a0, 4:0xf0a85a, 5:0xe879f9, 6:0xb993f0};
const PLANEC = 0xc283ff, MIRRORC = 0xa9c8ea, INVC = 0xfff2a8, SAXC = 0xff9e5c;
const itemLabel = it => it.k === 'axis' ? `<i>C</i><sub>${it.n === Infinity ? '∞' : it.n}</sub>` : it.k === 'saxis' ? `<i>S</i><sub>${it.n}</sub>` : it.k === 'inv' ? '<i>i</i>' : 'σ';
const itemColor = it => it.k === 'axis' ? (AXC[it.n] || 0xdddddd) : it.k === 'saxis' ? SAXC : it.k === 'inv' ? INVC : PLANEC;
function legendHTML(items){
  const seen = new Map();
  items.forEach(it => { const key = it.k + (it.n || ''); const g = seen.get(key) || {it, count:0}; g.count++; seen.set(key, g); });
  return [...seen.values()].map(({it, count}) => `<span class="lg ${it.k === 'plane' ? 'pl' : it.k === 'inv' ? 'pt' : ''}"><i style="background:${hex(itemColor(it))}"></i>${count > 1 ? count + ' ' : ''}${itemLabel(it)}${it.k === 'inv' ? ' (centre of inversion)' : it.k === 'plane' ? ' (mirror plane)' : ''}</span>`).join('');
}

function viewer({view, canvas, labelsEl, padEl}){
  const fail = msg => { view.insertAdjacentHTML('beforeend', `<div class="nogl">${msg}</div>`); canvas.hidden = true; return null; };
  if (!window.THREE) return fail('The 3D viewer could not load. The lesson text still works.');
  let renderer;
  try { renderer = new THREE.WebGLRenderer({canvas, antialias:true}); }
  catch(e){ return fail('This browser could not start WebGL, so the 3D models are unavailable. The lesson text still works.'); }
  renderer.setClearColor(0x0c141d, 1);
  const V3 = a => new THREE.Vector3(a[0], a[1], a[2]);
  const scene = new THREE.Scene(), camera = new THREE.PerspectiveCamera(36, 1, .1, 400);
  camera.up.set(0,0,1); scene.add(camera);
  scene.add(new THREE.HemisphereLight(0xe4ecff, 0x1b2430, .85));
  const key = new THREE.DirectionalLight(0xffffff, .85); key.position.set(3,4,6); camera.add(key);
  const SPH = new THREE.SphereGeometry(1, 32, 22), CYL = new THREE.CylinderGeometry(1, 1, 1, 16), UP = new THREE.Vector3(0,1,0), ZZ = new THREE.Vector3(0,0,1);
  const solid = {}, ghost = {};
  const SHARED = new Set([SPH, CYL]);
  const getMat = (el, gh) => {
    const box = gh ? ghost : solid;
    if (!box[el]){
      box[el] = el === 'LP' ? new THREE.MeshStandardMaterial({color:EL.LP.c, roughness:.6, transparent:true, opacity:.38, depthWrite:false})
        : el === 'bond' ? new THREE.MeshStandardMaterial({color:0x8e9cac, roughness:.5, transparent:gh, opacity:1})
        : new THREE.MeshStandardMaterial({color:EL[el].c, roughness:.35, metalness:0, transparent:gh, opacity:1});
      SHARED.add(box[el]);
    }
    return box[el];
  };
  const world = new THREE.Group(), extras = new THREE.Group(), customG = new THREE.Group(); scene.add(world); world.add(extras, customG);
  let groups = [], labels = [], ext = 3, home = [-Math.PI/2, 1.3], custom = null;
  const cam = {theta:home[0], phi:home[1], zoom:1};

  function dispose(obj){ obj.traverse(o => { if (o.geometry && !SHARED.has(o.geometry)) o.geometry.dispose(); if (o.material && !SHARED.has(o.material)) o.material.dispose(); }); }
  function clear(g){ while (g.children.length){ const c = g.children.pop(); dispose(c); } }
  function cylinder(a, b, r, mat){
    const d = b.clone().sub(a), L = d.length(), m = new THREE.Mesh(CYL, mat);
    m.position.copy(a).addScaledVector(d, .5); m.quaternion.setFromUnitVectors(UP, d.divideScalar(L)); m.scale.set(r, L, r);
    return m;
  }
  function dashed(points, color, opacity=1, closed=false){
    const g = new THREE.BufferGeometry().setFromPoints(points.map(V3));
    const line = new (closed ? THREE.LineLoop : THREE.Line)(g, new THREE.LineDashedMaterial({color, dashSize:.16, gapSize:.1, transparent:true, opacity}));
    line.computeLineDistances(); return line;
  }
  function addLabel(html, opts={}){
    const el = document.createElement('span');
    el.className = 'lab ' + (opts.cls || ''); el.innerHTML = html;
    if (opts.color != null) el.style.color = hex(opts.color);
    labelsEl.appendChild(el);
    const L = Object.assign({el}, opts); labels.push(L); return L;
  }
  function fillAtoms(g, m, gh){
    const ag = g.userData.atomG; clear(ag);
    const A = m.atoms;
    A.forEach((a, i) => {
      if (a.el === 'LP'){
        const nb = A.reduce((best, b, j) => b.el !== 'LP' && (best < 0 || len(sub(b.p, a.p)) < len(sub(A[best].p, a.p))) ? j : best, -1);
        const dir = unit(sub(a.p, A[nb].p)), s = new THREE.Mesh(SPH, getMat('LP'));
        s.position.set(...add(A[nb].p, mul(dir, .52))); s.quaternion.setFromUnitVectors(ZZ, V3(dir)); s.scale.set(.18, .18, .36);
        s.visible = g.userData.lpScale == null || g.userData.lpScale[i] !== 0;
        if (g.userData.lpScale && g.userData.lpScale[i] != null) s.scale.multiplyScalar(Math.max(.001, g.userData.lpScale[i]));
        ag.add(s); return;
      }
      const s = new THREE.Mesh(SPH, getMat(a.el, gh)); s.position.set(...a.p); s.scale.setScalar(EL[a.el].r); ag.add(s);
    });
    const bm = getMat('bond', gh);
    m.bonds.forEach(([i, j, o]) => {
      if (A[i].el === 'LP' || A[j].el === 'LP') return;
      const r = A[i].el === 'bb' || A[j].el === 'bb' ? .05 : .07;
      if (o === 2){
        const b = sub(A[j].p, A[i].p), nb = neighbours(m, i).find(x => x.j !== j) || neighbours(m, j).find(x => x.j !== i);
        let perp = nb ? sub(A[nb.j].p, A[i].p) : (Math.abs(b[2]) < .9 ? [0,0,1] : [1,0,0]);
        perp = sub(perp, mul(b, dot(perp, b)/dot(b, b)));
        perp = len(perp) < 1e-6 ? unit(cross(b, [0,0,1])) : unit(perp);
        [.085, -.085].forEach(sh => ag.add(cylinder(V3(add(A[i].p, mul(perp, sh))), V3(add(A[j].p, mul(perp, sh))), .045, bm)));
      } else ag.add(cylinder(V3(A[i].p), V3(A[j].p), r, bm));
    });
  }
  function molGroup(e){
    const g = new THREE.Group(), ag = new THREE.Group(), hg = new THREE.Group();
    g.add(ag, hg); g.userData = {m:e.m, atomG:ag, haloG:hg, ghost:!!e.ghost, lpScale:null};
    fillAtoms(g, e.m, !!e.ghost);
    if (e.pos) g.position.set(...e.pos);
    if (e.quat) g.quaternion.copy(e.quat);
    if (e.hidden) g.visible = false;
    return g;
  }
  function addHalo(k, i, color=0xffd35c, scale=1.95){
    const g = groups[k]; if (!g) return;
    const a = g.userData.m.atoms[i];
    const s = new THREE.Mesh(SPH, new THREE.MeshBasicMaterial({color, transparent:true, opacity:.3, depthWrite:false}));
    s.position.set(...a.p); s.scale.setScalar(EL[a.el].r*scale); s.userData.idx = i; g.userData.haloG.add(s);
    req();
  }
  function clearHalos(k){ if (groups[k]) clear(groups[k].userData.haloG); req(); }
  function drawMirror(mr){
    const g = new THREE.Group(), w = mr.w || 6, h = mr.h || 5;
    const pl = new THREE.Mesh(new THREE.PlaneGeometry(w, h), new THREE.MeshBasicMaterial({color:MIRRORC, transparent:true, opacity:.1, side:THREE.DoubleSide, depthWrite:false}));
    pl.rotation.y = Math.PI/2; g.add(pl);
    const rim = [[0,-w/2,-h/2],[0,w/2,-h/2],[0,w/2,h/2],[0,-w/2,h/2]];
    g.add(new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(rim.map(V3)), new THREE.LineBasicMaterial({color:MIRRORC, transparent:true, opacity:.55})));
    extras.add(g);
    addLabel('mirror', {pos:[0, 0, h/2 + .25], cls:'note mir'});
  }
  function inPlane(n){ const e1 = unit(cross(n, Math.abs(n[2]) > .9 ? [1,0,0] : [0,0,1])); return [e1, cross(n, e1)]; }
  function drawItems(items, rad){
    const seen = new Set(), once = (key, html, pos, color) => { if (!seen.has(key)){ seen.add(key); addLabel(html, {pos, color, cls:'elem'}); } };
    const nPl = items.filter(it => it.k === 'plane').length, fillOp = nPl > 3 ? .07 : .15;
    items.forEach(it => {
      const at = it.at || [0,0,0], R = it.r || rad, color = itemColor(it);
      if (it.k === 'axis' || it.k === 'saxis'){
        const d = canon(it.d), half = R + .7, a = add(at, mul(d, -half)), b = add(at, mul(d, half)), g = new THREE.Group();
        g.add(dashed([a, b], color));
        g.add(cylinder(V3(a), V3(b), it.k === 'saxis' ? .035 : .03, new THREE.MeshBasicMaterial({color, transparent:true, opacity:.45, depthWrite:false})));
        extras.add(g);
        once(it.k + it.n + d.map(x => x.toFixed(2)).join(), itemLabel(it), add(at, mul(d, (it.k === 'saxis' ? -1 : 1)*(half + .25))), color);
      } else if (it.k === 'plane'){
        const n = it.d, [e1, e2] = inPlane(n), g = new THREE.Group();
        const fill = new THREE.Mesh(new THREE.CircleGeometry(R, 64), new THREE.MeshBasicMaterial({color, transparent:true, opacity:fillOp, side:THREE.DoubleSide, depthWrite:false}));
        fill.quaternion.setFromUnitVectors(ZZ, V3(n)); fill.position.set(...at); g.add(fill);
        const rim = []; for (let k=0;k<96;k++){ const t = k/96*2*Math.PI; rim.push(add(at, add(mul(e1, R*Math.cos(t)), mul(e2, R*Math.sin(t))))); }
        g.add(new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(rim.map(V3)), new THREE.LineBasicMaterial({color, transparent:true, opacity:.8})));
        extras.add(g);
        const up = Math.abs(n[2]) < .5 ? [0,0,1] : e2, side = Math.abs(n[2]) < .5 ? unit(cross(up, n)) : e1;
        once('p' + n.map(x => x.toFixed(2)).join(), 'σ', add(at, add(mul(side, R*.72), mul(up, R*.72))), color);
      } else if (it.k === 'inv'){
        const s = new THREE.Mesh(SPH, new THREE.MeshBasicMaterial({color:INVC})); s.scale.setScalar(.12); s.position.set(...at); extras.add(s);
        once('inv' + at.join(), '<i>i</i>', at, INVC);
      }
    });
  }
  function radiusOf(m){ return Math.max(1, ...m.atoms.map(a => len(a.p) + EL[a.el].r)); }
  function computeExt(sc){
    let e = 1.2;
    groups.forEach(g => { const p = g.position; g.userData.m.atoms.forEach(a => { e = Math.max(e, len(add([p.x,p.y,p.z], a.p)) + EL[a.el].r); }); });
    if (sc.mirror) e = Math.max(e, (sc.mirror.h || 5)/2 + .2, (sc.mirror.w || 6)/2*.6);
    if (sc.ext) e = Math.max(e, sc.ext);
    return e;
  }
  let lastScene = null;
  function show(sc){
    if (custom){ custom.dispose && custom.dispose(); custom = null; }
    grab = null; canvas.style.cursor = '';
    clear(extras); clear(customG); groups.forEach(g => { world.remove(g); dispose(g); });
    labels = []; labelsEl.textContent = '';
    groups = (sc.mols || []).map(e => { const g = molGroup(e); world.add(g); return g; });
    (sc.halos || []).forEach(h => addHalo(h.mol || 0, h.idx, h.color, h.scale));
    (sc.tags || []).forEach(t => addLabel(t.html, {mol:t.mol || 0, idx:t.idx, cls:'tag ' + (t.cls || ''), color:t.color, off:t.off}));
    groups.forEach((g, k) => { const m = g.userData.m; if (sc.ligLabels !== false) m.atoms.forEach((a, i) => { const t = a.lab || EL[a.el].lab; if (t) addLabel(t, {mol:k, idx:i, cls:'lig' + (a.lab ? ' grp' : '')}); }); });
    (sc.notes || []).forEach(n => addLabel(n.html, {pos:n.pos, cls:'note ' + (n.cls || '')}));
    if (sc.mirror) drawMirror(sc.mirror);
    const rad = sc.mols && sc.mols[0] ? radiusOf(sc.mols[0].m) + .3 : 2.5;
    drawItems(sc.items || [], rad);
    ext = computeExt(sc);
    if (!sc.keepView){ home = sc.view || [-Math.PI/2, 1.3]; Object.assign(cam, {theta:home[0], phi:home[1], zoom:1}); }
    lastScene = sc;
    resize();
  }
  function setItems(items){
    clear(extras); labels = labels.filter(L => { if (L.cls && L.cls.includes('elem')){ L.el.remove(); return false; } return true; });
    if (lastScene && lastScene.mirror) drawMirror(lastScene.mirror);
    const rad = groups[0] ? radiusOf(groups[0].userData.m) + .3 : 2.5;
    drawItems(items, rad); req();
  }
  function updateMol(k, m, lpScale){
    const g = groups[k]; if (!g) return;
    g.userData.m = m; if (lpScale !== undefined) g.userData.lpScale = lpScale;
    fillAtoms(g, m, g.userData.ghost);
    g.userData.haloG.children.forEach(h => { const a = m.atoms[h.userData.idx]; if (a) h.position.set(...a.p); });
    req();
  }
  function setGhost(op){ Object.values(ghost).forEach(mt => { mt.opacity = op; mt.depthWrite = op > .99; mt.needsUpdate = true; }); req(); }
  function setCustom(fn){
    show({mols:[]});
    custom = fn(THREE, customG, {addLabel:(html, pos, cls) => addLabel(html, {pos, cls:'note ' + (cls || '')}), V3, cylinder}) || {};
    ext = custom.ext || 5; home = custom.view || home; Object.assign(cam, {theta:home[0], phi:home[1], zoom:1});
    resize();
    return custom;
  }

  /* framing: keep the molecule clear of the boxes at the top and bottom of the stage */
  let padTop = 0, padBot = 0, viewH = 1;
  function fitR(){
    const t = Math.tan(camera.fov*DEG/2), v = Math.atan(t*(1 - (padTop + padBot)/viewH)), h = Math.atan(t*camera.aspect);
    return (ext + .5)/Math.sin(Math.min(v, h));
  }
  function placeCamera(){
    const r = fitR()*cam.zoom, {theta, phi} = cam;
    camera.position.set(r*Math.sin(phi)*Math.cos(theta), r*Math.sin(phi)*Math.sin(theta), r*Math.cos(phi));
    camera.lookAt(0,0,0);
  }
  const tmp = new THREE.Vector3();
  function placeLabels(){
    const w = canvas.clientWidth, h = canvas.clientHeight;
    world.updateMatrixWorld(true);
    labels.forEach(L => {
      if (L.mol != null){
        const g = groups[L.mol]; if (!g || !g.visible){ L.el.style.display = 'none'; return; }
        const a = g.userData.m.atoms[L.idx]; if (!a){ L.el.style.display = 'none'; return; }
        tmp.set(...(L.off ? add(a.p, L.off) : a.p)).applyMatrix4(g.matrixWorld);
      } else tmp.set(...L.pos);
      tmp.project(camera);
      if (tmp.z > 1){ L.el.style.display = 'none'; return; }
      L.el.style.display = '';
      const x = Math.min(w - 16, Math.max(16, (tmp.x + 1)/2*w)), y = Math.min(h - 10, Math.max(10, (1 - tmp.y)/2*h));
      const centred = L.cls && /\b(lig|note)\b/.test(L.cls);
      L.el.style.transform = `translate(${x}px, ${y}px) translate(-50%,-50%)${centred ? '' : ' translate(12px,-12px)'}`;
    });
  }
  const anims = new Set();
  const ease = t => t < .5 ? 2*t*t : 1 - (-2*t + 2)**2/2;
  function animate(dur, fn, done){
    if (reduced || !dur){ fn(1); if (done) done(); req(); return () => {}; }
    const a = {t0:performance.now(), dur, fn, done}; anims.add(a); req();
    return () => anims.delete(a);
  }
  function stopAnims(){ anims.clear(); }
  let pending = false;
  function req(){ if (!pending){ pending = true; requestAnimationFrame(draw); } }
  function draw(now){
    pending = false;
    if (!canvas.clientWidth) return;
    anims.forEach(a => { const t = Math.min(1, (now - a.t0)/a.dur); a.fn(ease(t)); if (t >= 1){ anims.delete(a); if (a.done) a.done(); } });
    if (custom && custom.tick) custom.tick(now);
    placeCamera(); renderer.render(scene, camera); placeLabels();
    if (anims.size || (custom && custom.animated && !reduced)) req();
  }
  function resize(){
    const w = canvas.clientWidth, h = canvas.clientHeight; if (!w || !h) return;
    renderer.setPixelRatio(Math.min(devicePixelRatio, 2)); renderer.setSize(w, h, false);
    viewH = h;
    const pt = padEl && padEl.top ? padEl.top.getBoundingClientRect() : null, pb = padEl && padEl.bottom ? padEl.bottom.getBoundingClientRect() : null, vr = canvas.getBoundingClientRect();
    padTop = pt && pt.height ? Math.max(0, Math.min(h*.3, pt.bottom - vr.top + 6)) : 0;
    padBot = pb && pb.height && pb.top < vr.bottom - 1 ? Math.max(0, Math.min(h*.4, vr.bottom - pb.top + 6)) : 0;
    camera.aspect = w/h; camera.setViewOffset(w, h, 0, (padBot - padTop)/2, w, h); camera.updateProjectionMatrix(); req();
  }
  const ro = new ResizeObserver(resize); ro.observe(canvas);
  if (padEl){ if (padEl.top) ro.observe(padEl.top); if (padEl.bottom) ro.observe(padEl.bottom); }

  /* grab: one molecule (group k) can be turned by hand. A drag that starts on it turns it about the
     screen axes; a drag that starts elsewhere still orbits the camera. onTurn(final) is called as it turns. */
  let grab = null, grabbing = null;
  const qTmp = new THREE.Quaternion(), vR = new THREE.Vector3(), vU = new THREE.Vector3();
  function setGrab(k, onTurn){ grab = k == null ? null : {k, onTurn}; grabbing = null; if (!grab) canvas.style.cursor = ''; }
  function overGrab(x, y){
    const g = grab && groups[grab.k]; if (!g || !g.visible) return false;
    const r = canvas.getBoundingClientRect(), c = g.position.clone().project(camera);
    vR.setFromMatrixColumn(camera.matrixWorld, 0);
    const e = g.position.clone().addScaledVector(vR, radiusOf(g.userData.m)).project(camera);
    const sx = (c.x + 1)/2*r.width + r.left, sy = (1 - c.y)/2*r.height + r.top, rad = Math.abs(e.x - c.x)/2*r.width;
    return Math.hypot(x - sx, y - sy) < rad*1.1 + 12;
  }
  function turnGrab(ax, ay){ // ax: radians about the screen's vertical axis, ay: about its horizontal axis
    const g = groups[grab.k];
    vU.setFromMatrixColumn(camera.matrixWorld, 1); vR.setFromMatrixColumn(camera.matrixWorld, 0);
    g.quaternion.premultiply(qTmp.setFromAxisAngle(vU, ax)).premultiply(qTmp.setFromAxisAngle(vR, ay)).normalize();
    req();
  }
  // orbit: drag to rotate, wheel or pinch to zoom, arrow keys and +/− from the keyboard
  const ptrs = new Map(), clampPhi = p => Math.min(Math.PI - .08, Math.max(.08, p)), zoomBy = f => { cam.zoom = Math.min(3, Math.max(.35, cam.zoom*f)); req(); };
  canvas.addEventListener('pointerdown', e => {
    canvas.setPointerCapture(e.pointerId); ptrs.set(e.pointerId, {x:e.clientX, y:e.clientY});
    grabbing = ptrs.size === 1 && grab && overGrab(e.clientX, e.clientY) ? e.pointerId : null;
  });
  canvas.addEventListener('pointermove', e => {
    const prev = ptrs.get(e.pointerId);
    if (!prev){ if (grab) canvas.style.cursor = overGrab(e.clientX, e.clientY) ? 'move' : ''; return; }
    const cur = {x:e.clientX, y:e.clientY};
    if (ptrs.size === 1 && grabbing === e.pointerId && grab){ turnGrab((cur.x - prev.x)*.012, (cur.y - prev.y)*.012); grab.onTurn && grab.onTurn(false); }
    else if (ptrs.size === 1){ cam.theta -= (cur.x - prev.x)*.008; cam.phi = clampPhi(cam.phi - (cur.y - prev.y)*.008); }
    else if (ptrs.size === 2){
      const other = [...ptrs].find(([id]) => id !== e.pointerId)[1];
      const d0 = Math.hypot(prev.x - other.x, prev.y - other.y), d1 = Math.hypot(cur.x - other.x, cur.y - other.y);
      if (d0 > 0 && d1 > 0) zoomBy(d0/d1);
    }
    ptrs.set(e.pointerId, cur); req();
  });
  ['pointerup','pointercancel','lostpointercapture'].forEach(t => canvas.addEventListener(t, e => {
    if (!ptrs.delete(e.pointerId)) return;
    if (grabbing === e.pointerId){ grabbing = null; if (grab && grab.onTurn) grab.onTurn(true); }
  }));
  canvas.addEventListener('wheel', e => { e.preventDefault(); zoomBy(Math.exp(e.deltaY*.0015)); }, {passive:false});
  canvas.addEventListener('keydown', e => {
    const k = {ArrowLeft:[.12,0], ArrowRight:[-.12,0], ArrowUp:[0,.1], ArrowDown:[0,-.1]}[e.key];
    if (k && e.shiftKey && grab && groups[grab.k]){ // Shift + arrows turn the grabbed molecule by 15°
      e.preventDefault(); const s = 15*DEG; turnGrab(k[0] > 0 ? -s : k[0] < 0 ? s : 0, k[1] > 0 ? -s : k[1] < 0 ? s : 0); grab.onTurn && grab.onTurn(true); return;
    }
    if (k){ e.preventDefault(); cam.theta += k[0]; cam.phi = clampPhi(cam.phi + k[1]); req(); return; }
    if (e.key === '+' || e.key === '='){ e.preventDefault(); zoomBy(1/1.12); }
    else if (e.key === '-' || e.key === '_'){ e.preventDefault(); zoomBy(1.12); }
  });
  function reset(){ cam.theta = home[0]; cam.phi = home[1]; cam.zoom = 1; req(); }
  // swing the camera round so that it looks along dir (from the tip of dir towards the origin)
  function lookFrom(dir, dur=900){
    const d = unit(dir), th1 = Math.atan2(d[1], d[0]), ph1 = clampPhi(Math.acos(Math.max(-1, Math.min(1, d[2]))));
    const th0 = cam.theta, ph0 = cam.phi; let dth = th1 - th0; dth = ((dth + Math.PI) % (2*Math.PI) + 2*Math.PI) % (2*Math.PI) - Math.PI;
    animate(dur, t => { cam.theta = th0 + dth*t; cam.phi = ph0 + (ph1 - ph0)*t; });
  }
  return {show, setItems, updateMol, addHalo, clearHalos, setGhost, setCustom, setGrab, animate, stopAnims, reset, lookFrom, req, resize,
    group:k => groups[k], get cam(){ return cam; }, radiusOf, THREE};
}

return {DEG, reduced, add, sub, mul, dot, cross, len, unit, ap, mm, rotM, reflM, OPS, EL, NAME, hex,
  N, L, D, tree, two, make, ix, mirrorMol, withAtoms, rsOf, neighbours, analyse, symOf, isChiral, symItems, symSummary, legendHTML, subTxt, viewer};
})();
