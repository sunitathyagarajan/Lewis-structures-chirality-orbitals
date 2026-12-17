/* The chirality lesson: steps, stage controls, the practice quiz, the stereocentre flowchart and the polarimeter. */
(function(){
'use strict';
const $ = id => document.getElementById(id);
const C = CH, M = CHM;
const {make, mirrorMol, withAtoms, rsOf, isChiral, symItems, symSummary, legendHTML, EL, NAME, hex, ix, neighbours,
  add, sub, mul, dot, cross, len, unit, ap, rotM, reflM, DEG} = C;
const R3 = C.viewer({view:$('stage'), canvas:$('gl'), labelsEl:$('labels'), padEl:{top:$('sttop'), bottom:$('stbottom')}});
const HELP = 'Drag to rotate · scroll or pinch to zoom · arrow keys and + / − when the model has focus';
const plain = s => String(s).replace(/<[^>]+>/g, '');
const POINT_GROUPS = 'https://sunitathyagarajan.github.io/interactive-group-theory/point-groups.html';
Object.values(M).forEach(m => Array.isArray(m) ? m.forEach(make) : make(m));

/* ---------- stage helpers ---------- */
function setName(m, title){
  if (!m){ $('molname').innerHTML = ''; return; }
  const els = m.atoms ? [...new Set(m.atoms.map(a => a.el))].filter(e => e !== 'LP' && e !== 'bb') : [];
  const lp = m.atoms && m.atoms.some(a => a.el === 'LP');
  $('molname').innerHTML = `<b>${title || m.name}</b>${m.formula ? `<span class="f">${m.formula}</span>` : ''}` +
    (els.length ? `<div class="atl">${els.map(e => `<span><i style="background:${hex(EL[e].c)}"></i>${NAME[e]}</span>`).join('')}${lp ? `<span><i style="background:${hex(EL.LP.c)}"></i>lone pair</span>` : ''}</div>` : '');
}
function setCaption(html){ $('caption').innerHTML = html || `<span class="note">${HELP}</span>`; }
let OPS = [];
function setOps(list){
  OPS = list;
  $('opbar').innerHTML = list.map((o, i) => o === '|' ? '<span class="sep" aria-hidden="true"></span>'
    : `<button type="button" class="sop${o.cls ? ' ' + o.cls : ''}" data-op="${i}"${o.pressed != null ? ` aria-pressed="${!!o.pressed}"` : ''}${o.disabled ? ' disabled' : ''}>${o.label}</button>`).join('');
}
$('opbar').addEventListener('click', e => { const b = e.target.closest('[data-op]'); if (!b || b.disabled) return; const o = OPS[+b.dataset.op]; if (o) o.run(); });
const show = sc => { if (R3){ R3.stopAnims(); R3.setGhost(1); R3.show(sc); } };

const halosFor = (m, k) => (m.centers || []).map(c => ({mol:k, idx:ix(m, c.c)}));
const rsTags = (m, k) => (m.centers || []).map(c => ({mol:k, idx:ix(m, c.c), html:rsOf(m, c.c, c.prio)}));
const rsName = m => (m.centers || []).map(c => rsOf(m, c.c, c.prio));
{ const order = ['R,R', 'S,S', 'R,S', 'S,R']; M.bc.sort((a, b) => order.indexOf(rsName(a).join()) - order.indexOf(rsName(b).join())); }
function single(m, o={}){
  return {mols:[{m}], view:o.view || m.view || [-1.25, 1.25], items:o.sym ? symItems(m) : [], halos:o.halos === false ? [] : halosFor(m, 0),
    tags:[...(o.rs ? rsTags(m, 0) : []), ...(o.tags || [])], keepView:o.keepView, ligLabels:o.ligLabels};
}
function pair(m, o={}){
  const img = o.img || mirrorMol(m), r = R3 ? R3.radiusOf(m) : 3, g = r + .8;
  return {mols:[{m, pos:[-g,0,0]}, {m:img, pos:[g,0,0], ghost:true}], mirror:{w:2*r + 1.4, h:2*r + 1.1}, view:o.view || [-Math.PI/2 + .3, 1.32],
    items:o.sym ? symItems(m, [-g,0,0]) : [],
    halos:o.halos === false ? [] : [...halosFor(m, 0), ...halosFor(img, 1)], tags:o.rs ? [...rsTags(m, 0), ...rsTags(img, 1)] : [],
    notes:[{html:o.left || 'molecule', pos:[-g, 0, -r - .6]}, {html:o.right || 'mirror image', pos:[g, 0, -r - .6]}], keepView:o.keepView};
}
// turn the mirror image (group 1) so that its three align atoms sit on the original's (group 0), then report atoms that miss
function superimpose(done){
  if (!R3) return;
  const g0 = R3.group(0), g1 = R3.group(1); if (!g0 || !g1) return;
  const m0 = g0.userData.m, m1 = g1.userData.m, al = (m0.align || [0,1,2]).map(k => ix(m0, k));
  const frame = m => { const c = m.atoms[al[0]].p, e1 = unit(sub(m.atoms[al[1]].p, c)), t = sub(m.atoms[al[2]].p, c), e2 = unit(sub(t, mul(e1, dot(t, e1)))); return {c, e:[e1, e2, cross(e1, e2)]}; };
  const A = frame(m0), B = frame(m1), Rm = [];
  for (let r=0;r<3;r++) for (let c=0;c<3;c++) Rm.push(A.e[0][r]*B.e[0][c] + A.e[1][r]*B.e[1][c] + A.e[2][r]*B.e[2][c]);
  const p0 = g0.position.toArray(), T = sub(add(p0, A.c), ap(Rm, B.c)), T3 = R3.THREE;
  const qT = new T3.Quaternion().setFromRotationMatrix(new T3.Matrix4().set(Rm[0],Rm[1],Rm[2],0, Rm[3],Rm[4],Rm[5],0, Rm[6],Rm[7],Rm[8],0, 0,0,0,1));
  const q0 = g1.quaternion.clone(), s0 = g1.position.clone(), sT = new T3.Vector3(...T);
  R3.clearHalos(0); R3.clearHalos(1);
  R3.animate(1700, t => { g1.position.lerpVectors(s0, sT, t); g1.quaternion.slerpQuaternions(q0, qT, t); R3.setGhost(1 - .5*t); }, () => {
    const bad = [];
    m1.atoms.forEach((a, i) => {
      const w = add(T, ap(Rm, a.p)); let best = -1, bd = 1e9;
      m0.atoms.forEach((b, j) => { const d = len(sub(add(p0, b.p), w)); if (d < bd){ bd = d; best = j; } });
      if (bd > .3 || m0.atoms[best].el !== a.el) bad.push({i, el:a.el, on:bd > .3 ? null : m0.atoms[best].el});
    });
    bad.forEach(b => R3.addHalo(1, b.i, 0xff5a5a, 2.4));
    if (!bad.length) m1.atoms.forEach((a, i) => { if (!['H','LP','bb'].includes(a.el)) R3.addHalo(1, i, 0x5fd09a, 2.0); });
    if (done) done(bad, m0);
  });
}
const listAnd = a => a.length < 2 ? a.join('') : a.slice(0, -1).join(', ') + ' and ' + a[a.length - 1];
// a "Try to superimpose" button that becomes "Separate" once pressed; st needs pair, sym and sup flags
function supOp(st, redraw){
  return {label:st.sup ? 'Separate' : 'Try to superimpose', cls:'sup', disabled:!st.pair, run:() => {
    if (st.sup){ st.sup = false; redraw(); return; }
    st.hand = false;
    const keep = st.sym; st.sym = false; redraw(); st.sym = keep; st.sup = true;
    const b = $('opbar').querySelector('.sup'); if (b) b.textContent = 'Separate';
    superimpose((bad, m0) => setCaption(superCaption(bad, m0)));
  }};
}
/* ---------- turn it yourself: the student turns the mirror image by hand and slides it onto the original ---------- */
// buttons for a step that shows a mirror pair: o.auto adds the automatic "Try to superimpose" button
function superOps(st, redraw, o={auto:true}){
  const on = !!(st.hand && st.pair);
  if (on && R3 && R3.group(0)){ const key = molKey(R3.group(0).userData.m); if (st.hkey !== key){ st.hkey = key; st.hq = null; st.over = false; } }
  const ops = o.auto ? [supOp(st, redraw)] : [];
  ops.push({label:'Turn it yourself', pressed:on, disabled:!st.pair, run:() => { st.hand = !on; st.sup = false; redraw(); }});
  if (on){
    ops.push({label:st.over ? 'Slide apart' : 'Slide together', cls:'hslide', run:() => handSlide(st)},
             {label:'Undo turns', run:() => handUndo(st)});
    queueMicrotask(() => handStart(st));    // the draw function calls show() before it builds its buttons
  }
  return ops;
}
const HTOL = .45, HSNAP = .75;
let HS = null;                               // the step state while hand mode is running
const molKey = m => m.atoms.slice(0, 4).map(a => a.el + a.p.map(x => x.toFixed(2)).join()).join('|');
function handStart(st){
  if (!R3 || !st.hand || !st.pair) return;
  const g0 = R3.group(0), g1 = R3.group(1); if (!g0 || !g1) return;
  st.home1 = g1.position.toArray(); HS = st;
  if (st.hq) g1.quaternion.fromArray(st.hq);
  if (st.over) g1.position.copy(g0.position);
  R3.clearHalos(0); R3.clearHalos(1); R3.setGhost(st.over ? .62 : 1);
  R3.setGrab(1, final => handTurned(st, final));
  handReport(st, true);
}
// for each atom of the image: the nearest atom of the original, after the image's own rotation (both are centred on their own origin)
function handMatch(){
  const g0 = R3.group(0), g1 = R3.group(1), m0 = g0.userData.m, m1 = g1.userData.m, T3 = R3.THREE, v = new T3.Vector3();
  return m1.atoms.map((a, i) => {
    v.set(...a.p).applyQuaternion(g1.quaternion); const w = v.toArray();
    let best = -1, bd = 1e9, bs = -1, bsd = 1e9;
    m0.atoms.forEach((b, j) => { const d = len(sub(b.p, w)); if (d < bd){ bd = d; best = j; } if (b.el === a.el && d < bsd){ bsd = d; bs = j; } });
    return {i, el:a.el, w, near:best, nd:bd, same:bs, sd:bsd, ok:bd < HTOL && m0.atoms[best].el === a.el};
  });
}
function handTurned(st, final){
  st.hq = R3.group(1).quaternion.toArray();
  if (!final){ handReport(st, false); return; }
  // click into place: fit the image onto the atoms that are already close to an identical atom
  const res = handMatch(), m0 = R3.group(0).userData.m, pts = res.filter(r => r.sd < HSNAP && len(r.w) > .3).map(r => [r.w, m0.atoms[r.same].p]);
  const dirs = pts.map(p => unit(p[1])), spread = dirs.some((a, k) => dirs.slice(k + 1).some(b => len(cross(a, b)) > .3));
  const dq = spread ? fitRotation(pts) : null;
  if (!dq){ handReport(st, true); return; }
  const g1 = R3.group(1), q0 = g1.quaternion.clone(), q1 = dq.clone().multiply(q0);
  if (q0.angleTo(q1) < 1e-3){ handReport(st, true); return; }
  R3.animate(260, t => g1.quaternion.slerpQuaternions(q0, q1, t), () => { st.hq = g1.quaternion.toArray(); handReport(st, true); });
}
// best rotation taking each p onto its q (Horn's quaternion method; largest eigenvector by power iteration)
function fitRotation(pairs){
  let S = [[0,0,0],[0,0,0],[0,0,0]];
  pairs.forEach(([p, q]) => { for (let a=0;a<3;a++) for (let b=0;b<3;b++) S[a][b] += p[a]*q[b]; });
  const [[xx,xy,xz],[yx,yy,yz],[zx,zy,zz]] = S;
  const N = [[xx+yy+zz, yz-zy, zx-xz, xy-yx], [yz-zy, xx-yy-zz, xy+yx, zx+xz], [zx-xz, xy+yx, -xx+yy-zz, yz+zy], [xy-yx, zx+xz, yz+zy, -xx-yy+zz]];
  const c = N.reduce((s, r) => s + r.reduce((t, x) => t + Math.abs(x), 0), 0) + 1e-9;
  let v = [1, .01, .02, .03];
  for (let it=0; it<200; it++){
    const w = N.map((r, a) => r.reduce((t, x, b) => t + x*v[b], 0) + c*v[a]), n = Math.hypot(...w);
    v = w.map(x => x/n);
  }
  return new R3.THREE.Quaternion(v[1], v[2], v[3], v[0]).normalize();
}
function handReport(st, final){
  if (!R3 || HS !== st) return;
  const res = handMatch(), m0 = R3.group(0).userData.m, n = res.length, good = res.filter(r => r.ok).length;
  if (final){
    R3.clearHalos(1);
    if (st.over || good === n) res.forEach(r => { if (r.ok){ if (!['H','LP','bb'].includes(r.el)) R3.addHalo(1, r.i, 0x5fd09a, 2.0); } else if (r.el !== 'bb') R3.addHalo(1, r.i, 0xff5a5a, 2.3); });
  }
  const swaps = [...new Set(res.filter(r => !r.ok && r.nd < HTOL).map(r => `${NAME[r.el]} sits where the original has ${NAME[m0.atoms[r.near].el]}`))];
  let msg;
  if (good === n) msg = `<b class="ok">✓ ${n} of ${n} atoms match.</b> Every atom of the image lands on an identical atom: the mirror image is the same molecule, so it is <b>achiral</b>.`;
  else if (!st.over) msg = `<b>${good} of ${n} atoms</b> already line up. <span class="note">Drag the mirror image to turn it any way you like (drag empty space to turn the view), then press <b>Slide together</b>.</span>`;
  else msg = `<b class="no">${good} of ${n} atoms match</b> (green); red atoms have no identical partner.${swaps.length ? ' ' + listAnd(swaps.slice(0, 2)) + '.' : ''} <span class="note">Keep turning: release near a good fit and it clicks into place. If no turn ever gets every atom green, the molecule is <b>chiral</b>.</span>`;
  setCaption(msg + (final ? ' <span class="note">Shift + arrow keys also turn the image.</span>' : ''));
}
function handSlide(st){
  if (!R3 || HS !== st) return;
  const g0 = R3.group(0), g1 = R3.group(1), T3 = R3.THREE, a = g1.position.clone();
  st.over = !st.over;
  const b = st.over ? g0.position.clone() : new T3.Vector3(...st.home1);
  const btn = $('opbar').querySelector('.hslide'); if (btn) btn.textContent = st.over ? 'Slide apart' : 'Slide together';
  R3.animate(900, t => { g1.position.lerpVectors(a, b, t); R3.setGhost(st.over ? 1 - .38*t : .62 + .38*t); }, () => handReport(st, true));
}
function handUndo(st){
  if (!R3 || HS !== st) return;
  const g1 = R3.group(1), q0 = g1.quaternion.clone(), q1 = new R3.THREE.Quaternion();
  R3.animate(500, t => g1.quaternion.slerpQuaternions(q0, q1, t), () => { st.hq = null; handReport(st, true); });
}
function superCaption(bad, m){
  const al = (m.align || [0,1,2]).map(k => NAME[m.atoms[ix(m, k)].el]);
  if (!bad.length) return '<b class="ok">✓ Every atom lands on an identical atom.</b> The mirror image is the same molecule, so it is <b>achiral</b>.';
  const pairs = [...new Set(bad.filter(b => b.on).map(b => `${NAME[b.el]} lands on ${NAME[b.on]}`))];
  const empty = bad.some(b => !b.on);
  return `<b class="no">✗ No match.</b> With ${listAnd(al)} lined up, ${pairs.length ? listAnd(pairs) : ''}${pairs.length && empty ? ', and other atoms' : empty ? 'some atoms' : ''}${empty ? ' land on empty space' : ''} (red). No other turn does better: the molecule is <b>chiral</b>.`;
}
function symCaption(m){
  const bits = symSummary(m), chiral = isChiral(m);
  if (!bits.length) return '<b>No symmetry elements</b> except the identity (point group <i>C</i><sub>1</sub>). Nothing reflects the molecule onto itself: <b class="no">chiral</b>.';
  const items = symItems(m);
  return `${legendHTML(items)}<br>${chiral ? 'Only proper rotation axes: these do not make a mirror image, so the molecule is still <b class="no">chiral</b>.' : 'A mirror plane, inversion centre or <i>S</i><sub><i>n</i></sub> axis is present, so the molecule is <b class="ok">achiral</b>.'}`;
}
function subtree(m, root, block){
  const seen = new Set([block, root]), q = [root], out = [root];
  while (q.length){ const i = q.pop(); neighbours(m, i).forEach(({j}) => { if (!seen.has(j)){ seen.add(j); out.push(j); q.push(j); } }); }
  return out;
}
// pyramidal inversion: every group swings through the plane, the lone pair shrinks and reappears on the other side
function inverted(m, t){
  const ci = ix(m, m.centers[0].c), li = ix(m, 'lp'), c = m.atoms[ci].p, n = unit(sub(m.atoms[li].p, c));
  const atoms = m.atoms.map(a => ({el:a.el, p:a.p.slice()}));
  neighbours(m, ci).forEach(({j}) => {
    if (j === li) return;
    const d = unit(sub(m.atoms[j].p, c)), d2 = sub(d, mul(n, 2*dot(d, n))), th = Math.acos(Math.max(-1, Math.min(1, dot(d, d2))));
    const R = rotM(cross(d, d2), th*t);
    subtree(m, j, ci).forEach(k => { atoms[k].p = add(c, ap(R, sub(m.atoms[k].p, c))); });
  });
  atoms[li].p = add(c, mul(n, .62*(t < .5 ? 1 : -1)));
  const lpScale = []; lpScale[li] = Math.abs(Math.cos(Math.PI*t));
  return {atoms, lpScale};
}

/* ---------- step 1: what is chirality ---------- */
const S1 = {m:'chfclbr', pair:true, sym:false, sup:null};
function s1draw(){
  S1.sup = false;
  const m = M[S1.m];
  show(S1.pair ? pair(m, {sym:S1.sym, halos:false}) : single(m, {sym:S1.sym, halos:false}));
  setName(m);
  setCaption(S1.sym ? symCaption(m) : S1.pair ? 'Left: the molecule. Right: its reflection in the mirror. Press <b>Try to superimpose</b> to turn the image onto the original.' : '');
  setOps([
    {label:'CHFClBr', pressed:S1.m === 'chfclbr', run:() => { S1.m = 'chfclbr'; s1draw(); }},
    {label:'CH<sub>2</sub>ClBr', pressed:S1.m === 'ch2clbr', run:() => { S1.m = 'ch2clbr'; s1draw(); }}, '|',
    {label:'Mirror image', pressed:S1.pair, run:() => { S1.pair = !S1.pair; s1draw(); }},
    ...superOps(S1, s1draw),
    {label:'Symmetry elements', pressed:S1.sym, run:() => { S1.sym = !S1.sym; s1draw(); }}
  ]);
}

/* ---------- step 2: beyond carbon ---------- */
const S2 = {k:'chfclbr', pair:false, cur:null, busy:false};
const S2MOL = {chfclbr:'Carbon', sihfclbr:'Silicon', phosphine:'Phosphorus', sulfoxide:'Sulfur', amine:'Nitrogen'};
const S2NOTE = {
  chfclbr:'Four different atoms round a tetrahedral carbon.',
  sihfclbr:'Silicon is in the same group as carbon and also makes four tetrahedral bonds.',
  phosphine:'Three different groups and a lone pair (blue lobe). Pyramidal inversion at P is slow (barrier about 130 kJ mol<sup>−1</sup>), so the enantiomers keep their shape for years at room temperature.',
  sulfoxide:'S carries O, CH<sub>3</sub>, CH<sub>2</sub>CH<sub>3</sub> and a lone pair. Sulfoxides keep their configuration at room temperature.',
  amine:'The lone pair counts as the fourth group, but the N atom flips inside out millions of times a second. Press <b>Invert N</b>.'
};
function s2draw(){
  const base = M[S2.k], m = S2.cur || base;
  show(S2.pair ? pair(m, {rs:true}) : single(m, {rs:true}));
  setName(m);
  setCaption(`${S2NOTE[S2.k]} <span class="note">Gold glow: the stereocentre, labelled R or S.</span>`);
  const inv = S2.k === 'amine' || S2.k === 'phosphine';
  setOps([...Object.entries(S2MOL).map(([k, lab]) => ({label:lab, pressed:S2.k === k, run:() => { S2.k = k; S2.cur = null; s2draw(); }})), '|',
    {label:'Mirror image', pressed:S2.pair, run:() => { S2.pair = !S2.pair; s2draw(); }},
    {label:S2.k === 'phosphine' ? 'Invert P' : 'Invert N', disabled:!inv || S2.pair, run:s2invert}]);
}
function s2invert(){
  if (!R3 || S2.busy) return;
  const m = S2.cur || M[S2.k], before = rsName(m)[0];
  S2.busy = true;
  R3.animate(S2.k === 'phosphine' ? 2600 : 1400, t => { const r = inverted(m, t); R3.updateMol(0, withAtoms(m, r.atoms), r.lpScale); }, () => {
    const r = inverted(m, 1); S2.cur = withAtoms(m, r.atoms); S2.busy = false;
    s2draw();
    const after = rsName(S2.cur)[0];
    setCaption(S2.k === 'amine'
      ? `<b>${before} → ${after}.</b> The umbrella flip turned the molecule into its own mirror image. For amines this happens millions of times a second (barrier about 25 kJ mol<sup>−1</sup>), so the two enantiomers cannot be kept apart.`
      : `<b>${before} → ${after}.</b> The same flip at phosphorus has a barrier of about 130 kJ mol<sup>−1</sup>: at room temperature it takes many years, so P-stereocentres are stable.`);
  });
}

/* ---------- step 3: geometry ---------- */
const S3 = {k:'gTet', pair:false, sym:false};
const S3LIST = [['gPlanar','Trigonal planar'], ['gTet','Tetrahedral X<i>abcd</i>'], ['gTet2','Tetrahedral X<i>a</i><sub>2</sub><i>bc</i>'], ['gPyr','Pyramidal + lone pair'], ['gSq','Square planar']];
function s3draw(){
  const m = M[S3.k];
  show(S3.pair ? pair(m, {sym:S3.sym, halos:false}) : single(m, {sym:S3.sym, halos:false}));
  setName(m);
  setCaption(S3.sym ? symCaption(m) : 'X is the central atom; <i>a</i>, <i>b</i>, <i>c</i> and <i>d</i> are four different groups. Turn on <b>Symmetry elements</b> to draw every mirror plane.');
  setOps([...S3LIST.map(([k, lab]) => ({label:lab, pressed:S3.k === k, run:() => { S3.k = k; s3draw(); }})), '|',
    {label:'Mirror image', pressed:S3.pair, run:() => { S3.pair = !S3.pair; s3draw(); }},
    ...superOps(S3, s3draw, {auto:false}),
    {label:'Symmetry elements', pressed:S3.sym, run:() => { S3.sym = !S3.sym; s3draw(); }}]);
}

/* ---------- step 4: stereocentre vs chiral molecule ---------- */
const S4 = {k:'allene13', pair:true, sym:false};
const S4LIST = [['allene13','1,3-Dichloroallene'], ['allene11','1,1-Dichloroallene'], ['butanol','Butan-2-ol'], ['dibromoMeso','<i>meso</i>-2,3-Dibromobutane']];
function s4draw(){
  S4.sup = false;
  const m = M[S4.k], nC = (m.centers || []).length;
  show(S4.pair ? pair(m, {sym:S4.sym}) : single(m, {sym:S4.sym}));
  setName(m);
  setCaption(S4.sym ? symCaption(m) : `${nC ? `<b>${nC} stereocentre${nC > 1 ? 's' : ''}</b> (gold).` : '<b>No stereocentre.</b>'} Chiral molecule? Try to superimpose the mirror image, or look for symmetry elements.`);
  setOps([...S4LIST.map(([k, lab]) => ({label:lab, pressed:S4.k === k, run:() => { S4.k = k; s4draw(); }})), '|',
    {label:'Mirror image', pressed:S4.pair, run:() => { S4.pair = !S4.pair; s4draw(); }},
    ...superOps(S4, s4draw),
    {label:'Symmetry elements', pressed:S4.sym, run:() => { S4.sym = !S4.sym; s4draw(); }}]);
}

/* ---------- step 5: enantiomers and R/S ---------- */
const S5 = {which:'R', both:false, prio:true};
function butanols(){ const m = M.butanol, im = mirrorMol(m); return rsName(m)[0] === 'R' ? {R:m, S:im} : {R:im, S:m}; }
function s5draw(){
  const B = butanols(), m = B[S5.which];
  const c = m.centers[0], ptags = S5.prio ? c.prio.map((k, n) => ({idx:ix(m, k), html:String(n + 1), cls:'prio'})) : [];
  if (S5.both){
    const sc = pair(B.R, {img:B.S, rs:true, left:'(R)-butan-2-ol', right:'(S)-butan-2-ol'});
    if (S5.prio){ sc.tags.push(...B.R.centers[0].prio.map((k, n) => ({mol:0, idx:ix(B.R, k), html:String(n + 1), cls:'prio'})), ...B.S.centers[0].prio.map((k, n) => ({mol:1, idx:ix(B.S, k), html:String(n + 1), cls:'prio'}))); }
    show(sc); setName({name:'Butan-2-ol, both enantiomers', formula:'CH<sub>3</sub>CH(OH)CH<sub>2</sub>CH<sub>3</sub>', atoms:m.atoms});
  } else { show(single(m, {rs:true, tags:ptags})); setName(m, `(${S5.which})-Butan-2-ol`); }
  setCaption(S5.prio ? 'Priorities: <b>1</b> OH, <b>2</b> CH<sub>2</sub>CH<sub>3</sub>, <b>3</b> CH<sub>3</sub>, <b>4</b> H. With 4 pointing away, 1 → 2 → 3 clockwise is R, anticlockwise is S.' : '');
  setOps([{label:'(R)-Butan-2-ol', pressed:!S5.both && S5.which === 'R', run:() => { S5.both = false; S5.which = 'R'; s5draw(); }},
    {label:'(S)-Butan-2-ol', pressed:!S5.both && S5.which === 'S', run:() => { S5.both = false; S5.which = 'S'; s5draw(); }},
    {label:'Both, as mirror images', pressed:S5.both, run:() => { S5.both = true; s5draw(); }}, '|',
    {label:'Priorities 1–4', pressed:S5.prio, run:() => { S5.prio = !S5.prio; s5draw(); }},
    {label:'View with H at the back', disabled:S5.both, run:() => { const C2 = m.atoms[ix(m, 'c2')].p, H = m.atoms[ix(m, 'h')].p; R3 && R3.lookFrom(sub(C2, H)); setCaption(`H (4) now points straight away from you. Follow 1 → 2 → 3: ${S5.which === 'R' ? '<b>clockwise, so R</b>' : '<b>anticlockwise, so S</b>'}.`); }}]);
}

/* ---------- step 6: several stereocentres ---------- */
const S6 = {a:0, b:1, sup:false};
const bcName = m => { const [a, b] = rsName(m); return `(2${a},3${b})`; };
function relation(m1, m2){
  const a = rsName(m1), b = rsName(m2);
  if (a.join() === b.join()) return 'id';
  return a.every((x, k) => x !== b[k]) ? 'en' : 'di';
}
const REL = {id:['Identical', 'The same configuration at both centres: these are the same compound.'], en:['Enantiomers', 'Every stereocentre is inverted: non-superimposable mirror images, with identical physical properties in an achiral setting.'], di:['Diastereomers', 'Some centres match and some are inverted: stereoisomers that are not mirror images. Diastereomers have different melting points, boiling points and solubilities.']};
function s6draw(){
  const A = M.bc[S6.a], B = M.bc[S6.b], r = R3 ? Math.max(R3.radiusOf(A), R3.radiusOf(B)) : 3, g = r + .7;
  show({mols:[{m:A, pos:[-g,0,0]}, {m:B, pos:[g,0,0], ghost:true}], view:A.view, halos:[...halosFor(A,0), ...halosFor(B,1)], tags:[...rsTags(A,0), ...rsTags(B,1)],
    notes:[{html:bcName(A), pos:[-g,0,-r - .6], cls:'big'}, {html:bcName(B), pos:[g,0,-r - .6], cls:'big'}]});
  setName(A, '2-Bromo-3-chlorobutane: two stereoisomers');
  const rel = relation(A, B);
  setCaption(`<b>${bcName(A)}</b> and <b>${bcName(B)}</b>: <b>${REL[rel][0].toLowerCase()}</b>. Press <b>Superimpose</b> to test it.`);
  setOps([{label:'Superimpose right onto left', run:() => { superimpose(bad => setCaption(bad.length ? `<b class="no">✗ They do not match</b>: ${REL[rel][0].toLowerCase()}, not identical.` : '<b class="ok">✓ Perfect overlap</b>: identical.')); }},
    {label:'Separate', run:s6draw}]);
  const el = $('s6verdict'); if (el){ el.className = 'verdict ' + rel; el.textContent = REL[rel][0]; $('s6why').textContent = REL[rel][1]; }
  document.querySelectorAll('[data-s6]').forEach(b => { const [side, k] = b.dataset.s6.split(':'); b.setAttribute('aria-pressed', String(S6[side] === +k)); });
}

/* ---------- step 7: practice quiz ---------- */
const QUIZ = [
  {m:'chfclbr', chiral:true, n:1, why:'The carbon carries four different atoms (H, F, Cl, Br). There is no mirror plane or inversion centre.'},
  {m:'ch2cl2', chiral:false, n:0, why:'The carbon carries two H and two Cl. Two mirror planes pass through it (point group <i>C</i><sub>2v</sub>).'},
  {m:'butanol', chiral:true, n:1, why:'C2 carries H, OH, CH<sub>3</sub> and CH<sub>2</sub>CH<sub>3</sub>: four different groups.'},
  {m:'propanol', chiral:false, n:0, why:'C2 carries two identical CH<sub>3</sub> groups. A mirror plane passes through H, C2 and O.'},
  {m:'lactic', chiral:true, n:1, why:'C2 carries H, OH, CH<sub>3</sub> and COOH. Muscle makes (S)-lactic acid.'},
  {m:'alanine', chiral:true, n:1, why:'The α-carbon carries H, NH<sub>2</sub>, CH<sub>3</sub> and COOH. Proteins are built from (S)-alanine (L-alanine).'},
  {m:'glycine', chiral:false, n:0, why:'The α-carbon carries two H atoms, so glycine has a mirror plane. It is the only achiral amino acid found in proteins.'},
  {m:'glyceraldehyde', chiral:true, n:1, why:'C2 carries H, OH, CHO and CH<sub>2</sub>OH. (R)-Glyceraldehyde is D-glyceraldehyde, the reference for the D/L names of sugars.'},
  {m:'sulfoxide', chiral:true, n:1, why:'The S atom carries O, CH<sub>3</sub>, CH<sub>2</sub>CH<sub>3</sub> and a lone pair: four different groups, and it does not invert at room temperature.'},
  {m:'allene13', chiral:true, n:0, why:'No atom is a stereocentre (the end carbons are trigonal, the middle one linear), but the two ends are twisted 90° apart and each carries two different groups. There is only a <i>C</i><sub>2</sub> axis: axial chirality.'},
  {m:'allene11', chiral:false, n:0, why:'One end carries two identical Cl atoms, so the plane of that end is a mirror plane.'},
  {m:'h2o2', chiral:true, n:0, why:'The skewed H–O–O–H has only a <i>C</i><sub>2</sub> axis, so each twisted form is chiral, but rotation about O–O converts one into the other almost instantly, so they cannot be separated.'},
  {m:'cisDCE', chiral:false, n:0, why:'A flat molecule: its own plane is a mirror plane. The C atoms are trigonal (sp<sup>2</sup>).'},
  {m:'dibromoMeso', chiral:false, n:2, why:'Two stereocentres, (2R,3S), but the centre of the C2–C3 bond is a centre of inversion. This is the <i>meso</i> isomer.'},
  {m:'dibromoRR', chiral:true, n:2, why:'Two stereocentres with the same label, (2R,3R) or (2S,3S). There is a <i>C</i><sub>2</sub> axis but no mirror plane or inversion centre.'},
  {m:'tartMesoEcl', chiral:false, n:2, why:'Two stereocentres, but in this eclipsed conformation a mirror plane cuts the C2–C3 bond in half. <i>meso</i>-Tartaric acid is achiral.'}
];
const QZ = {i:0, stage:0, a1:null, a2:null, show:false, pair:false, solved:new Set(), right:0, total:0};
function quizMol(){ return M[QUIZ[QZ.i].m]; }
function quizStage(){
  const q = QUIZ[QZ.i], m = quizMol();
  show(QZ.pair ? pair(m, {sym:QZ.show, halos:QZ.show}) : single(m, {sym:QZ.show, halos:QZ.show}));
  setName(m);
  setCaption(QZ.show ? `${symCaption(m)}${(m.centers || []).length ? ' <span class="note">Gold glow: stereocentre.</span>' : ''}` : 'Decide from the model, then answer on the right. <span class="note">Show me draws the symmetry elements and stereocentres.</span>');
  setOps([{label:'Mirror image', pressed:QZ.pair, run:() => { QZ.pair = !QZ.pair; quizStage(); }},
    ...superOps(QZ, quizStage, {auto:false}),
    {label:QZ.show ? 'Hide elements' : 'Show me', pressed:QZ.show, run:() => { QZ.show = !QZ.show; quizStage(); quizRender(); }}]);
}
function ansBtns(opts, chosen, exp, attr){
  return opts.map(([v, lab]) => {
    let c = 'ans' + (typeof v === 'number' ? ' num' : ''), extra = '';
    if (chosen != null){ if (v === exp) c += ' right'; else if (v === chosen) c += ' wrong'; extra = ' disabled'; }
    return `<button type="button" class="${c}" data-${attr}="${v}"${extra}>${lab}</button>`;
  }).join('');
}
function quizRender(){
  const q = QUIZ[QZ.i], m = quizMol(), card = $('qcard'); if (!card) return;
  const name = m.name;
  let h = `<div class="qmeta"><span>${QZ.stage < 2 ? 'Question ' + (QZ.stage + 1) + ' of 2' : 'Result'}</span><span>${QZ.total ? QZ.right + ' / ' + QZ.total + ' right' : ''}</span></div>`;
  const yn = [[true, 'Chiral'], [false, 'Achiral']], nums = [[0,'0'], [1,'1'], [2,'2'], [3,'3']];
  if (QZ.stage >= 0) h += `<div class="qh">Is ${name} chiral?</div><div class="answers">${ansBtns(yn, QZ.a1, q.chiral, 'q1')}</div>`;
  if (QZ.a1 != null) h += `<div class="fb ${QZ.a1 === q.chiral ? 'ok' : 'no'}"><b class="t">${QZ.a1 === q.chiral ? '✓ Correct.' : '✗ Not quite.'}</b> ${q.chiral ? 'Chiral.' : 'Achiral.'} ${q.why}</div>`;
  if (QZ.stage >= 1) h += `<div class="qh">How many stereocentres does it have?</div><div class="answers">${ansBtns(nums, QZ.a2, q.n, 'q2')}</div>`;
  if (QZ.a2 != null) h += `<div class="fb ${QZ.a2 === q.n ? 'ok' : 'no'}"><b class="t">${QZ.a2 === q.n ? '✓ Correct.' : '✗ Not quite.'}</b> ${q.n === 0 ? 'None.' : q.n === 1 ? 'One.' : q.n + '.'} ${q.n === 0 && q.chiral ? 'A molecule can be chiral without any stereocentre.' : q.n >= 2 && !q.chiral ? 'Stereocentres do not guarantee chirality.' : ''}</div>`;
  h += `<div class="btnrow">${QZ.stage === 2 ? '<button type="button" class="btn primary" data-q="next">Next molecule →</button>' : ''}<button type="button" class="btn" data-q="show" aria-pressed="${QZ.show}">${QZ.show ? 'Hide elements' : 'Show me'}</button>${QZ.a1 != null ? '<button type="button" class="btn link" data-q="restart">Try again</button>' : ''}</div>`;
  card.innerHTML = h;
}
function quizStart(i){
  Object.assign(QZ, {i, stage:0, a1:null, a2:null, show:false});
  const sel = $('qsel'); if (sel){ sel.innerHTML = quizOptions(); sel.value = String(i); }
  quizStage(); quizRender();
}
const quizOptions = () => QUIZ.map((q, i) => `<option value="${i}">${QZ.solved.has(i) ? '✓ ' : ''}${plain(M[q.m].name)}</option>`).join('');
function quizClick(e){
  const b = e.target.closest('button'); if (!b || b.disabled) return;
  const q = QUIZ[QZ.i];
  if (b.dataset.q1 != null){ QZ.a1 = b.dataset.q1 === 'true'; QZ.total++; if (QZ.a1 === q.chiral) QZ.right++; QZ.stage = 1; quizRender(); return; }
  if (b.dataset.q2 != null){ QZ.a2 = +b.dataset.q2; QZ.total++; if (QZ.a2 === q.n) QZ.right++; QZ.stage = 2; QZ.show = true; QZ.solved.add(QZ.i); quizStage(); quizRender(); $('qsel').innerHTML = quizOptions(); $('qsel').value = String(QZ.i); return; }
  if (b.dataset.q === 'show'){ QZ.show = !QZ.show; quizStage(); quizRender(); return; }
  if (b.dataset.q === 'restart'){ quizStart(QZ.i); return; }
  if (b.dataset.q === 'next'){ const order = [...QUIZ.keys()].map(k => (QZ.i + 1 + k) % QUIZ.length); quizStart(order.find(k => !QZ.solved.has(k)) ?? (QZ.i + 1) % QUIZ.length); return; }
  if (b.id === 'qrand'){ const pool = [...QUIZ.keys()].filter(k => k !== QZ.i && !QZ.solved.has(k)); const list = pool.length ? pool : [...QUIZ.keys()].filter(k => k !== QZ.i); quizStart(list[Math.floor(Math.random()*list.length)]); }
}

/* ---------- step 8: flowchart ---------- */
const FCM = [
  {m:'butanol', lab:{c1:'C1', c2:'C2', c3:'C3', c4:'C4'}},
  {m:'propanol', lab:{c1:'C1', c2:'C2', c3:'C3'}},
  {m:'lactic', lab:{c1:'C1', c2:'C2', c3:'C3'}},
  {m:'alanine', lab:{c1:'C1', c2:'C2', c3:'C3', n:'N'}},
  {m:'glycine', lab:{c1:'C1', c2:'C2', n:'N'}},
  {m:'glyceraldehyde', lab:{c1:'C1', c2:'C2', c3:'C3'}},
  {m:'allene13', lab:{c1:'C1', c2:'C2', c3:'C3'}},
  {m:'dibromoMeso', lab:{c1:'C1', ca:'C2', cb:'C3', "c1'":'C4'}},
  {m:'dibromoRR', lab:{c1:'C1', ca:'C2', cb:'C3', "c1'":'C4'}},
  {m:'tartMesoEcl', lab:{c1:'C1', ca:'C2', cb:'C3', "c1'":'C4'}}
];
const VAL = {C:4, Si:4, N:5, P:5, O:6, S:6};
const subH = n => n > 1 ? `<sub>${n}</sub>` : '';
function gname(m, parent, i){
  const a = m.atoms[i]; if (a.el === 'LP') return 'lone pair';
  const nb = neighbours(m, i).filter(x => x.j !== parent), H = nb.filter(x => m.atoms[x.j].el === 'H').length;
  const heavy = nb.filter(x => !['H','LP'].includes(m.atoms[x.j].el));
  const isOH = x => m.atoms[x.j].el === 'O' && x.o === 1 && neighbours(m, x.j).some(y => m.atoms[y.j].el === 'H');
  if (a.el === 'C' && !H && heavy.length === 2 && heavy.some(x => x.o === 2 && m.atoms[x.j].el === 'O') && heavy.some(isOH)) return 'COOH';
  if (a.el === 'C' && H === 1 && heavy.length === 1 && heavy[0].o === 2 && m.atoms[heavy[0].j].el === 'O') return 'CHO';
  const subs = heavy.map(x => ({s:(x.o === 2 ? '=' : '') + gname(m, i, x.j), n:subtree(m, x.j, i).length})).sort((p, q) => p.n - q.n).map(x => x.s);
  let s = a.el + (H ? 'H' + subH(H) : '');
  if (subs.length === 1) s += subs[0]; else if (subs.length > 1) s += subs.slice(0, -1).map(x => `(${x})`).join('') + subs[subs.length - 1];
  return s;
}
function canonStr(m, parent, i, o){
  const kids = neighbours(m, i).filter(x => x.j !== parent).map(x => canonStr(m, i, x.j, x.o)).sort();
  return o + m.atoms[i].el + '(' + kids.join(',') + ')';
}
function atomInfo(m, i){
  const a = m.atoms[i], nb = neighbours(m, i), heavy = nb.filter(x => m.atoms[x.j].el !== 'LP');
  const dbl = heavy.filter(x => x.o === 2).length, lp = Math.max(0, ((VAL[a.el] || 4) - heavy.reduce((s, x) => s + x.o, 0))/2);
  const geom = dbl ? (heavy.length === 2 ? 'linear' : 'trigonal planar') : heavy.length + lp === 4 ? 'tetrahedral' : 'other';
  const groups = heavy.map(x => ({key:canonStr(m, i, x.j, x.o), name:gname(m, i, x.j)}));
  for (let k=0;k<lp;k++) groups.push({key:'LP', name:'lone pair'});
  return {tet:geom === 'tetrahedral', geom, groups, lp, heavy:heavy.length, dbl, diff:groups.length === 4 && new Set(groups.map(g => g.key)).size === 4};
}
const NUMW = ['', 'one', 'two', 'three', 'four'];
const plural = n => n === 'H' ? 'H atoms' : n === 'lone pair' ? 'lone pairs' : `${n} groups`;
function whyTet(lab, I){
  if (I.tet) return `${lab} has four electron domains (${I.lp ? `${NUMW[I.heavy]} bonded groups and ${NUMW[I.lp]} lone pair${I.lp > 1 ? 's' : ''}` : 'four bonded groups'}), so it is tetrahedral.`;
  return I.geom === 'linear' ? `${lab} has two double bonds, so it is linear (sp): its neighbours lie on one line, which lies in many mirror planes.`
    : `${lab} has a double bond, so it is trigonal planar (sp<sup>2</sup>). Its three neighbours lie in one plane, and that plane is a mirror plane.`;
}
function whyDiff(lab, I){
  if (I.diff) return `${lab} carries four different groups: ${listAnd(I.groups.map(g => g.name))}.`;
  const counts = {}; I.groups.forEach(g => { counts[g.key] = counts[g.key] || {n:0, name:g.name}; counts[g.key].n++; });
  const dup = Object.values(counts).filter(c => c.n > 1).map(c => `${NUMW[c.n]} ${plural(c.name)}`);
  return `${lab} carries ${listAnd(dup)}, so its groups are not all different.`;
}
const FC = {mi:0, sel:null, atoms:{}, stage:'atoms', mn:null, ms:null};
function fcData(){
  const f = FCM[FC.mi], m = M[f.m];
  const cands = Object.entries(f.lab).map(([id, lab]) => ({id, lab, i:ix(m, id), info:atomInfo(m, ix(m, id))})).sort((a, b) => a.lab.localeCompare(b.lab, undefined, {numeric:true}));
  return {f, m, cands, nStereo:cands.filter(c => c.info.tet && c.info.diff).length};
}
function fcStage(){
  const {m, cands} = fcData();
  const tags = cands.map(c => ({idx:c.i, html:c.lab, cls:'cand' + (FC.sel === c.id ? ' sel' : '')}));
  const halos = FC.sel != null && FC.stage === 'atoms' ? [{idx:ix(m, FC.sel), color:0xffd35c}] : cands.filter(c => FC.atoms[c.id] && FC.atoms[c.id].done && c.info.tet && c.info.diff).map(c => ({idx:c.i}));
  const showSym = FC.stage !== 'atoms' && FC.ms != null;
  show({mols:[{m}], view:m.view || [-1.25, 1.25], tags, halos, items:showSym ? symItems(m) : []});
  setName(m);
  setCaption(showSym ? symCaption(m) : FC.stage === 'atoms' ? 'Pick an atom on the right; it glows gold here. Labels C1, C2 … number the chain.' : 'Gold glow: the stereocentres you found.');
  setOps([]);
}
function fcRender(){
  const {f, m, cands, nStereo} = fcData(), card = $('fccard'); if (!card) return;
  const allDone = cands.every(c => FC.atoms[c.id] && FC.atoms[c.id].done);
  let h = `<div class="qmeta"><span>${FC.stage === 'atoms' ? 'Part 1 · each atom' : 'Part 2 · the whole molecule'}</span><span>${m.name}</span></div>`;
  if (FC.stage === 'atoms'){
    h += `<p class="qhint">Check each atom that could be a stereocentre (O atoms in –OH groups carry two identical lone pairs, so they are left out).</p><div class="chips">${cands.map(c => {
      const st = FC.atoms[c.id]; const res = st && st.done ? (c.info.tet && c.info.diff ? '<span class="st y">★ stereocentre</span>' : '<span class="st n">not a stereocentre</span>') : '';
      return `<button type="button" class="chip" data-fcatom="${c.id}" aria-pressed="${FC.sel === c.id}">${c.lab}${res}</button>`; }).join('')}</div>`;
    const c = cands.find(x => x.id === FC.sel);
    if (c){
      const st = FC.atoms[c.id] || (FC.atoms[c.id] = {q1:null, q2:null, done:false});
      h += `<div class="qh">Is ${c.lab} tetrahedral?</div><p class="qhint">Count electron domains: bonded groups plus lone pairs. Four means tetrahedral (sp<sup>3</sup>).</p><div class="answers">${ansBtns([[true,'Yes'],[false,'No']], st.q1, c.info.tet, 'fq1')}</div>`;
      if (st.q1 != null) h += `<div class="fb ${st.q1 === c.info.tet ? 'ok' : 'no'}"><b class="t">${st.q1 === c.info.tet ? '✓ Correct.' : '✗ Not quite.'}</b> ${whyTet(c.lab, c.info)}${c.info.tet ? '' : ' <b>Not a stereocentre.</b>'}</div>`;
      if (st.q1 != null && c.info.tet){
        h += `<div class="qh">Are all four of its groups different?</div><p class="qhint">Compare whole branches, not just the first atom. A lone pair counts as a group.</p><div class="answers">${ansBtns([[true,'Yes'],[false,'No']], st.q2, c.info.diff, 'fq2')}</div>`;
        if (st.q2 != null) h += `<div class="fb ${st.q2 === c.info.diff ? 'ok' : 'no'}"><b class="t">${st.q2 === c.info.diff ? '✓ Correct.' : '✗ Not quite.'}</b> ${whyDiff(c.lab, c.info)} <b>${c.info.diff ? 'A stereocentre.' : 'Not a stereocentre.'}</b></div>`;
      }
    }
    h += `<div class="btnrow">${allDone ? '<button type="button" class="btn primary" data-fc="mol">Now the whole molecule →</button>' : `<span class="muted">${cands.filter(c => FC.atoms[c.id] && FC.atoms[c.id].done).length} of ${cands.length} atoms checked</span>`}${Object.keys(FC.atoms).length ? '<button type="button" class="btn link" data-fc="restart">Start over</button>' : ''}</div>`;
  } else {
    const chiral = isChiral(m);
    h += `<div class="qh">How many stereocentres does ${m.name} have?</div><div class="answers">${ansBtns([[0,'0'],[1,'1'],[2,'2'],[3,'3']], FC.mn, nStereo, 'fmn')}</div>`;
    if (FC.mn != null){
      const found = cands.filter(c => c.info.tet && c.info.diff).map(c => c.lab);
      h += `<div class="fb ${FC.mn === nStereo ? 'ok' : 'no'}"><b class="t">${FC.mn === nStereo ? '✓ Correct.' : '✗ Not quite.'}</b> ${nStereo ? `${listAnd(found)} ${nStereo > 1 ? 'are stereocentres' : 'is the stereocentre'}.` : 'None of its atoms is a stereocentre.'}${nStereo === 1 ? ' With exactly one stereocentre a molecule is always chiral.' : ''}</div>`;
      if (nStereo !== 1){
        const q = nStereo === 0 ? 'Does it have a mirror plane, a centre of inversion or an <i>S</i><sub><i>n</i></sub> axis?' : 'Does it have an internal mirror plane or a centre of inversion (in this or any conformation)?';
        h += `<div class="qh">${q}</div><p class="qhint">Press “Show elements” if you want the model to draw them.</p><div class="answers">${ansBtns([[true,'Yes'],[false,'No']], FC.ms, !chiral, 'fms')}</div>`;
        if (FC.ms != null) h += `<div class="fb ${FC.ms === !chiral ? 'ok' : 'no'}"><b class="t">${FC.ms === !chiral ? '✓ Correct.' : '✗ Not quite.'}</b> ${chiral ? 'No: only proper rotation axes, if any.' : `Yes: ${listAnd(symSummary(m))}.`}</div>`;
      }
      if (nStereo === 1 || FC.ms != null){
        const verdict = chiral ? 'Chiral' : nStereo >= 2 ? '<i>Meso</i>: achiral' : 'Achiral';
        h += `<div class="res"><span class="big">${verdict}</span></div>`;
      }
    }
    h += `<div class="btnrow"><button type="button" class="btn" data-fc="sym" aria-pressed="${FC.ms != null}">${FC.ms != null ? 'Elements shown' : 'Show elements'}</button><button type="button" class="btn" data-fc="back">← Back to the atoms</button><button type="button" class="btn link" data-fc="nextmol">Next molecule →</button></div>`;
  }
  card.innerHTML = h;
  fcChart(cands);
}
function fcChart(cands){
  const root = $('fc'); if (!root) return;
  root.querySelectorAll('.fq').forEach(el => { el.classList.remove('cur', 'done', 'miss'); const b = el.querySelector('.fans'); if (b) b.remove(); });
  root.querySelectorAll('.fl').forEach(el => el.classList.remove('final'));
  const node = id => root.querySelector(`[data-node="${id}"]`), leaf = id => root.querySelector(`[data-leaf="${id}"]`);
  const mark = (id, txt, ok) => { const el = node(id); el.classList.add('done'); if (!ok) el.classList.add('miss'); el.insertAdjacentHTML('beforeend', `<span class="fans">${txt}</span>`); };
  if (FC.stage === 'atoms'){
    const c = cands.find(x => x.id === FC.sel); if (!c) return;
    const st = FC.atoms[c.id] || {};
    if (st.q1 == null){ node('a_tet').classList.add('cur'); return; }
    mark('a_tet', c.info.tet ? 'Yes' : 'No', st.q1 === c.info.tet);
    if (!c.info.tet){ leaf('a_no1').classList.add('final'); return; }
    if (st.q2 == null){ node('a_diff').classList.add('cur'); return; }
    mark('a_diff', c.info.diff ? 'Yes' : 'No', st.q2 === c.info.diff);
    leaf(c.info.diff ? 'a_yes' : 'a_no2').classList.add('final');
  } else {
    const {m, nStereo} = fcData(), chiral = isChiral(m);
    if (FC.mn == null){ node('m_n').classList.add('cur'); return; }
    mark('m_n', nStereo === 0 ? 'None' : nStereo === 1 ? 'One' : nStereo, FC.mn === nStereo);
    if (nStereo === 1){ leaf('m_chi1').classList.add('final'); return; }
    const q = nStereo === 0 ? 'm_sym0' : 'm_sym2';
    if (FC.ms == null){ node(q).classList.add('cur'); return; }
    mark(q, chiral ? 'No' : 'Yes', FC.ms === !chiral);
    leaf(nStereo === 0 ? (chiral ? 'm_chi0' : 'm_ach0') : (chiral ? 'm_chi2' : 'm_meso')).classList.add('final');
  }
}
function fcStart(i){
  Object.assign(FC, {mi:i, sel:null, atoms:{}, stage:'atoms', mn:null, ms:null});
  const {cands} = fcData(); FC.sel = cands[0].id;
  const sel = $('fcsel'); if (sel) sel.value = String(i);
  fcStage(); fcRender();
}
function fcClick(e){
  const b = e.target.closest('button'); if (!b || b.disabled) return;
  const {cands} = fcData(), c = cands.find(x => x.id === FC.sel), st = c && (FC.atoms[c.id] = FC.atoms[c.id] || {q1:null, q2:null, done:false});
  if (b.dataset.fcatom){ FC.sel = b.dataset.fcatom; fcStage(); fcRender(); return; }
  if (b.dataset.fq1 != null){ st.q1 = b.dataset.fq1 === 'true'; if (!c.info.tet) st.done = true; fcRender(); fcStage(); return; }
  if (b.dataset.fq2 != null){ st.q2 = b.dataset.fq2 === 'true'; st.done = true; fcRender(); fcStage(); return; }
  if (b.dataset.fmn != null){ FC.mn = +b.dataset.fmn; fcRender(); return; }
  if (b.dataset.fms != null){ FC.ms = b.dataset.fms === 'true'; fcStage(); fcRender(); return; }
  switch (b.dataset.fc){
    case 'mol': FC.stage = 'mol'; FC.sel = null; fcStage(); fcRender(); break;
    case 'back': FC.stage = 'atoms'; FC.sel = cands[0].id; FC.mn = null; FC.ms = null; fcStage(); fcRender(); break;
    case 'restart': fcStart(FC.mi); break;
    case 'nextmol': fcStart((FC.mi + 1) % FCM.length); break;
    case 'sym': if (FC.ms == null){ const {m} = fcData(); show({mols:[{m}], view:m.view, items:symItems(m), keepView:true}); setCaption(symCaption(m)); } break;
  }
}

/* ---------- step 9: meso ---------- */
const S9 = {k:'meso', pair:false, sym:true, cur:null, angle:0, busy:false};
function tartMols(){ const c = M.tartChiral, ci = mirrorMol(c), rr = rsName(c).join('') === 'RR' ? c : ci; return {RR:rr, SS:rr === c ? ci : c, meso:M.tartMesoEcl}; }
function s9mol(){ return S9.cur || tartMols()[S9.k]; }
function s9draw(){
  S9.sup = false;
  const m = s9mol(), lab = S9.k === 'meso' ? '<i>meso</i>-Tartaric acid (2R,3S)' : `(${S9.k === 'RR' ? '2R,3R' : '2S,3S'})-Tartaric acid`;
  show(S9.pair ? pair(m, {rs:true, sym:S9.sym}) : single(m, {rs:true, sym:S9.sym, keepView:S9.keep}));
  S9.keep = false;
  setName(m, lab);
  const twisted = S9.k === 'meso' && isChiral(m) ? ' This twisted conformer has no mirror plane or centre of inversion, so on its own it is chiral, but rotation about the C2–C3 bond turns it into its mirror-image conformer far faster than the two could ever be separated. The compound <i>meso</i>-tartaric acid is achiral.' : '';
  setCaption(`${S9.sym ? symCaption(m) : ''} <span class="note">C2–C3 dihedral turned ${S9.angle}° from the starting conformation.${twisted}</span>`);
  setOps([{label:'(2R,3R)', pressed:S9.k === 'RR', run:() => { S9.k = 'RR'; S9.cur = null; S9.angle = 0; s9draw(); }},
    {label:'(2S,3S)', pressed:S9.k === 'SS', run:() => { S9.k = 'SS'; S9.cur = null; S9.angle = 0; s9draw(); }},
    {label:'<i>meso</i>', pressed:S9.k === 'meso', run:() => { S9.k = 'meso'; S9.cur = null; S9.angle = 0; s9draw(); }}, '|',
    {label:'Turn C2–C3 by 60°', disabled:S9.pair, run:s9turn},
    {label:'Symmetry elements', pressed:S9.sym, run:() => { S9.sym = !S9.sym; S9.keep = true; s9draw(); }},
    {label:'Mirror image', pressed:S9.pair, run:() => { S9.pair = !S9.pair; s9draw(); }},
    ...superOps(S9, s9draw)]);
}
function s9turn(){
  if (!R3 || S9.busy) return;
  const m = s9mol(), a = m.atoms[ix(m, 'ca')].p, b = m.atoms[ix(m, 'cb')].p, axis = unit(sub(a, b)), low = m.halves[1];
  S9.busy = true; R3.setItems([]);
  const at = t => { const R = rotM(axis, 60*DEG*t); return m.atoms.map((x, k) => ({el:x.el, p:low.includes(k) ? add(b, ap(R, sub(x.p, b))) : x.p})); };
  R3.animate(1100, t => R3.updateMol(0, withAtoms(m, at(t))), () => {
    S9.cur = withAtoms(m, at(1)); S9.cur.halves = m.halves; S9.angle = (S9.angle + 60) % 360; S9.busy = false; S9.keep = true; s9draw();
  });
}

/* ---------- step 10: optical rotation ---------- */
const SAMPLES = {
  water:{name:'Water', sp:0, tint:0x9fd4ff, note:'achiral'},
  propanol:{name:'Propan-2-ol', sp:0, tint:0xc9e7ff, note:'achiral'},
  butanol:{name:'Butan-2-ol', sp:13.5, tint:0xffe7a8, note:'chiral: [α] = +13.5° for (S), −13.5° for (R)'},
  sucrose:{name:'Sucrose (table sugar) in water', sp:66.5, tint:0xfff2d0, note:'chiral: [α] = +66.5°'}
};
const P = {s:'butanol', pctS:100, c:.8, l:1, beta:0, found:false, show:false};
let POL = null;
function polAlpha(){ const S = SAMPLES[P.s]; let sp = S.sp; if (P.s === 'butanol') sp = S.sp*(2*P.pctS/100 - 1); return sp*P.l*P.c; }
const fmt = (x, d=1) => (x < 0 ? '−' : x > 0 ? '+' : '') + Math.abs(x).toFixed(d);
function polarimeter(T, world, api){
  const g = new T.Group(); world.add(g);
  const X0 = -7, XP = -4.3, XS0 = -2.6, XS1 = 2.6, XA = 4.3, XD = 6.4, NS = 190;
  const V3 = api.V3;
  const axisLine = new T.Line(new T.BufferGeometry().setFromPoints([V3([X0,0,0]), V3([XD,0,0])]), new T.LineDashedMaterial({color:0x4b6380, dashSize:.2, gapSize:.12}));
  axisLine.computeLineDistances(); g.add(axisLine);
  const src = new T.Mesh(new T.SphereGeometry(.38, 24, 16), new T.MeshBasicMaterial({color:0xfff2b0})); src.position.set(X0, 0, 0); g.add(src);
  function filter(x){
    const f = new T.Group(); f.position.x = x;
    const disc = new T.Mesh(new T.CircleGeometry(1.3, 48), new T.MeshBasicMaterial({color:0x7aa2ff, transparent:true, opacity:.12, side:T.DoubleSide, depthWrite:false})); disc.rotation.y = Math.PI/2; f.add(disc);
    const rim = []; for (let k=0;k<64;k++){ const t = k/64*2*Math.PI; rim.push(V3([0, 1.3*Math.cos(t), 1.3*Math.sin(t)])); }
    f.add(new T.LineLoop(new T.BufferGeometry().setFromPoints(rim), new T.LineBasicMaterial({color:0x7aa2ff, transparent:true, opacity:.7})));
    const bar = new T.Group(); bar.add(new T.Mesh(new T.BoxGeometry(.05, .1, 2.4), new T.MeshBasicMaterial({color:0x7aa2ff}))); f.add(bar);
    g.add(f); return bar;
  }
  const polBar = filter(XP), anaBar = filter(XA);
  anaBar.children[0].material.color.set(0xffd35c);
  const tube = new T.Mesh(new T.CylinderGeometry(.95, .95, XS1 - XS0, 40, 1, true), new T.MeshStandardMaterial({color:0xb8d4ee, transparent:true, opacity:.16, side:T.DoubleSide, depthWrite:false}));
  tube.rotation.z = Math.PI/2; tube.position.x = (XS0 + XS1)/2; g.add(tube);
  const liquid = new T.Mesh(new T.CylinderGeometry(.82, .82, XS1 - XS0 - .1, 40), new T.MeshBasicMaterial({color:0x9fd4ff, transparent:true, opacity:.13, depthWrite:false}));
  liquid.rotation.z = Math.PI/2; liquid.position.x = (XS0 + XS1)/2; g.add(liquid);
  const det = new T.Mesh(new T.SphereGeometry(.42, 24, 16), new T.MeshBasicMaterial({color:0x222222})); det.position.set(XD, 0, 0); g.add(det);
  const segPos = new Float32Array(NS*6), segGeo = new T.BufferGeometry(); segGeo.setAttribute('position', new T.BufferAttribute(segPos, 3));
  g.add(new T.LineSegments(segGeo, new T.LineBasicMaterial({color:0xffd35c, transparent:true, opacity:.8})));
  const tipPos = new Float32Array(NS*3), tipGeo = new T.BufferGeometry(); tipGeo.setAttribute('position', new T.BufferAttribute(tipPos, 3));
  g.add(new T.Line(tipGeo, new T.LineBasicMaterial({color:0xfff3c4})));
  api.addLabel('light source', [X0, 0, -1.05]); api.addLabel('polarizer', [XP, 0, 1.75]); api.addLabel('sample tube', [0, 0, 1.45]);
  api.addLabel('analyzer', [XA, 0, 1.75]); api.addLabel('observer', [XD, 0, -1.05]);
  const rnd = Array.from({length:NS}, (_, i) => (Math.sin(i*12.9898)*43758.5453 % 1 + 1) % 1);
  const st = {alpha:0, beta:0};
  const E = th => [0, Math.sin(th*DEG), Math.cos(th*DEG)];
  function tick(now){
    const ph = C.reduced ? 0 : now*.0045, k = 2*Math.PI/1.25;
    for (let i=0;i<NS;i++){
      const x = X0 + .45 + (XD - .45 - X0 - .45)*i/(NS - 1);
      let th, A = .95*Math.cos(k*x - ph);
      if (x < XP) th = rnd[i]*180 + (C.reduced ? 0 : now*.02*(rnd[i] - .5));
      else if (x < XS0) th = 0;
      else if (x < XS1) th = st.alpha*(x - XS0)/(XS1 - XS0);
      else if (x < XA) th = st.alpha;
      else { th = st.beta; A *= Math.cos((st.beta - st.alpha)*DEG); }
      const e = E(th);
      segPos.set([x, 0, 0, x, e[1]*A, e[2]*A], i*6);
      tipPos.set([x, x < XP ? 0 : e[1]*A, x < XP ? 0 : e[2]*A], i*3);
    }
    segGeo.attributes.position.needsUpdate = true; tipGeo.attributes.position.needsUpdate = true;
  }
  function update(alpha, beta, tint){
    st.alpha = alpha; st.beta = beta;
    polBar.rotation.x = 0; anaBar.rotation.x = -beta*DEG;
    liquid.material.color.set(tint);
    const b = Math.cos((beta - alpha)*DEG)**2;
    det.material.color.setRGB(.13 + .87*b, .13 + .82*b, .13 + .6*b);
    tick(performance.now());
  }
  return {ext:7.4, view:[-1.95, 1.22], animated:true, tick, update, dispose(){}};
}
function polUpdate(){
  const a = polAlpha(), S = SAMPLES[P.s], b = Math.cos((P.beta - a)*DEG)**2;
  if (POL && POL.update){ POL.update(a, P.beta, S.tint); R3.req(); }
  const set = (id, v) => { const el = $(id); if (el) el.textContent = v; };
  set('o-c', P.c.toFixed(2) + ' g/mL'); set('o-l', P.l.toFixed(1) + ' dm'); set('o-b', fmt(P.beta) + '°'); set('o-s', P.pctS + '% (S)');
  ['row-pct', 'pct-grp'].forEach(id => { const el = $(id); if (el) el.hidden = P.s !== 'butanol'; });
  const m = $('meter'); if (m) m.style.width = (b*100).toFixed(0) + '%';
  set('o-bright', (b*100).toFixed(0) + '%');
  const svg = $('pview');
  if (svg){
    const line = (ang, r) => { const t = ang*DEG; return `x1="${(75 - r*Math.sin(t)).toFixed(1)}" y1="${(75 + r*Math.cos(t)).toFixed(1)}" x2="${(75 + r*Math.sin(t)).toFixed(1)}" y2="${(75 - r*Math.cos(t)).toFixed(1)}"`; };
    svg.innerHTML = `<circle cx="75" cy="75" r="66" fill="#0c141d"/><circle cx="75" cy="75" r="60" fill="#fff3c4" opacity="${(b*.9).toFixed(2)}"/>
      <line ${line(0, 64)} stroke="#7aa2ff" stroke-width="2" stroke-dasharray="5 4"/>
      ${P.show || P.found ? `<line ${line(a, 64)} stroke="#ff8a7f" stroke-width="3"/>` : ''}
      <line ${line(P.beta, 64)} stroke="#ffd35c" stroke-width="4" stroke-linecap="round"/>
      <circle cx="75" cy="75" r="66" fill="none" stroke="#26384c" stroke-width="2"/>`;
  }
  const res = $('pres');
  if (res) res.innerHTML = P.show || P.found ? `Observed rotation <b>α = ${fmt(a, 2)}°</b>${a ? ` (${a > 0 ? 'dextrorotatory, clockwise' : 'levorotatory, anticlockwise'})` : ' (no rotation)'}. Specific rotation of the sample: [α] = α / (<i>l</i> · <i>c</i>) = ${fmt(a/(P.l*P.c), 1)}°.` : '';
  setCaption(`<b>${S.name}</b> (${S.note}). Analyzer at ${fmt(P.beta)}°, light reaching the observer: <b>${(b*100).toFixed(0)}%</b>. <span class="note">Blue bar: polarizer axis. Gold bar: analyzer axis.</span>`);
}
function polEnter(){
  if (R3) POL = R3.setCustom(polarimeter);
  setName({name:'A polarimeter', formula:'plane-polarized light through a chiral sample'});
  polSample(P.s);
}
function polSample(k){
  P.s = k; P.found = false; P.show = false;
  setOps(Object.entries(SAMPLES).map(([key, S]) => ({label:S.name.replace(' (table sugar) in water', ''), pressed:P.s === key, run:() => polSample(key)})));
  document.querySelectorAll('[name=psample]').forEach(r => { r.checked = r.value === P.s; });
  const fb = $('pfb'); if (fb){ fb.className = 'fb'; fb.innerHTML = ''; }
  const sb = document.querySelector('[data-pol="show"]'); if (sb) sb.setAttribute('aria-pressed', 'false');
  polUpdate();
}
function polInput(e){
  const t = e.target;
  if (t.name === 'psample'){ polSample(t.value); return; }
  const k = {'r-c':'c', 'r-l':'l', 'r-b':'beta', 'r-s':'pctS'}[t.id]; if (!k) return;
  P[k] = +t.value; if (k !== 'beta'){ P.found = false; }
  polUpdate();
}
function polClick(e){
  const b = e.target.closest('button'); if (!b) return;
  if (b.dataset.pol === 'check'){
    const a = polAlpha(); let d = ((P.beta - a) % 180 + 180) % 180; d = Math.min(d, 180 - d);
    const fb = $('pfb');
    if (d <= 1.5){ P.found = true; fb.className = 'fb ok'; fb.innerHTML = `<b class="t">✓ Found it.</b> The light is brightest with the analyzer at ${fmt(P.beta)}°, so α ≈ ${fmt(a, 1)}°.${Math.abs(P.beta - a) > 90 ? ' (Your reading differs by 180°: the same position of the analyzer bar. Changing <i>c</i> or <i>l</i> tells you which is right.)' : ''}`; }
    else { fb.className = 'fb no'; fb.innerHTML = `<b class="t">Not yet.</b> Only ${(Math.cos((P.beta - a)*DEG)**2*100).toFixed(0)}% of the light gets through. Turn the analyzer until the detector is brightest.`; }
    polUpdate();
  } else if (b.dataset.pol === 'show'){ P.show = !P.show; polUpdate(); b.setAttribute('aria-pressed', String(P.show)); }
}

/* ---------- part C helpers ---------- */
const prioTags = (m, k=0) => m.centers[0].prio.map((id, n) => ({mol:k, idx:ix(m, id), html:String(n + 1), cls:'prio'}));
// the enantiomer with the requested label at its first stereocentre
const enantiomer = (m, lab) => rsName(m)[0] === lab ? m : mirrorMol(m);
// view straight down the bond from the lowest-priority group to the stereocentre, so that group points away
function lookLowestBack(m){ const c = m.centers[0], C2 = m.atoms[ix(m, c.c)].p, P4 = m.atoms[ix(m, c.prio[3])].p; R3 && R3.lookFrom(sub(C2, P4)); }
// turn a molecule so that it is in Fischer orientation: stereocentre at the origin, top and bottom groups going back,
// the two side groups coming towards a viewer on the −y axis
function fischerOf(m, top, bot){
  const c = m.atoms[ix(m, m.centers[0].c)].p, t = unit(sub(m.atoms[ix(m, top)].p, c)), b = unit(sub(m.atoms[ix(m, bot)].p, c));
  const back = unit(add(t, b)); let up = sub(t, b); up = unit(sub(up, mul(back, dot(up, back)))); const right = cross(back, up);
  return withAtoms(m, m.atoms.map(a => { const d = sub(a.p, c); return Object.assign({}, a, {p:[dot(d, right), dot(d, back), dot(d, up)]}); }));
}
// keto ⇌ enol. t = 0: the keto form; 0.5: the enol (the C–H carbon is flat and the H sits on O); 1: the keto form again with
// the H on the opposite face, which is the mirror image at that carbon. The groups swing as in pyramidal inversion.
function tautomer(m, sp, t){
  const ci = ix(m, sp.c), hi = ix(m, sp.h), coi = ix(m, sp.co), oi = ix(m, sp.o), c = m.atoms[ci].p, hd = len(sub(m.atoms[hi].p, c)), n = unit(sub(m.atoms[hi].p, c));
  const swing = tt => {
    const atoms = m.atoms.map(a => Object.assign({}, a, {p:a.p.slice()}));
    neighbours(m, ci).forEach(({j}) => {
      if (j === hi) return;
      const d = unit(sub(m.atoms[j].p, c)), d2 = sub(d, mul(n, 2*dot(d, n))), th = Math.acos(Math.max(-1, Math.min(1, dot(d, d2))));
      if (th < 1e-6) return;
      const R = rotM(cross(d, d2), th*tt);
      subtree(m, j, ci).forEach(k => { atoms[k].p = add(c, ap(R, sub(m.atoms[k].p, c))); });
    });
    return atoms;
  };
  // in the enol the C=O group lies in the plane of the flat carbon: find the twist about the C–C(O) bond that puts O there
  const mid = swing(.5), ax = unit(sub(mid[coi].p, c)), w0 = sub(mid[oi].p, mid[coi].p);
  let phi = 0, best = 1e9;
  for (let k=-180; k<180; k++){ const f = Math.abs(dot(ap(rotM(ax, k*DEG), w0), n)); if (f < best - 1e-9 || (Math.abs(f - best) < 1e-6 && Math.abs(k) < Math.abs(phi))){ best = f; phi = k; } }
  const atoms = swing(t), tw = phi*DEG*Math.sin(Math.PI*t), axT = unit(sub(atoms[coi].p, c)), Rt = rotM(axT, tw), co = atoms[coi].p;
  subtree(m, coi, ci).forEach(k => { atoms[k].p = add(co, ap(Rt, sub(atoms[k].p, co))); });
  // the moving H: from C to O (enol O–H, pointing away from the C=C) and back to C on the face chosen by t
  const Om = add(mid[coi].p, ap(rotM(ax, phi*DEG), w0)), u = unit(sub(mid[coi].p, Om)), v0 = sub(c, mid[coi].p), v = unit(sub(v0, mul(u, dot(v0, u))));
  const hEnol = add(Om, mul(add(mul(u, Math.cos(110*DEG)), mul(v, -Math.sin(110*DEG))), .97));
  const hStart = m.atoms[hi].p, hEnd = add(c, mul(n, -hd)), lerp = (a, b, f) => add(a, mul(sub(b, a), f));
  atoms[hi].p = t <= .5 ? lerp(hStart, hEnol, t/.5) : lerp(hEnol, hEnd, (t - .5)/.5);
  const enol = t > .3 && t < .7, bonds = [];
  m.bonds.forEach(([i, j, o]) => {
    const has = (a, b) => (i === a && j === b) || (i === b && j === a);
    if (has(ci, hi)){ if (t < .2 || t > .8) bonds.push([i, j, o]); return; }
    if (has(ci, coi)) bonds.push([i, j, enol ? 2 : 1]);
    else if (has(coi, oi)) bonds.push([i, j, enol ? 1 : 2]);
    else bonds.push([i, j, o]);
  });
  if (t > .35 && t < .65) bonds.push([oi, hi, 1]);
  return Object.assign(withAtoms(m, atoms), {bonds});
}
// a keto/enol controller shared by steps 14 and 15
function tautCtl(st, redraw){
  const m = st.cur, sp = m.taut;
  return {
    toEnol(){
      if (!R3 || st.busy || st.at !== 'keto') return; st.busy = true; R3.setItems([]);
      R3.animate(1800, t => R3.updateMol(0, tautomer(m, sp, .5*t)), () => { st.at = 'enol'; st.busy = false; redraw(); });
    },
    toKeto(face){        // face: +1 puts the H back on the other face, −1 on the face it came from
      if (!R3 || st.busy || st.at !== 'enol') return; st.busy = true;
      R3.animate(1800, t => R3.updateMol(0, tautomer(m, sp, .5 + .5*face*t)), () => {
        st.cur = Object.assign(tautomer(m, sp, face > 0 ? 1 : 0), {bonds:m.bonds}); st.at = 'keto'; st.busy = false; st.last = face; redraw();
      });
    }
  };
}
// the molecule as the stage shows it: the keto form, or the enol (flat, no stereocentre)
function tautShown(st){ return st.at === 'enol' ? Object.assign(tautomer(st.cur, st.cur.taut, .5), {centers:[]}) : st.cur; }
function tautScene(st, extra={}){
  const m = tautShown(st), hi = ix(m, m.taut.h);
  const sc = single(m, Object.assign({rs:true, halos:false}, extra));
  sc.halos = [...(st.at === 'keto' ? halosFor(m, 0) : []), {mol:0, idx:hi, color:0x7fb8ff, scale:2.1}];
  return sc;
}

/* ---------- step 11: R and S in full ---------- */
const C1 = {k:'chfclbr', lab:'R', prio:true};
const C1LIST = [['chfclbr','CHFClBr'], ['butanol','Butan-2-ol'], ['glyceraldehyde','Glyceraldehyde'], ['alanine','Alanine'], ['cysteine','Cysteine']];
const C1NOTE = {
  chfclbr:'<b>Rule 1, atomic number.</b> All four atoms on C are different: Br (35) &gt; Cl (17) &gt; F (9) &gt; H (1).',
  butanol:'<b>Rule 2, first point of difference.</b> CH<sub>2</sub>CH<sub>3</sub> and CH<sub>3</sub> both start with C. Their next atoms are (C, H, H) and (H, H, H): the first C wins, so ethyl ranks above methyl.',
  glyceraldehyde:'<b>Rule 3, multiple bonds.</b> CHO and CH<sub>2</sub>OH both start with C. C=O counts as two O, so CHO carries (O, O, H) and beats CH<sub>2</sub>OH with (O, H, H).',
  alanine:'NH<sub>2</sub> (N, 7) is 1. COOH carries (O, O, O) and CH<sub>3</sub> carries (H, H, H), so COOH is 2 and CH<sub>3</sub> is 3.',
  cysteine:'<b>One heavy atom beats several lighter ones.</b> CH<sub>2</sub>SH carries (S, H, H) and COOH carries (O, O, O). Compare the highest atoms first: S (16) beats O (8), so CH<sub>2</sub>SH outranks COOH.'
};
function c1draw(){
  const m = enantiomer(M[C1.k], C1.lab);
  show(single(m, {rs:true, tags:C1.prio ? prioTags(m) : []}));
  setName(m, `(${C1.lab})-${plain(m.name)}`);
  setCaption(C1NOTE[C1.k]);
  setOps([...C1LIST.map(([k, lab]) => ({label:lab, pressed:C1.k === k, run:() => { C1.k = k; c1draw(); }})), '|',
    {label:'R form', pressed:C1.lab === 'R', run:() => { C1.lab = 'R'; c1draw(); }},
    {label:'S form', pressed:C1.lab === 'S', run:() => { C1.lab = 'S'; c1draw(); }},
    {label:'Priorities 1–4', pressed:C1.prio, run:() => { C1.prio = !C1.prio; c1draw(); }},
    {label:'View with 4 at the back', run:() => { lookLowestBack(m); setCaption(`Group 4 now points straight away from you. Follow 1 → 2 → 3: <b>${C1.lab === 'R' ? 'clockwise, so R' : 'anticlockwise, so S'}</b>.`); }}]);
}

/* ---------- step 12: D and L ---------- */
const C2 = {k:'glyD', rs:false};
const C2LIST = {
  glyD:{m:'glyceraldehyde', top:'c1', bot:'c3', het:'o', want:'D', title:'D-Glyceraldehyde'},
  glyL:{m:'glyceraldehyde', top:'c1', bot:'c3', het:'o', want:'L', title:'L-Glyceraldehyde'},
  alaL:{m:'alanine', top:'c1', bot:'c3', het:'n', want:'L', title:'L-Alanine'},
  cysL:{m:'cysteine', top:'c1', bot:'c3', het:'n', want:'L', title:'L-Cysteine'}
};
const dlTxt = s => s.replace(/^([DL])-/, (x, l) => `<span class="sc">${l.toLowerCase()}</span>-`);
const dlOf = (mF, het) => mF.atoms[ix(mF, het)].p[0] > 0 ? 'D' : 'L';
function dlForm(d){ const base = M[d.m]; let f = fischerOf(base, d.top, d.bot); if (dlOf(f, d.het) !== d.want) f = fischerOf(mirrorMol(base), d.top, d.bot); return f; }
function c2draw(){
  const d = C2LIST[C2.k], m = dlForm(d), rs = rsName(m)[0];
  show(Object.assign(single(m, {rs:C2.rs, view:[-Math.PI/2 + .6, 1.25]}), {ext:2.4}));
  setName(m, dlTxt(d.title));
  const het = d.het === 'o' ? 'OH' : 'NH<sub>2</sub>';
  setCaption(`Top: ${d.m === 'glyceraldehyde' ? 'CHO' : 'COOH'}; bottom: ${d.m === 'glyceraldehyde' ? 'CH<sub>2</sub>OH' : d.m === 'alanine' ? 'CH<sub>3</sub>' : 'CH<sub>2</sub>SH'}. ${het} is on the <b>${d.want === 'D' ? 'right: D' : 'left: L'}</b>. ${C2.rs ? `By CIP this is <b>(${rs})</b>.` : '<span class="note">Press <b>Fischer view</b>, then <b>Show R/S</b>.</span>'}`);
  setOps([...Object.entries(C2LIST).map(([k, v]) => ({label:dlTxt(v.title), pressed:C2.k === k, run:() => { C2.k = k; c2draw(); }})), '|',
    {label:'Fischer view', run:() => { R3 && R3.lookFrom([0,-1,0]); setCaption(`Fischer view: the vertical bonds go back into the screen and the horizontal bonds come towards you. ${het} is on the <b>${d.want === 'D' ? 'right, so D' : 'left, so L'}</b>.`); }},
    {label:'Show R/S', pressed:C2.rs, run:() => { C2.rs = !C2.rs; c2draw(); }}]);
}

/* ---------- step 13: one enantiomer works, the other does not ---------- */
const C3 = {k:'ibuprofen', pair:true, sym:false};
const C3LIST = {
  ibuprofen:{act:'S', left:'(S): pain relief', right:'(R): ~100× weaker', note:'(S)-Ibuprofen fits the COX enzymes that make prostaglandins; (R) barely does. The racemate is still sold because the body slowly converts much of the (R) form into (S).'},
  albuterol:{act:'R', left:'(R): opens airways', right:'(S): ~100× weaker', note:'(R)-Salbutamol (levalbuterol) binds the β<sub>2</sub> receptor in the airways and relieves asthma; the (S) form binds about 100 times less strongly. Here R is the active one.'},
  ldopa:{act:'S', left:'L-(S): Parkinson’s drug', right:'D-(R): no benefit', note:'L-DOPA, (S), is carried into the brain and turned into dopamine. D-DOPA is not, and the racemate gave more side effects. Pure L-DOPA was the first drug made industrially by asymmetric catalysis (Knowles, Nobel Prize 2001).'},
  penicillamine:{act:'S', left:'D-(S): the drug', right:'L-(R): toxic', note:'D-Penicillamine, (S), binds copper and is used for Wilson’s disease. L-Penicillamine, (R), is toxic because it interferes with vitamin B<sub>6</sub>.'},
  carvone:{act:'R', left:'(R): spearmint', right:'(S): caraway', note:'Our smell receptors are chiral too: (R)-carvone smells of spearmint and (S)-carvone of caraway (rye bread). The two balls are the two halves of the six-membered ring.'}
};
function c3draw(){
  C3.sup = false;
  const d = C3LIST[C3.k], a = enantiomer(M[C3.k], d.act), b = mirrorMol(a);
  show(C3.pair ? pair(a, {img:b, rs:true, sym:C3.sym, left:d.left, right:d.right}) : single(a, {rs:true, sym:C3.sym}));
  setName(a);
  setCaption(C3.sym ? symCaption(a) : d.note + (M[C3.k].atoms.some(x => x.el === 'G') ? ' <span class="note">Purple balls stand for larger parts of the molecule, such as a ring.</span>' : ''));
  setOps([...Object.keys(C3LIST).map(k => ({label:plain(M[k].name).replace(/ \(.*\)$/, ''), pressed:C3.k === k, run:() => { C3.k = k; c3draw(); }})), '|',
    {label:'Mirror image', pressed:C3.pair, run:() => { C3.pair = !C3.pair; c3draw(); }},
    ...superOps(C3, c3draw),
    {label:'Symmetry elements', pressed:C3.sym, run:() => { C3.sym = !C3.sym; c3draw(); }}]);
}

/* ---------- step 14: tautomerism ---------- */
const C4 = {k:'acetone', cur:null, at:'keto', busy:false, last:0};
function c4set(k){ C4.k = k; C4.cur = k === 'acetone' ? M.acetone : enantiomer(M.methylbutanal, 'R'); C4.at = 'keto'; C4.last = 0; }
function c4draw(){
  if (!C4.cur) c4set(C4.k);
  const ctl = tautCtl(C4, c4draw), m = tautShown(C4), ac = C4.k === 'acetone';
  show(tautScene(C4)); setName(m, ac ? (C4.at === 'enol' ? 'Prop-1-en-2-ol (the enol of acetone)' : 'Acetone (keto form)') : C4.at === 'enol' ? '2-Methylbut-1-en-1-ol (the enol)' : `(${rsName(m)[0]})-2-Methylbutanal`);
  let cap;
  if (ac) cap = C4.at === 'keto' ? 'The <b>keto</b> form: C=O, with a C–H next to it (blue). Press <b>Keto → enol</b>.' : 'The <b>enol</b>: the blue H has moved to O, the C=O has become C–O–H, and the C–C has become C=C. Only about one acetone molecule in 10<sup>8</sup> is in this form at any moment.';
  else cap = C4.at === 'enol' ? 'In the <b>enol</b> the old stereocentre is flat (sp<sup>2</sup>) and has no configuration. When the H comes back it can add to either face: press <b>Enol → keto</b> a few times.'
    : C4.last ? `The H came back on the <b>${C4.last > 0 ? 'opposite' : 'same'}</b> face: now <b>(${rsName(m)[0]})</b>. Each return is a 50:50 choice, so the sample ends up racemic.` : 'The stereocentre (gold) carries the blue H next to C=O. Press <b>Keto → enol</b>.';
  setCaption(cap);
  setOps([{label:'Acetone', pressed:ac, run:() => { c4set('acetone'); c4draw(); }},
    {label:'2-Methylbutanal', pressed:!ac, run:() => { c4set('methylbutanal'); c4draw(); }}, '|',
    {label:'Keto → enol', disabled:C4.at !== 'keto', run:ctl.toEnol},
    {label:'Enol → keto', disabled:C4.at !== 'enol', run:() => ctl.toKeto(ac ? -1 : (Math.random() < .5 ? 1 : -1))}]);
}

/* ---------- step 15: thalidomide ---------- */
const C5 = {lab:'R', cur:null, at:'keto', busy:false, last:0, pair:false, sup:false};
function c5set(lab){ C5.lab = lab; C5.cur = enantiomer(M.thalidomide, lab); C5.at = 'keto'; C5.last = 0; }
function c5draw(){
  C5.sup = false;
  if (!C5.cur) c5set(C5.lab);
  const ctl = tautCtl(C5, c5draw), m = tautShown(C5), lab = C5.at === 'keto' ? rsName(m)[0] : null;
  if (C5.pair && C5.at === 'keto') show(pair(m, {rs:true, halos:false, left:`(${lab})`, right:`(${lab === 'R' ? 'S' : 'R'})`}));
  else show(tautScene(C5));
  setName(m, lab ? `(${lab})-Thalidomide` : 'Thalidomide, enol form');
  const what = l => l === 'R' ? 'the sedative' : 'linked to birth defects';
  setCaption(C5.at === 'enol' ? 'The <b>enol</b>: the H on the stereocentre (blue) has moved onto the ring C=O, so that carbon is flat. Press <b>Enol → keto</b>: the H returns to either face at random.'
    : C5.last ? `The H returned on the ${C5.last > 0 ? 'opposite' : 'same'} face: this is now <b>(${lab})-thalidomide</b>, ${what(lab)}. In the body this happens within hours, so a dose of pure (R) soon contains (S).`
    : `<b>(${lab})-Thalidomide</b>, ${what(lab)}. The stereocentre (gold) carries an acidic H (blue) next to a C=O, so it can tautomerize. <span class="note">Purple balls: the phthalimide ring and the rest of the glutarimide ring.</span>`);
  setOps([{label:'(R)-Thalidomide', pressed:C5.at === 'keto' && lab === 'R' && !C5.last, run:() => { c5set('R'); c5draw(); }},
    {label:'(S)-Thalidomide', pressed:C5.at === 'keto' && lab === 'S' && !C5.last, run:() => { c5set('S'); c5draw(); }}, '|',
    {label:'Keto → enol', disabled:C5.at !== 'keto' || C5.pair, run:ctl.toEnol},
    {label:'Enol → keto', disabled:C5.at !== 'enol', run:() => ctl.toKeto(Math.random() < .5 ? 1 : -1)}, '|',
    {label:'Mirror image', pressed:C5.pair, disabled:C5.at !== 'keto', run:() => { C5.pair = !C5.pair; c5draw(); }},
    ...(C5.at === 'keto' ? superOps(C5, c5draw) : [])]);
}
// a Fischer projection: a cross with the stereocentre at the crossing
function fischerSVG(top, bot, left, right, cap, hl){
  const t = (x, y, s, a) => `<text x="${x}" y="${y}" text-anchor="${a || 'middle'}"${hl === s ? ' class="hl"' : ''}>${s}</text>`;
  return `<figure><svg viewBox="0 0 160 150" role="img" aria-label="Fischer projection of ${plain(cap)}"><line class="ln" x1="80" y1="30" x2="80" y2="120"/><line class="ln" x1="34" y1="75" x2="126" y2="75"/>
    ${t(80, 22, top)}${t(80, 140, bot)}${t(28, 80, left, 'end')}${t(132, 80, right, 'start')}</svg><figcaption>${cap}</figcaption></figure>`;
}

/* ---------- steps 16–18: complexes ---------- */
function complexStep(st, list, notes){
  return function draw(){
    st.sup = false;
    const base = M[st.k], m = st.img ? mirrorMol(base) : base;
    const title = st.k === 'coen3' && st.img ? 'Λ-[Co(en)<sub>3</sub>]<sup>3+</sup>' : null;
    show(st.pair ? pair(m, {sym:st.sym, halos:false, left:st.k === 'coen3' ? (st.img ? 'Λ' : 'Δ') : 'molecule', right:st.k === 'coen3' ? (st.img ? 'Δ' : 'Λ') : 'mirror image'}) : single(m, {sym:st.sym, halos:false}));
    setName(m, title);
    setCaption(st.sym ? symCaption(m) : notes[st.k] || '');
    const ops = list.map(([k, lab, img]) => ({label:lab, pressed:st.k === k && !!st.img === !!img, run:() => { st.k = k; st.img = !!img; draw(); }}));
    ops.push('|', {label:'Mirror image', pressed:st.pair, run:() => { st.pair = !st.pair; draw(); }},
      ...superOps(st, draw),
      {label:'Symmetry elements', pressed:st.sym, run:() => { st.sym = !st.sym; draw(); }});
    if (base.c3 && !st.pair) ops.push({label:'Look down the <i>C</i><sub>3</sub> axis', run:() => { const ax = st.img ? ap(reflM([1,0,0]), base.c3) : base.c3; R3 && R3.lookFrom(ax); setCaption(`Looking down the <i>C</i><sub>3</sub> axis. Follow any chelate from the front face to the back face: it turns <b>${st.img ? 'anticlockwise: a left-handed propeller, Λ' : 'clockwise: a right-handed propeller, Δ'}</b>.`); }});
    setOps(ops);
  };
}
const S11 = {k:'tetMabcd', pair:true, sym:false, img:false};
const s11draw = complexStep(S11, [['tetMabcd','M<i>abcd</i>'], ['tetMa2bc','M<i>a</i><sub>2</sub><i>bc</i>'], ['tetBis','M(<i>ab</i>)<sub>2</sub> chelate']], {
  tetMabcd:'Four different ligands round a tetrahedral metal: exactly like CHFClBr.',
  tetMa2bc:'Two identical ligands: a mirror plane passes through M, <i>b</i> and <i>c</i>.',
  tetBis:'Each grey arc is a chelate joining an <i>a</i> donor to a <i>b</i> donor. The two rings sit at 90°, like the ends of an allene.'});
const S12 = {k:'cisplatin', pair:false, sym:true, img:false};
const s12draw = complexStep(S12, [['cisplatin','<i>cis</i>-[PtCl<sub>2</sub>(NH<sub>3</sub>)<sub>2</sub>]'], ['transplatin','<i>trans</i>-[PtCl<sub>2</sub>(NH<sub>3</sub>)<sub>2</sub>]'], ['sqMabcd','M<i>abcd</i>']], {
  cisplatin:'Cisplatin, an anticancer drug.', transplatin:'Transplatin, its geometric isomer (biologically inactive).', sqMabcd:'Four different ligands, but all in one plane.'});
const S13 = {k:'coen3', pair:false, sym:false, img:false};
const s13draw = complexStep(S13, [['coen3','Δ-[Co(en)<sub>3</sub>]<sup>3+</sup>'], ['coen3','Λ-[Co(en)<sub>3</sub>]<sup>3+</sup>', true], ['cisCoen2','<i>cis</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup>'], ['transCoen2','<i>trans</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup>'], ['octAllCis','all-<i>cis</i> M<i>a</i><sub>2</sub><i>b</i><sub>2</sub><i>c</i><sub>2</sub>'], ['octTransA','<i>trans</i>-<i>a</i> M<i>a</i><sub>2</sub><i>b</i><sub>2</sub><i>c</i><sub>2</sub>']], {
  coen3:'Three ethylenediamine (en, H<sub>2</sub>NCH<sub>2</sub>CH<sub>2</sub>NH<sub>2</sub>) rings round Co<sup>3+</sup>. H atoms are hidden for clarity. Try <b>Look down the C<sub>3</sub> axis</b>.',
  cisCoen2:'The two Cl ligands are cis (90° apart). H atoms are hidden for clarity.', transCoen2:'The two Cl ligands are trans (180° apart). H atoms are hidden for clarity.',
  octAllCis:'Each identical pair of ligands is cis.', octTransA:'The two <i>a</i> ligands are trans; <i>b</i> and <i>c</i> pairs are cis.'});

/* ---------- step 19: summary ---------- */
const S14 = {k:'coen3'};
function s14draw(){ const m = M.coen3; show(pair(m, {halos:false, left:'Δ', right:'Λ'})); setName({name:'Δ- and Λ-[Co(en)<sub>3</sub>]<sup>3+</sup>', formula:'a chiral complex with no carbon stereocentre', atoms:m.atoms}); setCaption('Mirror images that no rotation can superimpose: the definition of chirality, whatever the element.'); setOps([]); }

/* ---------- lesson text ---------- */
const PG = `<a href="${POINT_GROUPS}">point-group flowchart</a>`;
const STEPS = [
 {part:'A · Concepts', short:'Chirality', eyebrow:'Step 1 · Definition', title:'What is chirality?', enter:s1draw, html:() => `
  <p>A molecule is <b>chiral</b> if it cannot be superimposed on its mirror image. The word comes from the Greek <i>kheir</i>, “hand”: your left and right hands are mirror images, yet a left glove will not fit a right hand. A molecule that <i>can</i> be superimposed on its mirror image is <b>achiral</b>.</p>
  <p><b>Superimposable</b> means you can turn and move the mirror image, without bending any bonds, until every atom lands on an identical atom of the original.</p>
  <div class="try"><b class="t">Try it</b>The model on the left is CHFClBr; the one on the right is its reflection. Press <b>Try to superimpose</b>. The image is turned so that C, H and F line up, but Cl and Br end up on each other's positions. Now choose <b>CH<sub>2</sub>ClBr</b> and repeat: every atom matches.</div>
  <div class="try"><b class="t">Do it by hand</b>Press <b>Turn it yourself</b>. Drag the mirror image to turn it any way you like, then press <b>Slide together</b> to lay it over the original. The caption counts how many atoms land on an identical atom (green), and the image clicks into place when you are close. However you turn CHFClBr, you never get all five green. With CH<sub>2</sub>ClBr you can.</div>
  <h3>The symmetry test</h3>
  <p>Trying every rotation by hand is slow. Symmetry gives a shortcut: <b>a molecule is achiral if it has an improper rotation axis <i>S</i><sub><i>n</i></sub></b>. That includes a mirror plane σ (which is <i>S</i><sub>1</sub>) and a centre of inversion <i>i</i> (which is <i>S</i><sub>2</sub>). Each of these operations turns the molecule into its own mirror image, so the two must be identical.</p>
  <p>A chiral molecule has only proper rotation axes <i>C</i><sub><i>n</i></sub>, or none at all. Its point group is <i>C</i><sub>1</sub>, <i>C</i><sub><i>n</i></sub> or <i>D</i><sub><i>n</i></sub> (or, rarely, <i>T</i>, <i>O</i> or <i>I</i>). You can find a point group with the ${PG}.</p>
  <div class="callout"><strong>In practice:</strong> look for a mirror plane or a centre of inversion. Find either one and the molecule is achiral. Find neither and it is almost always chiral; the rare exception has only an <i>S</i><sub>4</sub> axis.</div>
  <p>Press <b>Symmetry elements</b> to draw what each molecule has. CHFClBr has nothing but the identity (<i>C</i><sub>1</sub>); CH<sub>2</sub>ClBr has one mirror plane (<i>C</i><sub>s</sub>).</p>
  <details class="q"><summary>Does a rotation axis make a molecule achiral?</summary><p>No. A rotation is something you could do to a real object, so it cannot turn a left hand into a right hand. Hydrogen peroxide (<i>C</i><sub>2</sub>) and [Co(en)<sub>3</sub>]<sup>3+</sup> (<i>D</i><sub>3</sub>) both have rotation axes and are chiral. That is why chemists say chiral molecules are <i>dissymmetric</i>, not necessarily <i>asymmetric</i>.</p></details>`},

 {part:'A · Concepts', short:'Beyond carbon', eyebrow:'Step 2 · Not just carbon', title:'Chirality is not limited to carbon', enter:s2draw, html:() => `
  <p>Chirality is a property of a <b>three-dimensional shape</b>, not of any element. Carbon appears in most examples because organic molecules are mostly carbon and an sp<sup>3</sup> carbon holds four groups at the corners of a tetrahedron. Any atom that holds four different groups in that arrangement can be a stereocentre.</p>
  <h3>Four bonded groups</h3>
  <ul>
    <li><b>Silicon and germanium</b>, in the same group as carbon, form four tetrahedral bonds: SiHFClBr is chiral for exactly the same reason as CHFClBr.</li>
    <li><b>Quaternary ammonium and phosphonium ions</b>, R<sub>1</sub>R<sub>2</sub>R<sub>3</sub>R<sub>4</sub>N<sup>+</sup> and R<sub>1</sub>R<sub>2</sub>R<sub>3</sub>R<sub>4</sub>P<sup>+</sup>, are tetrahedral and can be separated into enantiomers.</li>
  </ul>
  <h3>A lone pair as the fourth group</h3>
  <p>A trigonal-pyramidal atom with three different groups is also a stereocentre: the lone pair takes the fourth corner of the tetrahedron and counts as the lowest-priority group. Whether you can actually isolate the two enantiomers depends on how fast the atom turns inside out (<b>pyramidal inversion</b>).</p>
  <div class="tblwrap"><table class="tbl"><tr><th>Centre</th><th>Example</th><th>Inversion barrier</th><th>Enantiomers isolable?</th></tr>
    <tr><td>N in an amine</td><td>CH<sub>3</sub>NHCH<sub>2</sub>CH<sub>3</sub></td><td>≈ 25 kJ mol<sup>−1</sup></td><td class="n">No: inverts millions of times a second</td></tr>
    <tr><td>P in a phosphine</td><td>P(CH<sub>3</sub>)(C<sub>2</sub>H<sub>5</sub>)(C<sub>3</sub>H<sub>7</sub>)</td><td>≈ 130 kJ mol<sup>−1</sup></td><td class="y">Yes: stable for years</td></tr>
    <tr><td>S in a sulfoxide</td><td>CH<sub>3</sub>S(O)CH<sub>2</sub>CH<sub>3</sub></td><td>≈ 150–170 kJ mol<sup>−1</sup></td><td class="y">Yes</td></tr></table></div>
  <div class="try"><b class="t">Try it</b>Choose an element in the 3D view. For <b>Nitrogen</b>, press <b>Invert N</b> and watch the R/S label switch: inversion turns the amine into its own enantiomer. Try <b>Invert P</b> too; the animation is the same, but in reality it would take years.</div>
  <p>These are not curiosities. Chiral phosphines such as DIPAMP, with P stereocentres, made the first industrial asymmetric synthesis possible (of the Parkinson's drug L-DOPA; Nobel Prize 2001). The heartburn drug esomeprazole is a single enantiomer of omeprazole whose only stereocentre is a sulfoxide sulfur.</p>
  <div class="callout">An amine nitrogen <i>can</i> be held as a stable stereocentre if inversion is blocked: in a rigid ring system (Tröger's base, resolved in 1944) or by making it a quaternary ammonium ion. And metals can be stereocentres too: Alfred Werner resolved a chiral complex with no carbon at all in 1914 (step 18).</div>`},

 {part:'A · Concepts', short:'Geometry', eyebrow:'Step 3 · Geometry at the centre', title:'What geometry makes a stereocentre?', enter:s3draw, html:() => `
  <p>An atom is a stereocentre if swapping two of its groups gives a different stereoisomer. That can only happen if no mirror plane passes through the atom and its groups. The geometry decides whether such a plane is unavoidable.</p>
  <div class="tblwrap"><table class="tbl"><tr><th>Geometry at the atom</th><th>Domains</th><th>Can it be a stereocentre?</th></tr>
    <tr><td>Linear (sp)</td><td>2</td><td class="n">No. Every plane containing the line is a mirror plane.</td></tr>
    <tr><td>Trigonal planar (sp<sup>2</sup>), X<i>abc</i></td><td>3</td><td class="n">No. The plane of the three bonds is a mirror plane.</td></tr>
    <tr><td>Tetrahedral (sp<sup>3</sup>), X<i>abcd</i></td><td>4</td><td class="y">Yes, if all four groups are different.</td></tr>
    <tr><td>Tetrahedral, X<i>a</i><sub>2</sub><i>bc</i></td><td>4</td><td class="n">No. The plane through X, <i>b</i> and <i>c</i> swaps the two <i>a</i> groups.</td></tr>
    <tr><td>Trigonal pyramidal, X<i>abc</i> + lone pair</td><td>4</td><td class="y">Yes, if inversion is slow (P, S; not N).</td></tr>
    <tr><td>Square planar, X<i>abcd</i></td><td>4</td><td class="n">No. The molecular plane is a mirror plane.</td></tr>
    <tr><td>Octahedral</td><td>6</td><td class="y">Often: it depends on how the ligands are arranged (step 18).</td></tr></table></div>
  <div class="callout"><strong>The rule:</strong> a single-atom stereocentre needs a <b>tetrahedral</b> arrangement of four electron domains carrying <b>four different groups</b>, counting a lone pair as a group. Four different groups alone are not enough: square-planar X<i>abcd</i> has them and is still achiral.</div>
  <div class="try"><b class="t">Try it</b>Step through the five shapes with <b>Symmetry elements</b> turned on. A shape with even one σ is achiral. Then turn on <b>Mirror image</b> for the tetrahedral X<i>abcd</i>: the image has <i>a</i>, <i>b</i> and <i>c</i> running the other way round.</div>
  <details class="q"><summary>Why do trigonal-planar centres matter for chemistry?</summary><p>A planar sp<sup>2</sup> carbon has two identical faces (or two mirror-image faces). When a reagent adds to a C=O or C=C group, it can approach from either face; with no chiral influence both happen equally, and a new stereocentre forms as a 50:50 (racemic) mixture.</p></details>`},

 {part:'A · Concepts', short:'Centre vs molecule', eyebrow:'Step 4 · Two different ideas', title:'A chiral centre is not the same as a chiral molecule', enter:s4draw, html:() => `
  <div class="tblwrap"><table class="tbl"><tr><th></th><th>Stereocentre (chiral centre)</th><th>Chiral molecule</th></tr>
    <tr><td><b>Describes</b></td><td>One atom</td><td>The whole molecule</td></tr>
    <tr><td><b>Test</b></td><td>Tetrahedral, with four different groups; swapping two groups gives a stereoisomer</td><td>Not superimposable on its mirror image; no σ, <i>i</i> or <i>S</i><sub><i>n</i></sub></td></tr>
    <tr><td><b>Other names</b></td><td>Stereogenic centre, asymmetric carbon, often marked C*</td><td>Optically active (if not racemic)</td></tr></table></div>
  <p>The two ideas usually go together, but not always:</p>
  <ul>
    <li><b>Exactly one stereocentre:</b> the molecule is always chiral.</li>
    <li><b>No stereocentre:</b> usually achiral, but a molecule can be chiral because its whole shape is twisted. Examples are allenes with two different groups at each end (<b>axial chirality</b>), biaryls that cannot rotate about the ring–ring bond (such as the catalyst ligand BINAP), and helicenes, molecules shaped like a spiral staircase.</li>
    <li><b>Two or more stereocentres:</b> chiral, unless internal symmetry relates them; then the compound is <i>meso</i> and achiral (step 9).</li>
  </ul>
  <div class="try"><b class="t">Try it</b>1,3-Dichloroallene has no stereocentre: the end carbons are trigonal and the middle one is linear. Its two C=C π bonds are perpendicular, so the H–C–Cl planes at the two ends are twisted 90° apart. Press <b>Try to superimpose</b>: it fails. Switch to 1,1-dichloroallene and it works. Then look at <i>meso</i>-2,3-dibromobutane: two stereocentres (gold), yet <b>Symmetry elements</b> finds a centre of inversion.</div>
  <details class="q"><summary>Is “chiral carbon” a good name for a stereocentre?</summary><p>It is common but loose: an atom cannot be chiral on its own, because chirality is a property of a whole object. IUPAC prefers <i>stereogenic centre</i> or <i>chirality centre</i>, which say what the atom does: it is a place where swapping two groups makes a stereoisomer.</p></details>`},

 {part:'A · Concepts', short:'Enantiomers', eyebrow:'Step 5 · Mirror-image pairs', title:'Enantiomers, and naming them R or S', enter:s5draw, html:() => `
  <p><b>Enantiomers</b> are a pair of stereoisomers that are non-superimposable mirror images of each other. Every chiral molecule has exactly one enantiomer: the molecule you see in a mirror.</p>
  <h3>Naming them: the CIP rules</h3>
  <ol>
    <li><b>Rank</b> the four groups on the stereocentre by the atomic number of the atom attached directly to it; higher atomic number means higher priority. A lone pair is lowest of all.</li>
    <li><b>Break ties</b> by moving outwards: compare the sets of atoms one bond further away, highest first. A double bond counts its partner atom twice.</li>
    <li><b>Look</b> at the molecule with the lowest-priority group (4) pointing away from you.</li>
    <li><b>Trace</b> 1 → 2 → 3. Clockwise is <b>R</b> (Latin <i>rectus</i>, right); anticlockwise is <b>S</b> (<i>sinister</i>, left).</li>
  </ol>
  <p>In butan-2-ol the O of OH (atomic number 8) is 1 and H is 4. Both remaining groups start with C, so look one atom further: CH<sub>2</sub>CH<sub>3</sub> carries (C, H, H) and CH<sub>3</sub> carries (H, H, H), so ethyl is 2 and methyl is 3.</p>
  <div class="try"><b class="t">Try it</b>With <b>Priorities 1–4</b> on, press <b>View with H at the back</b>; the model swings round so that H points away from you. Follow 1 → 2 → 3. Then switch to the other enantiomer and repeat.</div>
  <h3>How enantiomers differ</h3>
  <div class="tblwrap"><table class="tbl"><tr><th>Identical</th><th>Different</th></tr>
    <tr><td>Melting and boiling points, density, solubility, IR and NMR spectra, and rates of reaction with achiral reagents</td><td>The direction they rotate plane-polarized light (same size, opposite sign; step 10), and how they interact with other chiral things: enzymes, receptors, chiral catalysts and chiral chromatography columns</td></tr></table></div>
  <p>A 50:50 mixture of two enantiomers is a <b>racemic mixture</b> (written (±) or <i>rac</i>). It does not rotate polarized light, because the two rotations cancel.</p>
  <div class="callout">Biology is chiral, so enantiomers can act very differently in the body. Part C covers the CIP rules in full, the older <span class="sc">d</span>/<span class="sc">l</span> labels, drugs where only one enantiomer works, and the thalidomide case study.</div>`},

 {part:'A · Concepts', short:'Several centres', eyebrow:'Step 6 · More than one stereocentre', title:'Do more stereocentres change chirality?', enter:s6draw, html:() => `
  <p>Chirality is a yes-or-no property: a molecule with three stereocentres is not “more chiral” than one with one. What extra stereocentres change is the <b>number of stereoisomers</b>. Each stereocentre can be R or S, so a molecule with <i>n</i> stereocentres has at most <b>2<sup><i>n</i></sup></b> stereoisomers.</p>
  <p>2-Bromo-3-chlorobutane, CH<sub>3</sub>–CHBr–CHCl–CH<sub>3</sub>, has two stereocentres and therefore four stereoisomers: (2R,3R), (2S,3S), (2R,3S) and (2S,3R).</p>
  <div class="card"><h3>Compare two stereoisomers</h3>
    <div class="cmp"><span class="lb">Left</span><div class="chips">${M.bc.map((m, k) => `<button type="button" class="chip" data-s6="a:${k}">${bcName(m)}</button>`).join('')}</div>
    <span class="lb">Right</span><div class="chips">${M.bc.map((m, k) => `<button type="button" class="chip" data-s6="b:${k}">${bcName(m)}</button>`).join('')}</div></div>
    <div class="verdict" id="s6verdict"></div><p class="muted" id="s6why" style="margin:0"></p></div>
  <ul>
    <li><b>Enantiomers</b>: every stereocentre inverted. (2R,3R) and (2S,3S) are one pair; (2R,3S) and (2S,3R) the other.</li>
    <li><b>Diastereomers</b>: stereoisomers that are <i>not</i> mirror images, because only some centres are inverted. (2R,3R) and (2R,3S) are diastereomers. Unlike enantiomers, diastereomers have different physical properties, so they can be separated by ordinary distillation, crystallization or chromatography.</li>
  </ul>
  <div class="callout"><strong>Shortcut:</strong> to write the enantiomer, invert <i>every</i> stereocentre. Inverting only some of them gives a diastereomer.</div>
  <p>Molecules can have fewer than 2<sup><i>n</i></sup> stereoisomers. If the two stereocentres carry the same set of groups, as in 2,3-dibromobutane or tartaric acid, (2R,3S) and (2S,3R) turn out to be the same achiral molecule. There are then only three stereoisomers: one pair of enantiomers and one <i>meso</i> compound (step 9).</p>
  <details class="q"><summary>How many stereoisomers could cholesterol have?</summary><p>Cholesterol has eight stereocentres, so 2<sup>8</sup> = 256 stereoisomers are possible. Its biosynthesis makes just one of them.</p></details>`},

 {part:'B · Recognizing chirality', short:'Examples', eyebrow:'Step 7 · Practice', title:'Chiral or not? Carbon compounds and others', enter:() => quizStart(QZ.i), click:quizClick, html:() => `
  <p>Each molecule below is shown in 3D. Decide whether it is chiral, then count its stereocentres. Use <b>Mirror image</b> to compare it with its reflection, and <b>Show me</b> to draw its symmetry elements and stereocentres after you answer.</p>
  <div class="picker"><label for="qsel">Molecule</label><select id="qsel">${quizOptions()}</select><button class="btn" id="qrand" type="button">Random</button></div>
  <section class="card" id="qcard" aria-live="polite"></section>
  <p class="muted">The list includes simple carbon compounds (CHFClBr, butan-2-ol, lactic acid, alanine, glyceraldehyde), compounds whose stereocentre is not carbon (a sulfoxide), molecules that are chiral without a stereocentre (an allene, H<sub>2</sub>O<sub>2</sub>), and molecules with two stereocentres that are achiral (<i>meso</i> compounds).</p>`},

 {part:'B · Recognizing chirality', short:'Flowchart', eyebrow:'Step 8 · A decision chart', title:'A flowchart: stereocentres, then the whole molecule', enter:() => { fcStart(FC.mi); }, click:fcClick, html:() => `
  <p>Use the chart in two passes. First ask of each candidate atom whether it is a stereocentre. Then use the count, and the symmetry, to decide whether the whole molecule is chiral. Every answer you give is checked.</p>
  <div class="picker"><label for="fcsel">Molecule</label><select id="fcsel">${FCM.map((f, i) => `<option value="${i}">${plain(M[f.m].name)}</option>`).join('')}</select></div>
  <section class="card" id="fccard" aria-live="polite"></section>
  <section class="card" aria-labelledby="fch"><h3 id="fch">The flowchart</h3>
    <div class="fc" id="fc">
      <div class="fchead">Is this atom a stereocentre?</div>
      <div class="frow"><div class="fq" data-node="a_tet">Tetrahedral? (four domains: four groups, or three groups + a lone pair)</div><div class="fside"><span class="flab">No (planar or linear) →</span><span class="fl" data-leaf="a_no1">Not a stereocentre</span></div></div>
      <div class="fdown">Yes ↓</div>
      <div class="frow"><div class="fq" data-node="a_diff">Four <i>different</i> groups? (compare whole branches; a lone pair is a group)</div><div class="fside"><span class="flab">No →</span><span class="fl" data-leaf="a_no2">Not a stereocentre</span></div></div>
      <div class="fdown">Yes ↓</div>
      <div class="fline"><span class="fl" data-leaf="a_yes">★ Stereocentre</span></div>
      <div class="fchead">Is the molecule chiral?</div>
      <div class="fq wide" data-node="m_n">How many stereocentres?</div>
      <div class="fsplit">
        <div class="fcol"><div class="fhead">None</div><div class="fq" data-node="m_sym0">Any σ, <i>i</i> or <i>S</i><sub><i>n</i></sub>?</div>
          <div class="fdown">Yes ↓</div><span class="fl" data-leaf="m_ach0">Achiral</span><div class="fdown">No ↓</div><span class="fl" data-leaf="m_chi0">Chiral (axial or helical)</span></div>
        <div class="fcol"><div class="fhead">One</div><div class="fdown">↓</div><span class="fl" data-leaf="m_chi1">Chiral</span></div>
        <div class="fcol"><div class="fhead">Two or more</div><div class="fq" data-node="m_sym2">Internal σ or <i>i</i>?</div>
          <div class="fdown">Yes ↓</div><span class="fl" data-leaf="m_meso"><i>Meso</i>: achiral</span><div class="fdown">No ↓</div><span class="fl" data-leaf="m_chi2">Chiral</span></div>
      </div>
    </div></section>
  <div class="callout warn"><strong>Two traps:</strong> compare whole branches (in butan-2-ol, CH<sub>3</sub> and CH<sub>2</sub>CH<sub>3</sub> both start with C but differ further out), and do not stop at “two stereocentres means chiral”: check for an internal mirror plane first.</div>`},

 {part:'B · Recognizing chirality', short:'Meso compounds', eyebrow:'Step 9 · Internal symmetry', title:'<i>Meso</i> compounds', enter:s9draw, html:() => `
  <p>A <b><i>meso</i> compound</b> has two or more stereocentres but is achiral, because an internal mirror plane (or a centre of inversion) maps one half of the molecule onto the other. Its mirror image is itself, so it has no enantiomer and does not rotate plane-polarized light.</p>
  <p>Tartaric acid, HOOC–CH(OH)–CH(OH)–COOH, is the classic case. C2 and C3 carry the same set of groups, so there are only three stereoisomers:</p>
  <div class="tblwrap"><table class="tbl"><tr><th>Isomer</th><th>Symmetry</th><th>Chiral?</th></tr>
    <tr><td>(2R,3R), natural (+)-tartaric acid</td><td><i>C</i><sub>2</sub> axis only</td><td class="y">Yes</td></tr>
    <tr><td>(2S,3S)</td><td><i>C</i><sub>2</sub> axis only</td><td class="y">Yes, the enantiomer of (2R,3R)</td></tr>
    <tr><td>(2R,3S) = (2S,3R), <i>meso</i></td><td>σ (eclipsed) or <i>i</i> (anti)</td><td class="n">No</td></tr></table></div>
  <div class="try"><b class="t">Try it</b>With <i>meso</i> selected, the starting conformation is eclipsed and <b>Symmetry elements</b> shows a mirror plane through the middle of the C2–C3 bond. Press <b>Turn C2–C3 by 60°</b> three times: at 180° the mirror plane is gone, but a centre of inversion has appeared. Now do the same with (2R,3R): there is a <i>C</i><sub>2</sub> axis in every conformation, and never a σ or <i>i</i>.</div>
  <p>Notice the R and S labels in the <i>meso</i> isomer: one centre is R and the other S. The mirror plane reflects one onto the other, so the two halves are mirror images and their effects cancel.</p>
  <h3>“Meso centres” and whether a <i>meso</i> compound can be chiral</h3>
  <ul>
    <li>Strictly, “<i>meso</i>” describes a <b>compound</b>, not an atom. The stereocentres in a <i>meso</i> compound are ordinary stereocentres; it is the symmetry relating them that makes the molecule achiral.</li>
    <li><b>Can a <i>meso</i> compound be chiral?</b> No. Achirality is part of the definition. If you change one half so that the symmetry is lost (replace one Br of <i>meso</i>-2,3-dibromobutane by Cl, giving 2-bromo-3-chlorobutane), the same R,S arrangement becomes chiral and is no longer called <i>meso</i>.</li>
    <li><b>Several pairs of stereocentres</b> do not change this. A molecule with four or six stereocentres is <i>meso</i> if one internal mirror plane or inversion centre relates them in pairs; if no such element exists, it is chiral.</li>
    <li>A twisted (gauche) conformation of a <i>meso</i> compound has no symmetry and is chiral, but it is always present together with its mirror-image conformation, and the two interconvert by rotation about C–C. The compound as a whole is achiral because it can reach a symmetric conformation.</li>
  </ul>
  <details class="q"><summary>Is cis-1,2-dimethylcyclohexane chiral?</summary><p>No. It has two stereocentres (1R,2S), but the ring-flipping molecule passes through an average with a mirror plane: it is a <i>meso</i> compound. The trans isomer, (1R,2R) or (1S,2S), is chiral.</p></details>`},

 {part:'B · Recognizing chirality', short:'Optical rotation', eyebrow:'Step 10 · Observing chirality', title:'Seeing chirality: rotation of plane-polarized light', enter:polEnter, click:polClick, input:polInput, html:() => `
  <p>Ordinary light vibrates in every direction perpendicular to its path. A <b>polarizer</b> passes only one direction, giving <b>plane-polarized light</b>. When this light passes through a solution of one enantiomer, the plane of vibration turns by an angle α. This is <b>optical activity</b>, first measured by Jean-Baptiste Biot around 1815, and it is the classic way to detect that a sample is chiral and not racemic.</p>
  <ul>
    <li><b>Dextrorotatory</b>, (+) or <i>d</i>: the plane turns clockwise, as seen by an observer looking towards the light.</li>
    <li><b>Levorotatory</b>, (−) or <i>l</i>: anticlockwise.</li>
    <li>Two enantiomers rotate by exactly the same amount in opposite directions. A racemic mixture or an achiral compound gives α = 0.</li>
  </ul>
  <div class="card"><h3>Use the polarimeter</h3>
    <div class="chips" role="radiogroup" aria-label="Sample">${Object.entries(SAMPLES).map(([k, S]) => `<label class="chip"><input type="radio" name="psample" value="${k}"${P.s === k ? ' checked' : ''}> ${S.name}</label>`).join('')}</div>
    <div class="ctrl">
      <div id="pct-grp" style="display:contents"><label for="r-s">Enantiomer mix</label><input type="range" id="r-s" min="0" max="100" step="5" value="${P.pctS}"><output id="o-s"></output></div>
      <label for="r-c">Concentration <i>c</i></label><input type="range" id="r-c" min="0.05" max="1" step="0.05" value="${P.c}"><output id="o-c"></output>
      <label for="r-l">Path length <i>l</i></label><input type="range" id="r-l" min="0.5" max="2" step="0.1" value="${P.l}"><output id="o-l"></output>
      <label for="r-b">Analyzer angle</label><input type="range" id="r-b" min="-180" max="180" step="0.5" value="${P.beta}"><output id="o-b"></output>
    </div>
    <div id="row-pct" class="muted" style="font-size:13.5px;margin:-4px 0 8px">For butan-2-ol, slide the mix: 100% (S) is pure (S)-(+)-butan-2-ol, 0% is pure (R)-(−), and 50% is racemic.</div>
    <div class="pview"><svg id="pview" viewBox="0 0 150 150" role="img" aria-label="Observer's view: blue dashed line is the polarizer axis, gold line the analyzer, red line the plane of the light after the sample"></svg>
      <div class="pread">Light reaching the observer: <b id="o-bright"></b><div class="meter"><i id="meter"></i></div>
        <div class="btnrow"><button type="button" class="btn primary" data-pol="check">Check my reading</button><button type="button" class="btn" data-pol="show" aria-pressed="${P.show}">Show α</button></div></div></div>
    <div class="fb" id="pfb"></div><p id="pres" style="margin:0"></p>
    <p class="muted" style="font-size:13.5px;margin:8px 0 0">Turn the analyzer until the light is brightest: that angle is the observed rotation α. (Real polarimeters usually find the darkest setting, 90° away, because it is easier to judge.)</p></div>
  <h3>Specific rotation</h3>
  <p>The observed angle grows with the number of molecules in the beam, so it depends on concentration and path length. Dividing these out gives the <b>specific rotation</b>, a property of the compound:</p>
  <div class="formula">[α]<sub>D</sub><sup><i>T</i></sup> = <span class="frac"><span>α</span><span><i>l</i> · <i>c</i></span></span>&nbsp;&nbsp; with <i>l</i> in dm and <i>c</i> in g mL<sup>−1</sup></div>
  <p>D refers to the sodium D line (589 nm) and <i>T</i> to the temperature. Sucrose has [α]<sub>D</sub> = +66.5°; (S)-butan-2-ol +13.5° and (R)-butan-2-ol −13.5°. For a mixture of enantiomers, the observed rotation measures the <b>enantiomeric excess</b>: ee = (observed [α] / [α] of the pure enantiomer) × 100%.</p>
  <div class="callout warn"><strong>The sign is not the label.</strong> R/S comes from the CIP rules; (+)/(−) is measured. There is no simple connection: (R)-limonene is (+) but (R)-carvone is (−).</div>
  <details class="q"><summary>Why does a chiral sample rotate the plane?</summary><p>Plane-polarized light can be described as two circularly polarized beams, one twisting left and one right, added together. A chiral medium has slightly different refractive indices for the two, so one beam falls slightly behind the other, and their sum, still a plane wave, comes out turned. If the two are also absorbed differently, the effect is called <b>circular dichroism</b> (CD), widely used to study proteins and metal complexes.</p></details>
  <details class="q"><summary>The analyzer gives the same reading at α and α ± 180°. How do you tell them apart?</summary><p>Measure again at a different concentration or path length. Halving <i>c</i> halves the true rotation: +30° becomes +15°, whereas −150° would become −75°.</p></details>`},

 {part:'C · Configuration and biology', short:'R and S', eyebrow:'Step 11 · Naming configurations', title:'R and S: the CIP rules in full', enter:c1draw, html:() => `
  <p>Two enantiomers have the same atoms joined in the same order, so their names need one extra label for the <b>configuration</b>: the actual 3D arrangement of the groups round each stereocentre. The modern labels, <b>R</b> and <b>S</b>, come from the rules of Robert Cahn, Christopher Ingold and Vladimir Prelog (the <b>CIP rules</b>, 1956–1966). They work for any stereocentre, not only carbon.</p>
  <h3>Step 1: rank the four groups</h3>
  <ol>
    <li><b>Atomic number.</b> Look at the four atoms bonded directly to the stereocentre. The higher the atomic number, the higher the priority. A lone pair counts as lowest of all (atomic number 0). Isotopes are ranked by mass: D beats H.</li>
    <li><b>First point of difference.</b> If two of those atoms are the same, list the three atoms attached to each, highest first, e.g. (O, H, H). Compare the lists item by item; the first difference decides. If they are still tied, move one bond further out along the highest-ranked branch.</li>
    <li><b>Multiple bonds.</b> A double bond counts its partner twice, a triple bond three times. So –CH=O is treated as C carrying (O, O, H).</li>
  </ol>
  <h3>Step 2: look and trace</h3>
  <p>Turn the molecule so that the lowest-priority group (4) points away from you. Trace 1 → 2 → 3. <b>Clockwise is R</b> (<i>rectus</i>, right); <b>anticlockwise is S</b> (<i>sinister</i>, left). If group 4 points towards you instead, read the direction and reverse it.</p>
  <div class="try"><b class="t">Try it</b>Each molecule shows one of the rules (see the caption). With <b>Priorities 1–4</b> on, press <b>View with 4 at the back</b> and trace 1 → 2 → 3. Then switch between the <b>R form</b> and the <b>S form</b>.</div>
  <div class="callout"><strong>R/S is not the sign of rotation.</strong> R and S come from a set of rules applied to the structure. Whether a sample turns polarized light clockwise (+) or anticlockwise (−) has to be measured (step 10). (S)-Alanine is (+), but (S)-lactic acid is (+) and its sodium salt is (−). Neither label predicts the other.</div>`},

 {part:'C · Configuration and biology', short:'<span class="sc">d</span> and <span class="sc">l</span>', eyebrow:'Step 12 · The older labels', title:'<span class="sc">d</span> and <span class="sc">l</span>: where the older labels come from', enter:c2draw, html:() => `
  <p>Long before the CIP rules, chemists needed a way to say which enantiomer was which. The labels still used for sugars and amino acids, <span class="sc">d</span> and <span class="sc">l</span>, come from this history.</p>
  <h3>A guess, made in 1891 and checked in 1951</h3>
  <ul>
    <li><b>1891</b>: Emil Fischer, working out the structures of the sugars, invented a flat way to draw a stereocentre: the <b>Fischer projection</b>. He had no way to know the true 3D shape of any molecule, so he simply <i>assumed</i> that (+)-glucose had its last OH on the right.</li>
    <li><b>1906</b>: M. A. Rosanoff proposed glyceraldehyde, the simplest chiral sugar, as the reference. The (+) enantiomer was defined as <span class="sc">d</span>-glyceraldehyde, with OH drawn on the right; (−) became <span class="sc">l</span>.</li>
    <li>Every other sugar and amino acid was then related to glyceraldehyde by chemical reactions that do not touch the stereocentre: a sugar is <span class="sc">d</span> if its highest-numbered stereocentre matches <span class="sc">d</span>-glyceraldehyde.</li>
    <li><b>1951</b>: Johannes Bijvoet used a special X-ray method (anomalous dispersion) on sodium rubidium tartrate and found the true 3D arrangement for the first time. Fischer's 50:50 guess had been right, so no structure in sixty years of chemistry had to be redrawn.</li>
  </ul>
  <h3>Reading a Fischer projection</h3>
  <p>The stereocentre sits where the lines cross. <b>Vertical bonds go back</b> into the page and <b>horizontal bonds come out</b> towards you. The carbon chain runs vertically, with the most oxidized carbon (CHO or COOH) at the top. The molecule is <span class="sc">d</span> if the OH (or NH<sub>2</sub>) on the stereocentre is on the right, and <span class="sc">l</span> if it is on the left.</p>
  <div class="fischer">${fischerSVG('CHO', 'CH₂OH', 'H', 'OH', '<span class="sc">d</span>-glyceraldehyde = (R)', 'OH')}${fischerSVG('CHO', 'CH₂OH', 'HO', 'H', '<span class="sc">l</span>-glyceraldehyde = (S)', 'HO')}${fischerSVG('COOH', 'CH₃', 'H₂N', 'H', '<span class="sc">l</span>-alanine = (S)', 'H₂N')}</div>
  <div class="try"><b class="t">Try it</b>The 3D model is already in Fischer orientation. Press <b>Fischer view</b> to look at it the way the projection is drawn: the top and bottom groups lean away from you and the side groups lean towards you. Then turn on <b>Show R/S</b>.</div>
  <h3><span class="sc">d</span>/<span class="sc">l</span> and R/S are different systems</h3>
  <p><span class="sc">d</span>/<span class="sc">l</span> compares a molecule with glyceraldehyde; R/S ranks the groups on each stereocentre. They often line up but need not. Almost all amino acids in proteins are <span class="sc">l</span>, and most of them are (S). But <b><span class="sc">l</span>-cysteine is (R)</b>: its CH<sub>2</sub>SH group outranks COOH because S beats O, which swaps the CIP priorities without changing the 3D shape. Sugars in nature are mostly <span class="sc">d</span>.</p>
  <p class="note">Small-capital <span class="sc">d</span> and <span class="sc">l</span> are not the same as lower-case <i>d</i> and <i>l</i>, an old way of writing (+) and (−). <span class="sc">d</span>-glyceraldehyde happens to be (+), but <span class="sc">d</span>-fructose is (−).</p>`},

 {part:'C · Configuration and biology', short:'Biological activity', eyebrow:'Step 13 · Chirality in the body', title:'One enantiomer works, the other does not', enter:c3draw, html:() => `
  <p>Enzymes, receptors and the proteins in our noses are built from <span class="sc">l</span>-amino acids, so they are chiral themselves. A chiral drug meets a chiral target, and its two enantiomers can behave as differently as a right hand in a right glove and in a left glove.</p>
  <p>A simple picture is the <b>three-point contact model</b> (Easson and Stedman, 1933): if a drug must touch three particular sites on a protein at once, only one enantiomer can line up all three. Its mirror image can match at most two.</p>
  <div class="try"><b class="t">Try it</b>Pick a compound: the more active enantiomer is on the left. Press <b>Turn it yourself</b>, slide the right-hand one over the left and try every orientation. You can never match more than three of the four groups on the stereocentre, just as the second enantiomer cannot fit the receptor.</div>
  <div class="tblwrap"><table class="tbl"><tr><th>Compound</th><th>Active form</th><th>The other enantiomer</th></tr>
    <tr><td>Salbutamol (albuterol), asthma</td><td><b>(R)</b>: relaxes the airways</td><td>(S): about 100× weaker</td></tr>
    <tr><td>Carvone, a scent</td><td><b>(R)</b>: spearmint</td><td>(S): caraway</td></tr>
    <tr><td>Ibuprofen, pain relief</td><td><b>(S)</b></td><td>(R): little activity, but partly converted to (S) in the body</td></tr>
    <tr><td>Naproxen, pain relief</td><td><b>(S)</b>: sold as the single enantiomer</td><td>(R): linked to liver damage</td></tr>
    <tr><td>DOPA, Parkinson's disease</td><td><b><span class="sc">l</span>, (S)</b>: becomes dopamine in the brain</td><td><span class="sc">d</span>, (R): no benefit, more side effects</td></tr>
    <tr><td>Penicillamine, Wilson's disease</td><td><b><span class="sc">d</span>, (S)</b></td><td><span class="sc">l</span>, (R): toxic</td></tr>
    <tr><td>Citalopram, depression</td><td><b>(S)</b>: escitalopram</td><td>(R): adds little</td></tr>
    <tr><td>Methorphan</td><td>(+), dextromethorphan: a cough suppressant</td><td>(−), levomethorphan: a strong opioid</td></tr></table></div>
  <p>So the active form can be R in one drug and S in another: the label comes from the CIP rules, not from biology. Since 1992 the US Food and Drug Administration has asked drug makers to test each enantiomer of a new chiral drug separately. Many drugs are now sold as single enantiomers.</p>`},

 {part:'C · Configuration and biology', short:'Tautomerism', eyebrow:'Step 14 · When R and S interconvert', title:'Tautomerism: when R and S can interconvert', enter:c4draw, html:() => `
  <p><b>Tautomers</b> are constitutional isomers that convert into each other rapidly, usually by moving one H atom and shifting a double bond. They are in equilibrium, so a sample of one tautomer always contains some of the other. Tautomerism is not resonance: the atoms really move, and each tautomer is a real molecule.</p>
  <h3>Keto–enol tautomerism</h3>
  <p>The most common case: a C=O group with a C–H on the carbon next to it (the <b>α-carbon</b>).</p>
  <div class="formula">keto: H–C–C=O  ⇌  enol: C=C–O–H</div>
  <p>The H moves from the α-carbon to the oxygen, the C=O becomes C–OH, and a C=C forms. For simple ketones and aldehydes the keto form is far more stable, but the switch happens all the time and is speeded up by traces of acid or base.</p>
  <div class="try"><b class="t">Try it</b>With <b>Acetone</b>, press <b>Keto → enol</b> and watch the blue H move to O. Then choose <b>2-Methylbutanal</b>, whose α-carbon is a stereocentre.</div>
  <h3>Why this scrambles a stereocentre</h3>
  <p>In 2-methylbutanal the α-carbon carries H, CHO, CH<sub>3</sub> and CH<sub>2</sub>CH<sub>3</sub>: a stereocentre. In the enol that carbon is part of a C=C, so it is <b>trigonal planar</b> and has no configuration. When the H returns to make the keto form again, it can add to either face of the flat carbon with equal chance: one face gives R, the other S.</p>
  <p>Each trip through the enol is a coin toss, so a pure enantiomer slowly becomes a 50:50 mixture. This is <b>racemization</b>. It only happens when the stereocentre carries an H next to a C=O (or a similar group); a stereocentre with no such H keeps its configuration.</p>
  <div class="callout">Other tautomers: imine ⇌ enamine, and amide ⇌ imidic acid (lactam ⇌ lactim in rings). The DNA bases have rare tautomers too, and Watson and Crick's base pairing only worked once they drew the right ones.</div>`},

 {part:'C · Configuration and biology', short:'Thalidomide', eyebrow:'Step 15 · Case study', title:'Case study: thalidomide', enter:c5draw, html:() => `
  <p>Thalidomide is the best-known example of why chirality matters in medicine, and of why making a single enantiomer is not always enough.</p>
  <h3>What happened</h3>
  <div class="tblwrap"><table class="tbl"><tr><th>Year</th><th>Event</th></tr>
    <tr><td>1957</td><td>The German company Chemie Grünenthal launches thalidomide (Contergan) as a sedative. It is considered so safe that it is sold without a prescription in some countries, and is widely given for morning sickness in pregnancy.</td></tr>
    <tr><td>1960</td><td>Frances Kelsey, a reviewer at the US Food and Drug Administration, refuses to approve it without better safety data, so it never goes on general sale in the USA.</td></tr>
    <tr><td>1961</td><td>Widukind Lenz in Germany and William McBride in Australia link it to severe birth defects, especially shortened or missing limbs (phocomelia). It is withdrawn from sale.</td></tr>
    <tr><td>1962</td><td>About 10,000 children have been affected worldwide. The US passes the Kefauver–Harris Amendment, requiring drugs to be proven safe and effective before sale. Kelsey receives the President's Award for Distinguished Federal Civilian Service.</td></tr>
    <tr><td>1998 →</td><td>Thalidomide returns under strict controls, first for a painful complication of leprosy and later (2006) for the blood cancer multiple myeloma. It must never be taken in pregnancy.</td></tr></table></div>
  <h3>The chemistry</h3>
  <p>Thalidomide was sold as the racemate. It has one stereocentre, on the glutarimide ring, which carries N (from the phthalimide ring), a ring C=O, a ring CH<sub>2</sub> and an H. Animal studies in 1979 suggested that the sedative effect came mainly from <b>(R)</b> and the birth defects from <b>(S)</b>. Later work showed why: thalidomide binds a protein called cereblon, and the (S) form binds it about ten times more strongly.</p>
  <p>So would a pure (R) pill have been safe? <b>No.</b> The H on the stereocentre sits next to a C=O, so the molecule can tautomerize to its enol, exactly as in step 14. In the body, (R) and (S) interconvert within hours. Give pure (R) and the patient soon carries both.</p>
  <div class="try"><b class="t">Try it</b>Start with <b>(R)-Thalidomide</b>. Press <b>Keto → enol</b>: the blue H moves onto the ring oxygen and the stereocentre goes flat. Press <b>Enol → keto</b> several times and see how often you get (S). Then turn on <b>Mirror image</b> and <b>Turn it yourself</b> to confirm that (R) and (S) cannot be superimposed.</div>
  <div class="callout"><strong>The lessons.</strong> Test both enantiomers of a chiral drug. Check whether they interconvert in the body. And test for effects on the unborn child, in more than one animal species: thalidomide's effects barely show up in rats and mice, the animals it was first tested on.</div>`},

 {part:'D · Transition-metal complexes', short:'Tetrahedral', eyebrow:'Step 16 · Complexes I', title:'Tetrahedral complexes', enter:s11draw, html:() => `
  <p>Transition-metal complexes follow the same rule as organic molecules: a complex is chiral if it has no mirror plane, inversion centre or <i>S</i><sub><i>n</i></sub> axis. The metal itself can be the stereocentre (a <b>chiral-at-metal</b> complex), and chelating ligands add new ways to be chiral.</p>
  <h3>[M<i>abcd</i>]: like carbon</h3>
  <p>A tetrahedral metal with four different ligands is chiral for exactly the same reason as CHFClBr. Two identical ligands, [M<i>a</i><sub>2</sub><i>bc</i>], put a mirror plane through the metal.</p>
  <p>In practice few tetrahedral complexes have been separated into enantiomers. Most tetrahedral complexes of metals such as Zn(II), Co(II) and Ni(II) are <b>labile</b>: their ligands come off and go back on quickly, which scrambles the configuration. Stable examples are mostly organometallic “piano-stool” complexes, where a cyclopentadienyl ring (Cp) takes one corner of the tetrahedron. In 1969 Henri Brunner resolved [CpMn(CO)(NO)(PPh<sub>3</sub>)]<sup>+</sup>, the first optically active compound whose only stereocentre was a metal.</p>
  <h3>[M(<i>ab</i>)<sub>2</sub>]: chiral without four different ligands</h3>
  <p>Two unsymmetrical chelating ligands (each with two different donor atoms, <i>a</i> and <i>b</i>) span two edges of the tetrahedron, and their rings sit at 90° to each other. The complex has only a <i>C</i><sub>2</sub> axis and is chiral, just as 1,3-dichloroallene is. With symmetrical chelates, [M(<i>aa</i>)<sub>2</sub>], the complex is <i>D</i><sub>2d</sub> and achiral.</p>
  <div class="try"><b class="t">Try it</b>For each complex, compare it with its mirror image and press <b>Try to superimpose</b>, then check with <b>Symmetry elements</b>. Italic letters label the ligands.</div>`},

 {part:'D · Transition-metal complexes', short:'Square planar', eyebrow:'Step 17 · Complexes II', title:'Square-planar complexes', enter:s12draw, html:() => `
  <p>Square-planar complexes are common for d<sup>8</sup> metal ions: Pt(II), Pd(II), Au(III), Rh(I), Ir(I) and some Ni(II). All four metal–ligand bonds lie in one plane, and <b>that plane is a mirror plane</b>. So a square-planar complex of simple (achiral, flat) ligands is never chiral, even with four different ligands.</p>
  <div class="try"><b class="t">Try it</b><b>Symmetry elements</b> is on: every square-planar example shows the molecular plane as σ. Turn on <b>Mirror image</b> and press <b>Try to superimpose</b>; it always works.</div>
  <p>Square-planar complexes do have stereoisomers, but they are <b>geometric isomers</b> (diastereomers), not enantiomers:</p>
  <ul>
    <li>[PtCl<sub>2</sub>(NH<sub>3</sub>)<sub>2</sub>] exists as <i>cis</i> (cisplatin, an anticancer drug) and <i>trans</i> (transplatin, biologically inactive). Both are achiral.</li>
    <li>[M<i>abcd</i>] has three geometric isomers, depending on which ligand is trans to <i>a</i>. All three are achiral.</li>
  </ul>
  <div class="callout"><strong>Compare with tetrahedral:</strong> the same formula M<i>abcd</i> is chiral if tetrahedral and achiral if square planar. Chemists used this difference to work out the geometry of Pt(II). In 1935 Mills and Quibell made a Pt(II) complex of two different diamine chelates, one of them <i>meso</i>-stilbenediamine, and resolved it into enantiomers. That is only possible if the four N atoms are square planar; a tetrahedral arrangement of the same ligands would have a mirror plane.</div>
  <p>Chirality can still appear in square-planar chemistry, but only from outside the coordination plane: from chiral ligands, or from ligands that hold groups above and below the plane.</p>`},

 {part:'D · Transition-metal complexes', short:'Octahedral', eyebrow:'Step 18 · Complexes III', title:'Octahedral complexes', enter:s13draw, html:() => `
  <p>With six positions, octahedral complexes have many more arrangements, and several of them are chiral.</p>
  <h3>Tris-chelates [M(AA)<sub>3</sub>]: Δ and Λ</h3>
  <p>Three chelating ligands, such as ethylenediamine (en) in [Co(en)<sub>3</sub>]<sup>3+</sup>, oxalate in [Cr(ox)<sub>3</sub>]<sup>3−</sup> or bipyridine in [Ru(bpy)<sub>3</sub>]<sup>2+</sup>, wrap round the metal like the blades of a propeller. The complex has a <i>C</i><sub>3</sub> axis and three <i>C</i><sub>2</sub> axes (point group <i>D</i><sub>3</sub>) but no mirror plane, so it is chiral. The two enantiomers are named by their twist:</p>
  <ul><li><b>Δ</b> (delta): a right-handed propeller. Looking down the <i>C</i><sub>3</sub> axis, each chelate turns clockwise as it goes from the front face to the back face.</li>
    <li><b>Λ</b> (lambda): a left-handed propeller, turning anticlockwise.</li></ul>
  <div class="try"><b class="t">Try it</b>Press <b>Look down the C<sub>3</sub> axis</b> for Δ, then for Λ. Turn on <b>Symmetry elements</b>: only rotation axes appear.</div>
  <h3>cis and trans bis-chelates</h3>
  <p><i>cis</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup> has only a <i>C</i><sub>2</sub> axis and is chiral (Δ and Λ forms). <i>trans</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup> has a centre of inversion and is achiral. So the cis isomer exists as two enantiomers, and the trans isomer as one achiral form.</p>
  <h3>[M<i>a</i><sub>2</sub><i>b</i><sub>2</sub><i>c</i><sub>2</sub>]</h3>
  <p>This formula has five geometric isomers. Only one, with every identical pair cis (all-<i>cis</i>), is chiral, so there are six stereoisomers in all. Compare all-<i>cis</i> with the isomer that has the two <i>a</i> ligands trans.</p>
  <div class="callout"><strong>Chirality without carbon.</strong> In 1911 Alfred Werner resolved <i>cis</i>-[CoCl(NH<sub>3</sub>)(en)<sub>2</sub>]<sup>2+</sup> into enantiomers, proof that the complex is octahedral. Critics argued that the optical activity came from the carbon atoms of en. In 1914 Werner resolved “hexol”, [Co{(OH)<sub>2</sub>Co(NH<sub>3</sub>)<sub>4</sub>}<sub>3</sub>]<sup>6+</sup>, a chiral tris-chelate containing no carbon at all. Chirality is a matter of geometry, not of carbon. (Werner received the Nobel Prize in 1913.)</div>
  <p>Δ and Λ complexes rotate plane-polarized light in opposite directions and give mirror-image CD spectra, and they bind differently to chiral targets such as DNA.</p>`},

 {part:'D · Transition-metal complexes', short:'Summary', eyebrow:'Step 19 · Summary', title:'Summary', enter:s14draw, html:() => `
  <ul>
    <li>A molecule is <b>chiral</b> if it cannot be superimposed on its mirror image; equivalently, if it has no σ, <i>i</i> or <i>S</i><sub><i>n</i></sub>. Rotation axes do not matter.</li>
    <li>Chirality is about <b>shape</b>, not carbon: Si, N<sup>+</sup>, P, S and metals can all be stereocentres.</li>
    <li>A <b>stereocentre</b> needs a tetrahedral arrangement of four different groups (a lone pair counts). Planar and linear centres never qualify.</li>
    <li>A stereocentre describes one atom; chirality describes the whole molecule. One stereocentre always means chiral; none or several can go either way.</li>
    <li><b>Enantiomers</b> are mirror-image pairs, named R/S; they differ only towards polarized light and other chiral things. <b>Diastereomers</b> are all other stereoisomers. <i>n</i> stereocentres give at most 2<sup><i>n</i></sup> stereoisomers.</li>
    <li>A <b><i>meso</i></b> compound has stereocentres but an internal σ or <i>i</i>, so it is achiral.</li>
    <li>Chirality is observed as <b>optical rotation</b>: [α] = α/(<i>l</i>·<i>c</i>). Enantiomers rotate equally and oppositely; racemates and achiral compounds give zero.</li>
    <li><b>R/S</b> (CIP rules) is assigned from the structure; <span class="sc">d</span>/<span class="sc">l</span> compares a molecule with glyceraldehyde in a Fischer projection. Neither tells you the sign of rotation.</li>
    <li>Biological targets are chiral, so enantiomers can act differently: (R)-salbutamol and (S)-ibuprofen are the active forms. A stereocentre with an H next to C=O can <b>racemize</b> through its enol <b>tautomer</b>, as thalidomide does in the body.</li>
    <li>In complexes: tetrahedral M<i>abcd</i> and M(<i>ab</i>)<sub>2</sub> are chiral; square planar is never chiral with simple ligands; octahedral [M(AA)<sub>3</sub>] (Δ/Λ), <i>cis</i>-[M(AA)<sub>2</sub>X<sub>2</sub>] and all-<i>cis</i> [M<i>a</i><sub>2</sub><i>b</i><sub>2</sub><i>c</i><sub>2</sub>] are chiral.</li>
  </ul>
  <div class="tblwrap"><table class="tbl"><tr><th>Geometry</th><th>Chiral example</th><th>Achiral example</th></tr>
    <tr><td>Tetrahedral C</td><td>CHFClBr, butan-2-ol</td><td>CH<sub>2</sub>Cl<sub>2</sub>, propan-2-ol</td></tr>
    <tr><td>Pyramidal (lone pair)</td><td>sulfoxides, phosphines</td><td>NH<sub>3</sub>; amines (invert too fast to isolate)</td></tr>
    <tr><td>No stereocentre</td><td>1,3-dichloroallene, BINAP</td><td>1,1-dichloroallene</td></tr>
    <tr><td>Two stereocentres</td><td>(2R,3R)-tartaric acid</td><td><i>meso</i>-tartaric acid</td></tr>
    <tr><td>Tetrahedral M</td><td>M<i>abcd</i>, M(<i>ab</i>)<sub>2</sub></td><td>M<i>a</i><sub>2</sub><i>bc</i></td></tr>
    <tr><td>Square-planar M</td><td>(none with simple ligands)</td><td>cisplatin, transplatin</td></tr>
    <tr><td>Octahedral M</td><td>Δ/Λ-[Co(en)<sub>3</sub>]<sup>3+</sup>, <i>cis</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup></td><td><i>trans</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup></td></tr></table></div>
  <p>Next: practise assigning point groups, including chiral ones (<i>C</i><sub><i>n</i></sub>, <i>D</i><sub><i>n</i></sub>), with the ${PG}.</p>`}
];

/* ---------- navigation ---------- */
let cur = 0;
function renderStepper(){
  let lastPart = null;
  $('stepper').innerHTML = STEPS.map((s, i) => {
    const head = s.part !== lastPart ? `<li class="part" aria-hidden="true">${s.part}</li>` : ''; lastPart = s.part;
    return `${head}<li><button type="button" data-step="${i}"${i === cur ? ' aria-current="step"' : ''} class="${i < cur ? 'done' : ''}"><span class="n">${i + 1}</span>${s.short}</button></li>`;
  }).join('');
}
function goStep(i, focus){
  cur = Math.max(0, Math.min(STEPS.length - 1, i));
  const s = STEPS[cur];
  if (R3) R3.stopAnims();
  renderStepper();
  $('body').innerHTML = `<p class="eyebrow">${s.eyebrow}</p><h2 tabindex="-1" id="stephead">${s.title}</h2>${s.html()}`;
  $('prev').disabled = cur === 0;
  $('next').textContent = cur === STEPS.length - 1 ? 'Back to the start' : 'Next →';
  setCaption('');
  s.enter();
  if (focus){ $('stephead').focus({preventScroll:true}); $('lesson').scrollIntoView({block:'start', behavior:'auto'}); }
}
$('stepper').addEventListener('click', e => { const b = e.target.closest('[data-step]'); if (b) goStep(+b.dataset.step, true); });
$('prev').addEventListener('click', () => goStep(cur - 1, true));
$('next').addEventListener('click', () => goStep(cur === STEPS.length - 1 ? 0 : cur + 1, true));
$('body').addEventListener('click', e => {
  const s6 = e.target.closest('[data-s6]');
  if (s6){ const [side, k] = s6.dataset.s6.split(':'); S6[side] = +k; s6draw(); return; }
  const s = STEPS[cur]; if (s.click) s.click(e);
});
$('body').addEventListener('change', e => {
  if (e.target.id === 'qsel') quizStart(+e.target.value);
  else if (e.target.id === 'fcsel') fcStart(+e.target.value);
  else { const s = STEPS[cur]; if (s.input) s.input(e); }
});
$('body').addEventListener('input', e => { const s = STEPS[cur]; if (s.input && e.target.type === 'range') s.input(e); });
$('tg-labels').addEventListener('click', e => { const on = e.currentTarget.getAttribute('aria-pressed') !== 'true'; e.currentTarget.setAttribute('aria-pressed', String(on)); $('labels').classList.toggle('nolabels', !on); });
$('resetview').addEventListener('click', () => R3 && R3.reset());
// a link ending in #step-N opens that step; the address bar is then left clean (no #…)
const clearHash = () => { if (location.hash) try { history.replaceState(null, '', location.pathname + location.search); } catch(e){} };
addEventListener('hashchange', () => { const m = location.hash.match(/^#step-(\d+)$/); if (m && +m[1] - 1 !== cur) goStep(+m[1] - 1, true); clearHash(); });

const m0 = location.hash.match(/^#step-(\d+)$/);
goStep(m0 ? +m0[1] - 1 : 0, false);
clearHash();

/* ---------- self-check (add ?check to the URL): claimed chirality and R/S labels must match the geometry ---------- */
if (/[?&]check\b/.test(location.search)){
  window.__R3 = R3; window.__hand = {handTurned, handMatch, get HS(){ return HS; }};
  const rows = [];
  QUIZ.forEach(q => { const m = M[q.m]; rows.push({id:q.m, claimedChiral:q.chiral, fromGeometry:isChiral(m), claimedCentres:q.n, centres:(m.centers || []).length, ok:isChiral(m) === q.chiral && (m.centers || []).length === q.n}); });
  [['gPlanar',false],['gTet',true],['gTet2',false],['gPyr',true],['gSq',false],['tetMabcd',true],['tetMa2bc',false],['tetBis',true],['cisplatin',false],['transplatin',false],['sqMabcd',false],
   ['coen3',true],['cisCoen2',true],['transCoen2',false],['octAllCis',true],['octTransA',false],['amine',true],['phosphine',true],['sihfclbr',true],['ch2clbr',false],['tartChiral',true]].forEach(([k, c]) => rows.push({id:k, claimedChiral:c, fromGeometry:isChiral(M[k]), ok:isChiral(M[k]) === c}));
  M.bc.forEach((m, k) => rows.push({id:'bc' + k, label:bcName(m), chiral:isChiral(m), ok:isChiral(m)}));
  FCM.forEach(f => { const m = M[f.m]; const n = Object.keys(f.lab).filter(id => { const I = atomInfo(m, ix(m, id)); return I.tet && I.diff; }).length; rows.push({id:'fc:' + f.m, flowCentres:n, centres:(m.centers || []).length, ok:n === (m.centers || []).length}); });
  rows.push({id:'butanol R/S', label:rsName(M.butanol).join(), ok:true}, {id:'tartChiral', label:rsName(M.tartChiral).join(), ok:true}, {id:'tartMeso', label:rsName(M.tartMesoEcl).join(), ok:rsName(M.tartMesoEcl).sort().join() === 'R,S'}, {id:'dibromoMeso', label:rsName(M.dibromoMeso).join(), ok:rsName(M.dibromoMeso).sort().join() === 'R,S'}, {id:'dibromoRR', label:rsName(M.dibromoRR).join(), ok:new Set(rsName(M.dibromoRR)).size === 1});
  { const D = k => dlForm(C2LIST[k]);
    rows.push({id:'D-glyceraldehyde', label:rsName(D('glyD'))[0], ok:rsName(D('glyD'))[0] === 'R'}, {id:'L-glyceraldehyde', label:rsName(D('glyL'))[0], ok:rsName(D('glyL'))[0] === 'S'},
      {id:'L-alanine', label:rsName(D('alaL'))[0], ok:rsName(D('alaL'))[0] === 'S'}, {id:'L-cysteine', label:rsName(D('cysL'))[0], ok:rsName(D('cysL'))[0] === 'R'});
    ['methylbutanal','thalidomide'].forEach(k => { const m = enantiomer(M[k], 'R'), t = tautomer(m, m.taut, 1), mid = tautomer(m, m.taut, .5);
      const c = mid.atoms[ix(mid, m.taut.c)].p, nb = neighbours(m, ix(m, m.taut.c)).filter(x => x.j !== ix(m, m.taut.h)).map(x => sub(mid.atoms[x.j].p, c));
      const flat = Math.abs(dot(unit(nb[0]), unit(cross(nb[1], nb[2]))));
      rows.push({id:'taut:' + k, label:'R → ' + rsName(t)[0] + ', flatness ' + flat.toFixed(3), ok:rsName(t)[0] === 'S' && flat < .02}); });
    Object.keys(C3LIST).forEach(k => rows.push({id:'bio:' + k, label:C3LIST[k].act, ok:rsName(enantiomer(M[k], C3LIST[k].act))[0] === C3LIST[k].act && isChiral(M[k])}));
    rows.push({id:'thalidomide chiral', ok:isChiral(M.thalidomide)}, {id:'acetone achiral', ok:!isChiral(M.acetone)}); }
  console.table(rows);
  const bad = rows.filter(r => !r.ok);
  if (bad.length) console.error('Chirality check failed for', bad.map(r => r.id).join(', ')); else console.log('Chirality check: all ' + rows.length + ' rows OK');
  window.__check = rows;
}
})();
