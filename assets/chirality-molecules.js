/* Molecules for the chirality lesson. Each entry has a build() that returns atoms (Å); CH.make() centres it.
   centers: stereocentres with their four groups in CIP priority order (highest first), so R/S is read off the geometry.
   align: three atoms used to lay a mirror image onto the original in the "try to superimpose" test. */
window.CHM = (function(){
'use strict';
const {N, L, D, tree, two, OPS, DEG, add, sub, mul, unit, cross, ap, rotM} = CH;

/* ---------- substituents ---------- */
const id = s => s ? {id:s} : {};
const Me = s => N('C', ['H','H','H'], id(s));
const Et = (s, s2) => N('C', [Me(s2), 'H', 'H'], id(s));
const Pr = s => N('C', [Et(), 'H', 'H'], id(s));
const OH = s => N('O', ['H'], id(s));
const NH2 = s => N('N', ['H','H'], Object.assign({geom:'tet'}, id(s)));
const COOH = s => N('C', [D('O'), OH()], id(s));
const CHO = s => N('C', [D('O'), 'H'], id(s));
const CH2OH = s => N('C', [OH(), 'H', 'H'], id(s));

/* ---------- coordinate helpers ---------- */
const h8 = Math.sqrt(8)/3;
const TET = [[0,0,1], ...[0,1,2].map(k => [h8*Math.cos((90 + 120*k)*DEG), h8*Math.sin((90 + 120*k)*DEG), -1/3])];
const OCT = {'+x':[1,0,0], '-x':[-1,0,0], '+y':[0,1,0], '-y':[0,-1,0], '+z':[0,0,1], '-z':[0,0,-1]};
const at = (el, dir, d) => [el, mul(unit(dir), d)];
// NH3 on a square-planar metal: one N–H in the molecular (xy) plane, the other two mirror images through it
function nh3(pN){
  const u = unit(pN), w = unit(cross([0,0,1], u)), v = cross(u, w), c = 1/3, s = Math.sqrt(8)/3, out = [['N', pN]];
  [180, 300, 60].forEach(ph => out.push(['H', add(pN, mul(add(mul(u, c), mul(add(mul(w, Math.cos(ph*DEG)), mul(v, Math.sin(ph*DEG))), s)), 1.01))]));
  return out;
}
// ethylenediamine chelate spanning octahedral vertices v1, v2 (H atoms left out for clarity); the ring is slightly twisted
function en(v1, v2, d=1.97){
  const N1 = mul(v1, d), N2 = mul(v2, d), m = mul(add(N1, N2), .5), o = unit(m), e = unit(sub(N2, N1)), n = unit(cross(v1, v2));
  const b = .7, p = .3, a = Math.sqrt(1.48**2 - (len3(sub(m, N1)) - b)**2 - p*p);
  return [['N', N1], ['C', add(add(m, mul(o, a)), add(mul(e, -b), mul(n, p)))], ['C', add(add(m, mul(o, a)), add(mul(e, b), mul(n, -p)))], ['N', N2]];
}
function len3(v){ return Math.hypot(v[0], v[1], v[2]); }
const applyM = (M, list) => list.map(([el, p]) => [el, ap(M, p)]);
const C3 = [0,0,1, 1,0,0, 0,1,0];   // (x,y,z) → (z,x,y): turns +x into +y, +y into +z, +z into +x

const M = {};

/* ---------- one stereocentre at carbon, and its relatives ---------- */
M.chfclbr = {name:'Bromochlorofluoromethane', formula:'CHFClBr',
  build:() => tree(N('C', [L('H','h'), L('F','f'), L('Cl','cl'), L('Br','br')], {id:'c'})),
  centers:[{c:'c', prio:['br','cl','f','h']}], align:['c','h','f'], view:[-1.3, 1.25]};
M.ch2clbr = {name:'Bromochloromethane', formula:'CH<sub>2</sub>ClBr',
  build:() => tree(N('C', [L('H','h1'), L('Cl','cl'), L('Br','br'), L('H','h2')], {id:'c'})),
  centers:[], align:['c','cl','br'], view:[-1.3, 1.25]};
M.ch2cl2 = {name:'Dichloromethane', formula:'CH<sub>2</sub>Cl<sub>2</sub>',
  build:() => tree(N('C', ['Cl','Cl','H','H'], {id:'c'})), centers:[]};
M.sihfclbr = {name:'Bromochlorofluorosilane', formula:'SiHFClBr',
  build:() => tree(N('Si', [L('H','h'), L('F','f'), L('Cl','cl'), L('Br','br')], {id:'c'})),
  centers:[{c:'c', prio:['br','cl','f','h']}], align:['c','h','f'], view:[-1.3, 1.25]};
M.amine = {name:'N-Methylethanamine (ethylmethylamine)', formula:'CH<sub>3</sub>NHCH<sub>2</sub>CH<sub>3</sub>',
  build:() => tree(N('N', [L('LP','lp'), L('H','h'), Me('me'), Et('et')], {id:'c'})),
  centers:[{c:'c', prio:['et','me','h','lp']}], align:['c','lp','h']};
M.phosphine = {name:'Ethylmethylpropylphosphine', formula:'P(CH<sub>3</sub>)(C<sub>2</sub>H<sub>5</sub>)(C<sub>3</sub>H<sub>7</sub>)',
  build:() => tree(N('P', [L('LP','lp'), Me('me'), Et('et'), Pr('pr')], {id:'c'})),
  centers:[{c:'c', prio:['pr','et','me','lp']}], align:['c','lp','me']};
M.sulfoxide = {name:'Ethyl methyl sulfoxide', formula:'CH<sub>3</sub>S(O)CH<sub>2</sub>CH<sub>3</sub>',
  build:() => tree(N('S', [L('LP','lp'), D('O', [], {id:'o'}), Me('me'), Et('et')], {id:'c', geom:'tet'})),
  centers:[{c:'c', prio:['o','et','me','lp']}], align:['c','lp','o']};
M.butanol = {name:'Butan-2-ol', formula:'CH<sub>3</sub>CH(OH)CH<sub>2</sub>CH<sub>3</sub>',
  build:() => tree(N('C', [L('H','h'), OH('o'), Me('c1'), Et('c3','c4')], {id:'c2'})),
  centers:[{c:'c2', prio:['o','c3','c1','h']}], align:['c2','h','o'], view:[-1.2, 1.2]};
M.propanol = {name:'Propan-2-ol', formula:'(CH<sub>3</sub>)<sub>2</sub>CHOH',
  build:() => tree(N('C', [L('H','h'), OH('o'), Me('c1'), Me('c3')], {id:'c2'})),
  centers:[], align:['c2','h','o']};
M.lactic = {name:'Lactic acid', formula:'CH<sub>3</sub>CH(OH)COOH',
  build:() => tree(N('C', [L('H','h'), OH('o'), Me('c3'), COOH('c1')], {id:'c2'})),
  centers:[{c:'c2', prio:['o','c1','c3','h']}], align:['c2','h','o']};
M.alanine = {name:'Alanine', formula:'CH<sub>3</sub>CH(NH<sub>2</sub>)COOH',
  build:() => tree(N('C', [L('H','h'), NH2('n'), Me('c3'), COOH('c1')], {id:'c2'})),
  centers:[{c:'c2', prio:['n','c1','c3','h']}], align:['c2','h','n']};
M.glycine = {name:'Glycine', formula:'H<sub>2</sub>NCH<sub>2</sub>COOH',
  build:() => tree(N('C', [N('N', ['H','H'], {id:'n', geom:'tet', rot:60}), L('H','h'), L('H','h2'), COOH('c1')], {id:'c2'})),
  centers:[], align:['c2','n','c1']};
M.glyceraldehyde = {name:'Glyceraldehyde', formula:'HOCH<sub>2</sub>CH(OH)CHO',
  build:() => tree(N('C', [L('H','h'), OH('o'), CH2OH('c3'), CHO('c1')], {id:'c2'})),
  centers:[{c:'c2', prio:['o','c1','c3','h']}], align:['c2','h','o']};

M.cysteine = {name:'Cysteine', formula:'HSCH<sub>2</sub>CH(NH<sub>2</sub>)COOH',
  build:() => tree(N('C', [L('H','h'), NH2('n'), N('C', [N('S', ['H'], {id:'s'}), 'H', 'H'], {id:'c3'}), COOH('c1')], {id:'c2'})),
  centers:[{c:'c2', prio:['n','c3','c1','h']}], align:['c2','h','n']};

/* ---------- drugs and natural products (part C). G is the rest of a larger molecule, drawn as one labelled ball ---------- */
const Grp = (lab, s) => L('G', s, {lab});
M.ibuprofen = {name:'Ibuprofen', formula:'Ar–CH(CH<sub>3</sub>)COOH, Ar = 4-isobutylphenyl',
  build:() => tree(N('C', [L('H','h'), Me('me'), COOH('c1'), Grp('Ar','ar')], {id:'c2'})),
  centers:[{c:'c2', prio:['c1','ar','me','h']}], align:['c2','h','me']};
M.albuterol = {name:'Salbutamol (albuterol)', formula:'Ar–CH(OH)CH<sub>2</sub>NHC(CH<sub>3</sub>)<sub>3</sub>',
  build:() => tree(N('C', [L('H','h'), OH('o'), Grp('Ar','ar'), N('C', [N('N', [N('C', [Me(), Me(), Me()]), 'H'], {id:'n', geom:'tet'}), 'H', 'H'], {id:'cn'})], {id:'c'})),
  centers:[{c:'c', prio:['o','cn','ar','h']}], align:['c','h','o']};
M.ldopa = {name:'DOPA (3,4-dihydroxyphenylalanine)', formula:'Ar–CH<sub>2</sub>CH(NH<sub>2</sub>)COOH',
  build:() => tree(N('C', [L('H','h'), NH2('n'), COOH('c1'), N('C', [Grp('Ar','ar'), 'H', 'H'], {id:'cb'})], {id:'c2'})),
  centers:[{c:'c2', prio:['n','c1','cb','h']}], align:['c2','h','n']};
M.penicillamine = {name:'Penicillamine', formula:'(CH<sub>3</sub>)<sub>2</sub>C(SH)CH(NH<sub>2</sub>)COOH',
  build:() => tree(N('C', [L('H','h'), NH2('n'), COOH('c1'), N('C', [N('S', ['H']), Me(), Me()], {id:'c3'})], {id:'c2'})),
  centers:[{c:'c2', prio:['n','c3','c1','h']}], align:['c2','h','n']};
M.carvone = {name:'Carvone', formula:'C<sub>10</sub>H<sub>14</sub>O (the ring is shown as two balls)',
  build:() => tree(N('C', [L('H','h'), N('C', [D('C', ['H','H']), Me()], {id:'ip'}), N('C', [Grp('C=O','r1'), 'H', 'H'], {id:'c6'}), N('C', [Grp('C=C','r2'), 'H', 'H'], {id:'c4'})], {id:'c5'})),
  centers:[{c:'c5', prio:['ip','c6','c4','h']}], align:['c5','h','ip']};

/* ---------- tautomerism (part C). taut: the C–H that moves, the carbonyl C=O it moves to ---------- */
M.acetone = {name:'Acetone (propanone)', formula:'CH<sub>3</sub>COCH<sub>3</sub>',
  build:() => tree(N('C', [D('O', [], {id:'o'}), N('C', [L('H','ha'), 'H', 'H'], {id:'ca'}), Me('cb')], {id:'c'})),
  centers:[], taut:{c:'ca', h:'ha', co:'c', o:'o'}, view:[-1.35, 1.2]};
M.methylbutanal = {name:'2-Methylbutanal', formula:'CH<sub>3</sub>CH<sub>2</sub>CH(CH<sub>3</sub>)CHO',
  build:() => tree(N('C', [L('H','ha'), N('C', [D('O', [], {id:'o'}), 'H'], {id:'c1'}), Me('me'), Et('et')], {id:'c2'})),
  centers:[{c:'c2', prio:['c1','et','me','ha']}], taut:{c:'c2', h:'ha', co:'c1', o:'o'}, align:['c2','ha','c1']};
M.thalidomide = {name:'Thalidomide', formula:'C<sub>13</sub>H<sub>10</sub>N<sub>2</sub>O<sub>4</sub> (rings shown as balls)',
  build:() => tree(N('C', [L('H','ha'), N('N', [Grp('phth.','ph')], {id:'n'}), N('C', [D('O', [], {id:'o'}), Grp('NH','rn')], {id:'c2'}), N('C', [Grp('ring','rc'), 'H', 'H'], {id:'c4'})], {id:'c3'})),
  centers:[{c:'c3', prio:['n','c2','c4','ha']}], taut:{c:'c3', h:'ha', co:'c2', o:'o'}, align:['c3','ha','n']};

/* ---------- two stereocentres: Ca (C2) on top, Cb (C3) below ---------- */
const topBr = flip => [[Me('c1'), 0], [L('H','h2'), flip ? 240 : 120], [L('Br','x2'), flip ? 120 : 240]];
const C2prio = ['x2','cb','c1','h2'], C3prioSym = ["x2'",'ca',"c1'","h2'"];
M.dibromoMeso = {name:'<i>meso</i>-2,3-Dibromobutane', formula:'CH<sub>3</sub>CHBrCHBrCH<sub>3</sub>',
  build:() => two(topBr(false), OPS.i), centers:[{c:'ca', prio:C2prio}, {c:'cb', prio:C3prioSym}], align:['ca','cb','c1']};
M.dibromoRR = {name:'2,3-Dibromobutane (chiral isomer)', formula:'CH<sub>3</sub>CHBrCHBrCH<sub>3</sub>',
  build:() => two(topBr(false), OPS.c2(30)), centers:[{c:'ca', prio:C2prio}, {c:'cb', prio:C3prioSym}], align:['ca','cb','c1']};
// 2-bromo-3-chlorobutane: methyls anti; the positions of H and halogen on each carbon set the configuration
function bromochloro(f2, f3){
  return {name:'2-Bromo-3-chlorobutane', formula:'CH<sub>3</sub>CHBrCHClCH<sub>3</sub>',
    build:() => two(topBr(f2), [[Me('c4'), 180], [L('H','h3'), f3 ? 60 : 300], [L('Cl','x3'), f3 ? 300 : 60]]),
    centers:[{c:'ca', prio:C2prio}, {c:'cb', prio:['x3','ca','c4','h3']}], align:['ca','cb','c1'], view:[-1.25, 1.35]};
}
M.bc = [bromochloro(false,false), bromochloro(false,true), bromochloro(true,false), bromochloro(true,true)];
// tartaric acid
const topTart = [[COOH('c1'), 0], [L('H','h2'), 120], [OH('o2'), 240]];
const tartPrio = [{c:'ca', prio:['o2','c1','cb','h2']}, {c:'cb', prio:["o2'","c1'",'ca',"h2'"]}];
M.tartChiral = {name:'Tartaric acid', formula:'HOOC–CH(OH)–CH(OH)–COOH', build:() => two(topTart, OPS.c2(30)), centers:tartPrio, align:['ca','cb','c1'], view:[-1.2, 1.35]};
M.tartMesoEcl = {name:'<i>meso</i>-Tartaric acid', formula:'HOOC–CH(OH)–CH(OH)–COOH', build:() => two(topTart, OPS.s), centers:tartPrio, align:['ca','cb','c1'], view:[-1.2, 1.35]};

/* ---------- no stereocentre ---------- */
function allene(a1, b1, a3, b3){
  const cc = 1.31, s = Math.sin(60*DEG), c = .5, L1 = el => el === 'Cl' ? 1.73 : 1.08;
  return {atoms:[['C',[0,0,0]], ['C',[0,0,cc]], ['C',[0,0,-cc]],
    [a1, [L1(a1)*s, 0, cc + L1(a1)*c]], [b1, [-L1(b1)*s, 0, cc + L1(b1)*c]],
    [a3, [0, L1(a3)*s, -cc - L1(a3)*c]], [b3, [0, -L1(b3)*s, -cc - L1(b3)*c]]],
    bonds:[[0,1,2],[0,2,2],[1,3,1],[1,4,1],[2,5,1],[2,6,1]], ids:{c2:0, c1:1, c3:2, a:3, b:4}};
}
M.allene13 = {name:'1,3-Dichloroallene', formula:'ClHC=C=CHCl', build:() => allene('H','Cl','Cl','H'), centers:[], align:['c1','c3','b'], view:[-1.0, 1.3]};
M.allene11 = {name:'1,1-Dichloroallene', formula:'Cl<sub>2</sub>C=C=CH<sub>2</sub>', build:() => allene('Cl','Cl','H','H'), centers:[], align:['c1','c3','a'], view:[-1.0, 1.3]};
M.h2o2 = {name:'Hydrogen peroxide', formula:'H<sub>2</sub>O<sub>2</sub>', centers:[], view:[-.6, 1.25],
  build:() => {
    const a = 1.475/2, d = .95, ang = 94.8*DEG, psi = .5*Math.acos(-Math.cos(111.5*DEG));
    const H1 = [a - d*Math.cos(ang), d*Math.sin(ang)*Math.cos(psi), d*Math.sin(ang)*Math.sin(psi)];
    return {atoms:[['O',[a,0,0]], ['O',[-a,0,0]], ['H',H1], ['H',[-H1[0], -H1[1], H1[2]]]]};
  }};
M.cisDCE = {name:'<i>cis</i>-1,2-Dichloroethene', formula:'ClHC=CHCl', centers:[], view:[-1.57, .2],
  build:() => {
    const h = 1.33/2, s = Math.sin(60*DEG);
    return {atoms:[['C',[-h,0,0]], ['C',[h,0,0]], ['Cl',[-h - .5*1.73, 0, s*1.73]], ['H',[-h - .5*1.08, 0, -s*1.08]], ['Cl',[h + .5*1.73, 0, s*1.73]], ['H',[h + .5*1.08, 0, -s*1.08]]],
      bonds:[[0,1,2],[0,2,1],[0,3,1],[1,4,1],[1,5,1]]};
  }};

/* ---------- generic shapes (step 3): X is the central atom, a–d are different groups ---------- */
const G = (atoms, extra={}) => Object.assign({atoms}, extra);
M.gPlanar = {name:'Trigonal planar X<i>abc</i>', formula:'three different groups, flat', centers:[], view:[-1.2, .55],
  build:() => G([['X',[0,0,0]], ...[0,1,2].map(k => [['La','Lb','Lc'][k], [1.6*Math.cos((90 + 120*k)*DEG), 1.6*Math.sin((90 + 120*k)*DEG), 0]])])};
M.gTet = {name:'Tetrahedral X<i>abcd</i>', formula:'four different groups', centers:[{c:0, prio:[1,2,3,4]}], align:[0,1,2], view:[-1.3, 1.25],
  build:() => G([['X',[0,0,0]], ...['Ld','La','Lb','Lc'].map((el,k) => at(el, TET[k], 1.6))])};
M.gTet2 = {name:'Tetrahedral X<i>a</i><sub>2</sub><i>bc</i>', formula:'two of the four groups the same', centers:[], align:[0,3,4], view:[-1.3, 1.25],
  build:() => G([['X',[0,0,0]], ...['La','La','Lb','Lc'].map((el,k) => at(el, TET[k], 1.6))])};
M.gPyr = {name:'Trigonal pyramidal X<i>abc</i>', formula:'three different groups and a lone pair', centers:[{c:0, prio:[2,3,4,1]}], align:[0,1,2], view:[-1.3, 1.25],
  build:() => G([['X',[0,0,0]], ['LP', mul(TET[0], .62)], ...['La','Lb','Lc'].map((el,k) => at(el, TET[k+1], 1.6))])};
M.gSq = {name:'Square planar X<i>abcd</i>', formula:'four different groups, flat', centers:[], align:[0,1,2], view:[-1.2, .55],
  build:() => G([['X',[0,0,0]], ['La',[1.6,0,0]], ['Lb',[0,1.6,0]], ['Lc',[-1.6,0,0]], ['Ld',[0,-1.6,0]]])};

/* ---------- transition-metal complexes ---------- */
M.tetMabcd = {name:'Tetrahedral [M<i>abcd</i>]', formula:'four different ligands', centers:[{c:0, prio:[1,2,3,4]}], align:[0,1,2], view:[-1.3, 1.25],
  build:() => G([['M',[0,0,0]], ...['La','Lb','Lc','Ld'].map((el,k) => at(el, TET[k], 2.0))])};
M.tetMa2bc = {name:'Tetrahedral [M<i>a</i><sub>2</sub><i>bc</i>]', formula:'two ligands the same', centers:[], align:[0,3,4], view:[-1.3, 1.25],
  build:() => G([['M',[0,0,0]], ...['La','La','Lb','Lc'].map((el,k) => at(el, TET[k], 2.0))])};
// bis-chelate M(ab)2: each chelate joins an a and a b donor across a tetrahedral edge; the second chelate is the C2 image of the first
M.tetBis = {name:'Tetrahedral [M(<i>ab</i>)<sub>2</sub>]', formula:'two unsymmetrical chelates', centers:[], align:[0,1,2], view:[-1.0, 1.2],
  build:() => {
    const s = 2/Math.sqrt(3), A = [s,s,s], B = [s,-s,-s], mid = mul(add(A, B), .5);
    const bb1 = add(mul(mid, 2), mul(sub(A, mid), .45)), bb2 = add(mul(mid, 2), mul(sub(B, mid), .45));
    const half = [['La', A], ['Lb', B], ['bb', bb1], ['bb', bb2]], R = rotM([0,1,0], Math.PI);
    const atoms = [['M',[0,0,0]], ...half, ...applyM(R, half)];
    const bonds = [[0,1,1],[0,2,1],[1,3,1],[3,4,1],[4,2,1], [0,5,1],[0,6,1],[5,7,1],[7,8,1],[8,6,1]];
    return {atoms, bonds};
  }};
M.cisplatin = {name:'<i>cis</i>-[PtCl<sub>2</sub>(NH<sub>3</sub>)<sub>2</sub>] (cisplatin)', formula:'square planar', centers:[], align:[0,1,2], view:[-1.2, .6],
  build:() => ({atoms:[['Pt',[0,0,0]], ['Cl',[2.3,0,0]], ['Cl',[0,2.3,0]], ...nh3([-2.05,0,0]), ...nh3([0,-2.05,0])]})};
M.transplatin = {name:'<i>trans</i>-[PtCl<sub>2</sub>(NH<sub>3</sub>)<sub>2</sub>] (transplatin)', formula:'square planar', centers:[], align:[0,1,3], view:[-1.2, .6],
  build:() => ({atoms:[['Pt',[0,0,0]], ['Cl',[2.3,0,0]], ['Cl',[-2.3,0,0]], ...nh3([0,2.05,0]), ...nh3([0,-2.05,0])]})};
M.sqMabcd = {name:'Square planar [M<i>abcd</i>]', formula:'four different ligands', centers:[], align:[0,1,2], view:[-1.2, .6],
  build:() => G([['M',[0,0,0]], ['La',[2,0,0]], ['Lb',[0,2,0]], ['Lc',[-2,0,0]], ['Ld',[0,-2,0]]])};
// [Co(en)3]3+: chelates on the edges (+x,−y), (+y,−z), (+z,−x), related by the C3 axis along (1,1,1). This arrangement is Δ.
M.coen3 = {name:'Δ-[Co(en)<sub>3</sub>]<sup>3+</sup>', formula:'tris(ethylenediamine)cobalt(III)', centers:[], align:[0,1,4], view:[.785, .955], c3:[1,1,1],
  build:() => {
    const ch = en(OCT['+x'], OCT['-y']);
    return {atoms:[['Co',[0,0,0]], ...ch, ...applyM(C3, ch), ...applyM(C3, applyM(C3, ch))]};
  }};
M.cisCoen2 = {name:'<i>cis</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup>', formula:'two chlorides cis', centers:[], align:[0,1,2], view:[-.5, 1.1],
  build:() => {
    const ch = en(OCT['-x'], OCT['+y']);
    return {atoms:[['Co',[0,0,0]], at('Cl', OCT['+z'], 2.25), at('Cl', OCT['+x'], 2.25), ...ch, ...applyM(rotM([1,0,1], Math.PI), ch)]};
  }};
M.transCoen2 = {name:'<i>trans</i>-[CoCl<sub>2</sub>(en)<sub>2</sub>]<sup>+</sup>', formula:'two chlorides trans', centers:[], align:[0,1,3], view:[-.5, 1.1],
  build:() => {
    const ch = en(OCT['+x'], OCT['+y']);
    return {atoms:[['Co',[0,0,0]], at('Cl', OCT['+z'], 2.25), at('Cl', OCT['-z'], 2.25), ...ch, ...applyM(OPS.i, ch)]};
  }};
M.octAllCis = {name:'all-<i>cis</i>-[M<i>a</i><sub>2</sub><i>b</i><sub>2</sub><i>c</i><sub>2</sub>]', formula:'each identical pair cis', centers:[], align:[0,1,2], view:[-.6, 1.1],
  build:() => G([['M',[0,0,0]], at('La', OCT['+x'], 2), at('La', OCT['+y'], 2), at('Lb', OCT['+z'], 2), at('Lb', OCT['-x'], 2), at('Lc', OCT['-y'], 2), at('Lc', OCT['-z'], 2)])};
M.octTransA = {name:'<i>trans</i>-<i>a</i> [M<i>a</i><sub>2</sub><i>b</i><sub>2</sub><i>c</i><sub>2</sub>]', formula:'the a ligands trans', centers:[], align:[0,3,4], view:[-.6, 1.1],
  build:() => G([['M',[0,0,0]], at('La', OCT['+z'], 2), at('La', OCT['-z'], 2), at('Lb', OCT['+x'], 2), at('Lb', OCT['+y'], 2), at('Lc', OCT['-x'], 2), at('Lc', OCT['-y'], 2)])};

return M;
})();
