/* Elbkoje – Rechenkern (läuft als Web Worker, in Node testbar)
 * Tiefengemitteltes Strömungsmodell für Flüsse und Häfen:
 *  1. Tiefe (Modell) aus Uferabstand, Pegel, Abfluss und Krümmung (Kolk außen, Gleithang innen, Rozovskii-Quergefälle)
 *  2. Hauptströmung: reibungsdominiertes Potenzialmodell  ∇·(K ∇φ) = Q,  K = h^(5/3)/n  (Manning), Massenerhaltung exakt
 *  3. Kehrwasser/Walzen: Totwasserzonen (Häfen, Buhnenfelder, Ablösungen) bekommen eine Stromfunktion ∇²ψ = −ω,
 *     angetrieben von der Scherung an der Grenze zur Hauptströmung
 *  3b. Buhnenfelder: Walzen nach Sukhodolov & Uijttewaal (2002): Seitenverhältnis Buhnenlänge/Feldlänge ≥ 0,5 → eine Walze,
 *     darunter Haupt- + gegenläufige Nebenwalze am oberstromigen Ufer; Walzengeschwindigkeit ≈ 0,3 · Strömung am Kopf;
 *     Mischungsschicht an der Kopflinie; bei Überströmung Abbau der Walzen und Durchströmung des Feldes
 *  3c. Hochwasser: Gelände (DGM) und Bewuchshöhe (DOM − DGM) → Überflutung nur mit Verbindung zum Fluss (Priority-Flood,
 *     Deiche halten), Auenströmung mit Rauheit je Bewuchs (Wiese/Acker, Gebüsch, Wald)
 *  4. Sohle: Sohlschub (Manning), Shields, Geschiebe nach Meyer-Peter/Müller mit Spiralströmung (Engelund) und
 *     Hangabtrieb (Talmon), Exner-Gleichung → Erosion (Kolk) / Ablagerung (Sandbank), dazu Schwebstoff-Verlandung
 * MODELL – KEINE PEILUNG, KEINE NAVIGATIONSHILFE.
 */
'use strict';
const G = 9.81, RHO = 1000, RHOS = 2650, SDEN = 1.65;
let S = null;
let emit = (type, data, transfer) => postMessage(Object.assign({ type }, data), transfer || []);

if (typeof self !== 'undefined' && typeof module === 'undefined') {
  self.onmessage = e => {
    const m = e.data;
    try {
      if (m.cmd === 'setup') {
        setup(m); S.gMW = m.gaugesMW || null;
        // Hochwasserspiegel HHW je Zelle (Elbe nach Kilometrierung, Mulde mit eigenem Spiegel bzw. Rückstau) – damit setzt die
        // Oberfläche die Deiche auf die richtige Höhe (an der Mulde liegt HHW höher als an der Elbe daneben)
        let hhw = null;
        if (m.hhw && S.zland) { const Hf = wseFn({ gauges: m.hhw.gauges }); if (Hf) { hhw = new Float32Array(S.N); for (let k = 0; k < S.N; k++) hhw[k] = cellH(Hf, k, m.hhw.dWM || 0); } }
        const nd = S.need ? S.need.slice() : null, fid = S.fid.slice(), fxi = S.fxi.slice(), feta = S.feta.slice();
        emit('ready', { info: S.info, need: nd, fid, fxi, feta, hhw }, (nd ? [nd.buffer] : []).concat([fid.buffer, fxi.buffer, feta.buffer], hhw ? [hhw.buffer] : []));
      }
      else if (m.cmd === 'zland') { S.zland = m.zland; if (S.gMW) buildFloodNeed(S.gMW); const nd = S.need ? S.need.slice() : null; emit('need', { need: nd }, nd ? [nd.buffer] : []); }
      else if (m.cmd === 'run') sendResult(run(m.p, true));
      else if (m.cmd === 'progn') progn(m.p, m.days, m.pRef);
    } catch (err) { emit('error', { msg: String((err && err.stack) || err) }); }
  };
}

/* ------------------------------------------------------------ Hilfen */
const clamp = (x, a, b) => x < a ? a : x > b ? b : x;

// 3×3-Mittel nur über Zellen der Maske, mehrfach angewandt (≈ Gauß)
function smoothMasked(f, mask, nx, ny, passes) {
  const N = nx * ny; let a = f, b = new Float32Array(N);
  for (let ps = 0; ps < passes; ps++) {
    for (let k = 0; k < N; k++) {
      if (!mask[k]) { b[k] = a[k]; continue; }
      const i = k % nx; let s = 0, c = 0;
      for (let dj = -1; dj <= 1; dj++) {
        const r = k + dj * nx; if (r < 0 || r >= N) continue;
        for (let di = -1; di <= 1; di++) {
          if ((i === 0 && di < 0) || (i === nx - 1 && di > 0)) continue;
          const q = r + di; if (mask[q]) { s += a[q]; c++; }
        }
      }
      b[k] = s / c;
    }
    const t = a; a = b; b = (t === f) ? new Float32Array(N) : t;
  }
  return a;
}

// Nächster Saatpunkt je Zelle (8SSEDT mit Zeilen-Rückläufen, zwei Runden). Liefert Index und Abstand² in Zellen.
function nearestSeed(seed, nx, ny) {
  const N = nx * ny, near = new Int32Array(N).fill(-1), d2 = new Float64Array(N).fill(Infinity);
  for (let k = 0; k < N; k++) if (seed[k]) { near[k] = k; d2[k] = 0; }
  const t = (k, i, j, kk) => {
    const s = near[kk]; if (s < 0) return;
    const di = (s % nx) - i, dj = ((s / nx) | 0) - j, dd = di * di + dj * dj;
    if (dd < d2[k]) { d2[k] = dd; near[k] = s; }
  };
  for (let round = 0; round < 2; round++) {
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const k = j * nx + i;
        if (i > 0) t(k, i, j, k - 1);
        if (j > 0) { t(k, i, j, k - nx); if (i > 0) t(k, i, j, k - nx - 1); if (i < nx - 1) t(k, i, j, k - nx + 1); }
      }
      for (let i = nx - 2; i >= 0; i--) { const k = j * nx + i; t(k, i, j, k + 1); }
    }
    for (let j = ny - 1; j >= 0; j--) {
      for (let i = nx - 1; i >= 0; i--) {
        const k = j * nx + i;
        if (i < nx - 1) t(k, i, j, k + 1);
        if (j < ny - 1) { t(k, i, j, k + nx); if (i < nx - 1) t(k, i, j, k + nx + 1); if (i > 0) t(k, i, j, k + nx - 1); }
      }
      for (let i = 1; i < nx; i++) { const k = j * nx + i; t(k, i, j, k - 1); }
    }
  }
  return { near, d2 };
}

// Mehrgitter-Vorkonditionierer (Aggregation 2×2, Galerkin-Grobgitter, symmetrisches Gauß-Seidel)
// sys.ci/sys.cj: Gitterkoordinaten der Unbekannten (für die Aggregation)
function mgBuild(sys) {
  const levels = [sys];
  let cur = sys;
  while (cur.n > 3000 && levels.length < 12) {
    const n = cur.n, agg = new Int32Array(n), map = new Map(), ci = [], cj = [];
    for (let a = 0; a < n; a++) {
      const I = cur.ci[a] >> 1, J = cur.cj[a] >> 1, key = J * 1048576 + I; let id = map.get(key);
      if (id === undefined) { id = ci.length; map.set(key, id); ci.push(I); cj.push(J); }
      agg[a] = id;
    }
    const m = ci.length; if (m > 0.8 * n) break;
    const diag = new Float64Array(m), nb = new Int32Array(m * 4).fill(-1), tc = new Float64Array(m * 4);
    for (let a = 0; a < n; a++) {
      const A = agg[a]; diag[A] += cur.diag[a];
      for (let q = 0; q < 4; q++) {
        const b = cur.nb[a * 4 + q]; if (b < 0) continue;
        const B = agg[b], t = cur.tc[a * 4 + q];
        if (B === A) { diag[A] -= t; continue; }
        const di = ci[B] - ci[A], dj = cj[B] - cj[A], qq = di < 0 ? 0 : di > 0 ? 1 : dj < 0 ? 2 : 3;
        nb[A * 4 + qq] = B; tc[A * 4 + qq] += t;
      }
    }
    for (let A = 0; A < m; A++) if (!(diag[A] > 0)) diag[A] = 1e-12;
    cur.agg = agg;
    cur = { n: m, diag, nb, tc, ci: Int32Array.from(ci), cj: Int32Array.from(cj) };
    levels.push(cur);
  }
  for (const L of levels) { L.x = new Float64Array(L.n); L.b = new Float64Array(L.n); L.r = new Float64Array(L.n); }
  return levels;
}
function gsSweep(L, x, b, back) {
  const { n, diag, nb, tc } = L;
  for (let s = 0; s < n; s++) {
    const a = back ? n - 1 - s : s, o = a * 4; let v = b[a];
    for (let q = 0; q < 4; q++) { const c = nb[o + q]; if (c >= 0) v += tc[o + q] * x[c]; }
    x[a] = v / diag[a];
  }
}
function vcycle(levels, l, b, x) {
  const L = levels[l]; x.fill(0);
  if (l === levels.length - 1) { for (let s = 0; s < 12; s++) { gsSweep(L, x, b, false); gsSweep(L, x, b, true); } return; }
  gsSweep(L, x, b, false); gsSweep(L, x, b, false);
  const { n, diag, nb, tc, agg } = L, C = levels[l + 1], r = L.r;
  for (let a = 0; a < n; a++) { let v = b[a] - diag[a] * x[a]; const o = a * 4; for (let q = 0; q < 4; q++) { const c = nb[o + q]; if (c >= 0) v += tc[o + q] * x[c]; } r[a] = v; }
  C.b.fill(0); for (let a = 0; a < n; a++) C.b[agg[a]] += r[a];
  const xc = new Float64Array(C.n); vcycle(levels, l + 1, C.b, xc);
  for (let a = 0; a < n; a++) x[a] += 1.6 * xc[agg[a]];
  gsSweep(L, x, b, true); gsSweep(L, x, b, true);
}

// vorkonditioniertes CG (Mehrgitter, sonst Jacobi) für ein symmetrisches 5-Punkt-System in Kompaktform
function pcg(sys, x, tol, maxit) {
  const { n, diag, nb, tc, rhs } = sys;
  const levels = sys.ci && n > 20000 ? mgBuild(sys) : null;
  const prec = (r, z) => { if (levels) vcycle(levels, 0, r, z); else for (let a = 0; a < n; a++) z[a] = r[a] / diag[a]; };
  const r = new Float64Array(n), z = new Float64Array(n), p = new Float64Array(n), Ap = new Float64Array(n);
  const mul = (v, out) => {
    for (let a = 0; a < n; a++) {
      let s = diag[a] * v[a]; const o = a * 4;
      for (let q = 0; q < 4; q++) { const b = nb[o + q]; if (b >= 0) s -= tc[o + q] * v[b]; }
      out[a] = s;
    }
  };
  mul(x, Ap);
  let bn = 0; for (let a = 0; a < n; a++) { r[a] = rhs[a] - Ap[a]; bn += rhs[a] * rhs[a]; }
  bn = Math.sqrt(bn) || 1;
  prec(r, z); let rz = 0; for (let a = 0; a < n; a++) { p[a] = z[a]; rz += r[a] * z[a]; }
  let it = 0, res = 1;
  for (; it < maxit; it++) {
    mul(p, Ap);
    let pAp = 0; for (let a = 0; a < n; a++) pAp += p[a] * Ap[a];
    if (!(pAp > 0)) break;
    const al = rz / pAp; let rn = 0;
    for (let a = 0; a < n; a++) { x[a] += al * p[a]; r[a] -= al * Ap[a]; rn += r[a] * r[a]; }
    res = Math.sqrt(rn) / bn; if (res < tol) break;
    prec(r, z); let rzn = 0; for (let a = 0; a < n; a++) rzn += r[a] * z[a];
    const be = rzn / rz; rz = rzn;
    for (let a = 0; a < n; a++) p[a] = z[a] + be * p[a];
  }
  return { it, res };
}

/* ------------------------------------------------------------ Aufbau */
// Buhnen aus der Uferform: In OSM ist das Elbufer oft mit den Buhnenfeldern gezeichnet (Sägezahn-Ufer), die Buhnen
// selbst fehlen als Linie. Schmale Landzungen (bis ~2·r breit), die vom Ufer in Elbe/Mulde ragen, werden als Buhnen
// erkannt (morphologische Öffnung des Landes) und wie OSM-Buhnen behandelt (über MW trocken, bei Hochwasser überströmt).
function detectSpits(m) {
  const { nx, ny, cs } = m, N = nx * ny, water = m.water.slice(), groyne = m.groyne.slice(), cls = m.cls.slice();
  const r = Math.max(1.5, 16 / cs);
  const W = nearestSeed(water, nx, ny), ero = new Uint8Array(N);
  for (let k = 0; k < N; k++) if (!water[k] && W.d2[k] > r * r) ero[k] = 1;
  const Eo = nearestSeed(ero, nx, ny), cand = new Uint8Array(N);
  for (let k = 0; k < N; k++) if (!water[k] && Eo.d2[k] > (r + 0.5) * (r + 0.5) && W.d2[k] <= 4 * r * r) cand[k] = 1;
  const seen = new Uint8Array(N); let nSp = 0;
  for (let k0 = 0; k0 < N; k0++) {
    if (!cand[k0] || seen[k0]) continue;
    const cells = [k0]; seen[k0] = 1;
    for (let a = 0; a < cells.length; a++) {
      const k = cells[a], i = k % nx;
      for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
        if ((i === 0 && di < 0) || (i === nx - 1 && di > 0)) continue;
        const b = k + dj * nx + di; if (b >= 0 && b < N && cand[b] && !seen[b]) { seen[b] = 1; cells.push(b); }
      }
    }
    if (cells.length < 2 || cells.length > 40) continue;
    let nRiv = 0, nOther = 0, rooted = false; const cnt = [0, 0, 0];
    for (const k of cells) {
      const i = k % nx;
      for (const b of [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k - nx, k + nx]) {
        if (b < 0 || b >= N) continue;
        if (water[b]) { if (cls[b] < 3) { nRiv++; cnt[cls[b]]++; } else nOther++; }
        else if (!cand[b]) rooted = true;
      }
    }
    if (!rooted || nRiv < 3 || nOther > 0.15 * (nRiv + nOther)) continue;
    const c = cnt[2] > cnt[1] && cnt[2] > cnt[0] ? 2 : cnt[1] > cnt[0] ? 1 : 0;
    for (const k of cells) { water[k] = 1; groyne[k] = 1; cls[k] = c; }
    nSp++;
  }
  return { water, groyne, cls, nSp };
}

function setup(m) {
  const { nx, ny, cs } = m, N = nx * ny;
  const water = m.water, groyne = m.groyne, weir = m.weir, cls = m.cls;
  S = { nx, ny, cs, N, water, groyne, weir, cls, harbors: m.harbors || [], bed: new Float32Array(N), phi: null };

  // Uferabstand (Buhnen zählen als Wasser, Rand des Gebiets ist kein Ufer)
  const land = new Uint8Array(N); for (let k = 0; k < N; k++) land[k] = water[k] ? 0 : 1;
  const L = nearestSeed(land, nx, ny);
  const edt = new Float32Array(N);
  for (let k = 0; k < N; k++) edt[k] = water[k] ? Math.max(0.5, Math.sqrt(L.d2[k]) - 0.5) * cs : 0;
  S.edt = edt;

  // Flussachsen: Tangente und Krümmung (geglättet), als Saatzellen
  const sT = new Float32Array(N * 2), sK = new Float32Array(N), seedE = new Uint8Array(N), seedM = new Uint8Array(N);
  const sCh = new Float32Array(N).fill(NaN);   // Elbe: Meter ab Linienanfang (stromab), Mulde: Meter oberhalb der Mündung
  let chE = 0;
  S.lineEnds = [];
  for (const ln of (m.lines || [])) {
    const P = ln.pts.map(q => [q[0] * cs, -q[1] * cs]);       // Meter, y = Nord
    if (P.length < 2) continue;
    // auf 10 m neu abtasten
    const R = [P[0]]; let carry = 0;
    for (let a = 1; a < P.length; a++) {
      const dx = P[a][0] - P[a - 1][0], dy = P[a][1] - P[a - 1][1], l = Math.hypot(dx, dy);
      if (l < 1e-6) continue;
      let s = 10 - carry;
      while (s <= l) { R.push([P[a - 1][0] + dx * s / l, P[a - 1][1] + dy * s / l]); s += 10; }
      carry = l - (s - 10);
    }
    if (R.length < 3) continue;
    const n = R.length, tx = new Float64Array(n), ty = new Float64Array(n);
    for (let a = 0; a < n; a++) {
      const b0 = Math.max(0, a - 1), b1 = Math.min(n - 1, a + 1);
      const dx = R[b1][0] - R[b0][0], dy = R[b1][1] - R[b0][1], l = Math.hypot(dx, dy) || 1;
      tx[a] = dx / l; ty[a] = dy / l;
    }
    const gauss = (arr, sig) => {   // sig in Punkten (à 10 m)
      const out = new Float64Array(n), w = Math.ceil(sig * 2.5);
      for (let a = 0; a < n; a++) { let s = 0, ws = 0; for (let b = Math.max(0, a - w); b <= Math.min(n - 1, a + w); b++) { const g = Math.exp(-((b - a) ** 2) / (2 * sig * sig)); s += arr[b] * g; ws += g; } out[a] = s / ws; }
      return out;
    };
    const sx = gauss(tx, 6), sy = gauss(ty, 6), K = new Float64Array(n);
    for (let a = 0; a < n; a++) { const l = Math.hypot(sx[a], sy[a]) || 1; sx[a] /= l; sy[a] /= l; }
    for (let a = 0; a < n; a++) {
      const b0 = Math.max(0, a - 1), b1 = Math.min(n - 1, a + 1);
      const cr = sx[b0] * sy[b1] - sy[b0] * sx[b1];          // sin(Δθ)
      K[a] = Math.asin(clamp(cr, -1, 1)) / ((b1 - b0) * 10 || 10);
    }
    const Ks = gauss(K, 10);
    for (let a = 0; a < n; a++) {
      const i = Math.round(R[a][0] / cs), j = Math.round(-R[a][1] / cs);
      if (i < 0 || j < 0 || i >= nx || j >= ny) continue;
      const k = j * nx + i; if (!water[k]) continue;
      (ln.river === 2 ? seedM : seedE)[k] = 1;
      sT[k * 2] = sx[a]; sT[k * 2 + 1] = sy[a]; sK[k] = Ks[a];
      sCh[k] = ln.river === 2 ? (n - 1 - a) * 10 : chE + a * 10;
    }
    S.lineEnds.push({ river: ln.river, start: [R[0][0] / cs, -R[0][1] / cs], end: [R[n - 1][0] / cs, -R[n - 1][1] / cs] });
    if (ln.river !== 2) chE += n * 10;
  }
  const FE = nearestSeed(seedE, nx, ny), FM = nearestSeed(seedM, nx, ny);
  const hasE = seedE.some(v => v), hasM = seedM.some(v => v);

  // Fluss je Zelle: Name aus OSM-Fläche, sonst nächste Achse (bis 400 m)
  const rv = new Uint8Array(N), seed = new Int32Array(N).fill(-1), offN = new Float32Array(N), seedAny = new Int32Array(N).fill(-1);
  const lim2 = (400 / cs) ** 2;
  for (let k = 0; k < N; k++) {
    if (!water[k]) continue;
    const dE = hasE ? FE.d2[k] : Infinity, dM = hasM ? FM.d2[k] : Infinity;
    seedAny[k] = dE <= dM ? FE.near[k] : FM.near[k];
    let r = cls[k];
    if (r === 0) r = Math.min(dE, dM) <= lim2 ? (dE <= dM ? 1 : 2) : 0;
    if (r === 1 && !hasE) r = hasM ? 2 : 0;
    if (r === 2 && !hasM) r = hasE ? 1 : 0;
    rv[k] = r;
    const s = r === 1 ? FE.near[k] : r === 2 ? FM.near[k] : seedAny[k];
    seed[k] = s;
    if (s >= 0) {
      const i = k % nx, j = (k / nx) | 0, si = s % nx, sj = (s / nx) | 0;
      const px = (i - si) * cs, py = -(j - sj) * cs;               // Meter, y = Nord
      offN[k] = px * -sT[s * 2 + 1] + py * sT[s * 2];             // links positiv
    }
  }
  Object.assign(S, { sT, sK, rv, seed, seedAny, offN, hasE, hasM, sCh, nearE: FE.near, nearM: FM.near, d2E: FE.d2, d2M: FM.d2 });
  // Gelände/Sohle aus dem DGM-W (m NHN, NaN = keine Daten) und Kilometrierung der Muldemündung
  S.zbed = m.zbed || null;
  const mEnd = S.lineEnds.filter(e => e.river === 2).map(e => e.end)[0];
  S.mouthCh = NaN;
  if (mEnd && hasE) { const k = Math.round(mEnd[1]) * nx + Math.round(mEnd[0]); const s0 = FE.near[k]; if (s0 >= 0) S.mouthCh = sCh[s0]; }
  S.distE = new Float32Array(N); for (let k = 0; k < N; k++) S.distE[k] = hasE ? Math.sqrt(FE.d2[k]) * cs : 1e9;

  // Hilfsabstände für die Ursachen-Erkennung
  const gr = nearestSeed(groyne, nx, ny), we = nearestSeed(weir, nx, ny);
  S.dGroyne = new Float32Array(N); S.dWeir = new Float32Array(N); S.weirNear = we.near;
  for (let k = 0; k < N; k++) { S.dGroyne[k] = Math.sqrt(gr.d2[k]) * cs; S.dWeir[k] = Math.sqrt(we.d2[k]) * cs; }

  // Zusammenhang ab den Zuflüssen
  const isB = k => { const i = k % nx, j = (k / nx) | 0; return i === 0 || j === 0 || i === nx - 1 || j === ny - 1; };
  const pick = (pt, r, filt) => {
    const out = [], R = Math.round(r / cs);
    for (let j = Math.max(0, Math.round(pt.j) - R); j <= Math.min(ny - 1, Math.round(pt.j) + R); j++)
      for (let i = Math.max(0, Math.round(pt.i) - R); i <= Math.min(nx - 1, Math.round(pt.i) + R); i++) {
        const k = j * nx + i;
        if (water[k] && !groyne[k] && isB(k) && (!filt || filt(k)) && (i - pt.i) ** 2 + (j - pt.j) ** 2 <= R * R) out.push(k);
      }
    return out;
  };
  S.inflows = (m.inflows || []).map(f => ({ river: f.river, cells: pick(f, 450, k => !f.river || rv[k] === f.river || rv[k] === 0) }))
    .filter(f => f.cells.length);
  S.outflow = [];
  for (const f of (m.outflows || [])) S.outflow.push(...pick(f, 450, k => rv[k] !== 2));
  // Ersatz, falls OSM-Achsen fehlen: Elbe rein im Osten, raus im Westen, Mulde rein im Süden
  if (!S.inflows.length || !S.outflow.length) {
    const east = [], west = [], south = [];
    for (let j = 0; j < ny; j++) { if (water[j * nx + nx - 1]) east.push(j * nx + nx - 1); if (water[j * nx]) west.push(j * nx); }
    for (let i = 0; i < nx; i++) if (water[(ny - 1) * nx + i]) south.push((ny - 1) * nx + i);
    if (!S.inflows.length) { S.inflows = []; if (east.length) S.inflows.push({ river: 1, cells: east }); if (south.length) S.inflows.push({ river: 2, cells: south }); }
    if (!S.outflow.length) S.outflow = west;
  }
  const act = new Uint8Array(N), q = [];
  for (const f of S.inflows) for (const k of f.cells) { act[k] = 1; q.push(k); }
  for (const k of S.outflow) if (!act[k]) { act[k] = 1; q.push(k); }
  while (q.length) {
    const k = q.pop(), i = k % nx;
    const nbs = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k - nx, k + nx];
    for (const b of nbs) if (b >= 0 && b < N && water[b] && !act[b]) { act[b] = 1; q.push(b); }
  }
  S.active = act;
  S.smoothMask = new Uint8Array(N); for (let k = 0; k < N; k++) S.smoothMask[k] = act[k] && !groyne[k] && !weir[k] ? 1 : 0;
  let nAct = 0; for (let k = 0; k < N; k++) nAct += act[k];
  S.border = new Uint8Array(N);       // Randstreifen (Gleichgewicht der Sohle)
  const bw = Math.max(4, Math.round(120 / cs));
  for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) if (i < bw || j < bw || i >= nx - bw || j >= ny - bw) S.border[j * nx + i] = 1;
  buildFields();
  S.zland = m.zland || null; S.veg = m.veg || null; S.need = null; S.Hmw = null; S.HmwM = null;
  if (S.zland && m.gaugesMW) buildFloodNeed(m.gaugesMW);
  S.info = { nx, ny, cs, aktiv: nAct, buhnenfelder: S.fields.length, buhnenUfer: S.fields.filter(f => f.bay).length, gelaende: !!S.need, zufluesse: S.inflows.map(f => ({ river: f.river, n: f.cells.length })), abfluss: S.outflow.length, elbeAchse: hasE, muldeAchse: hasM };
}

/* ------------------------------------------------------------ Buhnenfelder (Geometrie) */
// Jede Buhne: Kopf = Buhnenzelle mit größtem Uferabstand, Länge L = Uferabstand des Kopfes. Felder zwischen zwei
// aufeinanderfolgenden Buhnen am selben Ufer; Feldzellen liegen zwischen Ufer und Kopflinie (η = Uferabstand / L ≤ 1).
function buildFields() {
  const { nx, ny, N, cs, groyne, water, edt, rv, seed, offN, sCh } = S;
  const comp = new Int32Array(N).fill(-1), G_ = [], heads = new Uint8Array(N);
  for (let k0 = 0; k0 < N; k0++) {
    if (!groyne[k0] || comp[k0] >= 0) continue;
    const cells = [k0]; comp[k0] = 1;
    for (let a = 0; a < cells.length; a++) {
      const k = cells[a], i = k % nx;
      for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
        if ((i === 0 && di < 0) || (i === nx - 1 && di > 0)) continue;
        const b = k + dj * nx + di; if (b >= 0 && b < N && groyne[b] && comp[b] < 0) { comp[b] = 1; cells.push(b); }
      }
    }
    let head = -1, he = -1, root = -1, re = 1e9; for (const k of cells) { if (edt[k] > he) { he = edt[k]; head = k; } if (edt[k] < re) { re = edt[k]; root = k; } }
    const r = rv[head], s0 = seed[head];
    if (!(r === 1 || r === 2) || s0 < 0 || !offN[head]) continue;
    const L = he + 0.5 * cs; if (L < 12) continue;
    heads[head] = 1;
    G_.push({ r, side: offN[head] > 0 ? 1 : -1, ch: sCh[s0], L, head, root });
  }
  const groups = {};
  for (const g of G_) (groups[g.r * 10 + (g.side > 0 ? 1 : 0)] = groups[g.r * 10 + (g.side > 0 ? 1 : 0)] || []).push(g);
  const fields = [], byKey = {};
  for (const [key, arr] of Object.entries(groups)) {
    arr.sort((a, b) => a.ch - b.ch); byKey[key] = [];
    for (let n = 1; n < arr.length; n++) {
      const a = arr[n - 1], b = arr[n], gap = b.ch - a.ch, Lm = (a.L + b.L) / 2;
      if (gap < 2 * cs || gap > Math.max(5 * Lm, 320)) continue;
      if (a.r === 1 && isFinite(S.mouthCh) && b.ch > S.mouthCh - 200 && a.ch < S.mouthCh + 200) continue;   // direkt an der Muldemündung keine Walze
      const AR = Lm / gap, two = AR < 0.5, Lp = two ? Math.min(gap, 1.6 * Lm) : gap;
      const U = a.r === 1 ? a : b, Dn = a.r === 1 ? b : a;   // oberstromige / unterstromige Buhne
      const f = { id: fields.length, r: a.r, side: a.side, chA: a.ch, chB: b.ch, LA: a.L, LB: b.L, gap, AR, two, xs: 1 - Lp / gap, Lp, n: 0, hU: U.head, hD: Dn.head, rU: U.root, rD: Dn.root };
      fields.push(f); byKey[key].push(f);
    }
  }
  const fid = new Int32Array(N).fill(-1), fxi = new Float32Array(N), feta = new Float32Array(N);
  for (let k = 0; k < N; k++) {
    const r = rv[k], s0 = seed[k];
    if (!water[k] || groyne[k] || !(r === 1 || r === 2) || s0 < 0 || !offN[k]) continue;
    const L_ = byKey[r * 10 + (offN[k] > 0 ? 1 : 0)]; if (!L_ || !L_.length) continue;
    const ch = sCh[s0]; let lo = 0, hi = L_.length - 1, f = null;
    while (lo <= hi) { const m = (lo + hi) >> 1; if (L_[m].chB < ch) lo = m + 1; else if (L_[m].chA > ch) hi = m - 1; else { f = L_[m]; break; } }
    if (!f) continue;
    const t = (ch - f.chA) / f.gap, Lint = f.LA + (f.LB - f.LA) * t, eta = edt[k] / Lint;
    if (eta > 1.02) continue;
    fid[k] = f.id; fxi[k] = r === 1 ? t : 1 - t; feta[k] = Math.min(1, eta); f.n++;
  }
  // Buhnenkessel aus der Uferform: Buchten zwischen den Buhnen, die OSM als Ufer zeichnet. Schließen des Landes
  // (erst um R wachsen, dann um R schrumpfen) füllt die Buchten; was dabei Elbwasser war, ist Kessel.
  const R = Math.max(3, Math.round(64 / cs));
  const landM = new Uint8Array(N); for (let k = 0; k < N; k++) landM[k] = water[k] && !groyne[k] ? 0 : 1;   // Buhnen zählen als Ufer: die Buchten zwischen ihnen sind die Kessel
  const Ld = nearestSeed(landM, nx, ny), notDil = new Uint8Array(N);
  for (let k = 0; k < N; k++) notDil[k] = Ld.d2[k] > R * R ? 1 : 0;
  const Nd = nearestSeed(notDil, nx, ny), bay = new Uint8Array(N);
  for (let k = 0; k < N; k++) if (water[k] && !groyne[k] && rv[k] === 1 && fid[k] < 0 && seed[k] >= 0 && Nd.d2[k] > R * R) bay[k] = 1;
  const nonBay = new Uint8Array(N); for (let k = 0; k < N; k++) nonBay[k] = water[k] && !bay[k] && !groyne[k] ? 1 : 0;
  const Rg = nearestSeed(nonBay, nx, ny), seenB = new Uint8Array(N);
  for (let k0 = 0; k0 < N; k0++) {
    if (!bay[k0] || seenB[k0]) continue;
    const cells = [k0]; seenB[k0] = 1;
    for (let a = 0; a < cells.length; a++) { const k = cells[a], i = k % nx; for (const b of [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k - nx, k + nx]) if (b >= 0 && b < N && bay[b] && !seenB[b]) { seenB[b] = 1; cells.push(b); } }
    // Buhnenkessel sind klein: höchstens ~5000 m², 45 m tief, 250 m lang – größere Buchten (Mündungstrichter, Altarme,
    // Hafeneinfahrten) sind keine Buhnenfelder und bekommen keine künstliche Walze
    if (cells.length < 4 || cells.length * cs * cs > 5000) continue;
    let c0 = Infinity, c1 = -Infinity, Lm = 0, sd = 0;
    for (const k of cells) { const c = sCh[seed[k]]; if (c < c0) c0 = c; if (c > c1) c1 = c; if (edt[k] > Lm) Lm = edt[k]; sd += offN[k] > 0 ? 1 : -1; }
    const gap = Math.max(cs, c1 - c0); Lm = Math.max(cs, Lm);
    if (Lm > 45 || gap > 250) continue;
    // Muldemündung: dort mischen sich zwei Ströme, keine Buhnenwalze ansetzen
    if (isFinite(S.mouthCh) && c1 > S.mouthCh - 300 && c0 < S.mouthCh + 300) continue;
    const AR = Lm / gap, two = AR < 0.5, Lp = two ? Math.min(gap, 1.6 * Lm) : gap;
    const f = { id: fields.length, r: 1, side: sd >= 0 ? 1 : -1, chA: c0, chB: c1, LA: Lm, LB: Lm, gap, AR, two, xs: 1 - Lp / gap, Lp, n: 0, bay: true };
    let bU = [1e9, -1], bD = [-1e9, -1], bRU = [1e9, -1], bRD = [-1e9, -1];
    for (const k of cells) {
      const xi = (sCh[seed[k]] - c0) / gap, dr = Math.sqrt(Rg.d2[k]) * cs, eta = Math.min(1, edt[k] / Math.max(1, edt[k] + dr));
      fid[k] = f.id; fxi[k] = xi; feta[k] = eta; f.n++;
      if (xi - eta < bU[0]) bU = [xi - eta, k]; if (xi + eta > bD[0]) bD = [xi + eta, k];
      if (xi + eta < bRU[0]) bRU = [xi + eta, k]; if (xi - eta > bRD[0]) bRD = [xi - eta, k];
    }
    f.hU = bU[1]; f.hD = bD[1]; f.rU = bRU[1]; f.rD = bRD[1];
    fields.push(f);
  }
  const H = nearestSeed(heads, nx, ny), dHead = new Float32Array(N);
  for (let k = 0; k < N; k++) dHead[k] = Math.sqrt(H.d2[k]) * cs;
  Object.assign(S, { fields, fid, fxi, feta, dHead, groyneList: G_ });
}

/* ------------------------------------------------------------ Hochwasser: Überflutungs-Schwelle */
// Wasserspiegel je Zelle: Elbe linear zwischen den Pegeln nach Kilometrierung, Mulde = Elbe an der Mündung + Gefälle
function cellH(Hf, k, dWM) {
  const HE = S.nearE[k] >= 0 ? Hf(S.sCh[S.nearE[k]]) : NaN;
  if (!(S.hasM && S.nearM[k] >= 0 && isFinite(S.mouthCh))) return HE;
  // Mulde: eigener Spiegel (MW-Spiegel + Anstieg aus dem Mulde-Abfluss) oder Rückstau der Elbe – der höhere gilt
  const d = S.sCh[S.nearM[k]], back = Hf(S.mouthCh) + 0.0001 * d;
  const HM = S.HmwM ? Math.max(back, S.HmwM[k] + (dWM || 0)) : Hf(S.mouthCh) + 0.0003 * d + (dWM || 0);
  if (!isFinite(HE)) return HM;
  // Übergang zwischen beiden Flüssen nach Abstand gewichtet (keine Kante im Wasserspiegel)
  const wE = 1 / (S.d2E[k] + 1), wM = 1 / (S.d2M[k] + 1);
  return (wE * HE + wM * HM) / (wE + wM);
}
// need[k] = Anstieg über Mittelwasser (m), ab dem Zelle k mit dem Fluss verbunden unter Wasser steht.
// Priority-Flood (Barnes 2014) ab den Flusszellen: Deiche und Geländerücken halten, abgeschlossene Senken laufen erst
// voll, wenn der Spiegel ihren Rand übersteigt.
function buildFloodNeed(gMW) {
  const { N, nx, water, active, zland } = S, H0 = wseFn({ gauges: gMW }); if (!H0) return;
  const HmwM = new Float32Array(N); if (S.hasM && isFinite(S.mouthCh)) for (let k = 0; k < N; k++) HmwM[k] = S.nearM[k] >= 0 ? H0(S.mouthCh) + 0.0003 * S.sCh[S.nearM[k]] : NaN;
  S.HmwM = null; const Hmw = new Float32Array(N); for (let k = 0; k < N; k++) Hmw[k] = cellH(H0, k, 0);
  S.HmwM = HmwM;
  const need = new Float32Array(N).fill(Infinity);
  // Binärheap über (Wert, Zelle)
  let hv = new Float32Array(1 << 16), hk = new Int32Array(1 << 16), hn = 0;
  const push = (v, k) => {
    if (hn === hv.length) { const a = new Float32Array(hn * 2), b = new Int32Array(hn * 2); a.set(hv); b.set(hk); hv = a; hk = b; }
    let i = hn++; while (i > 0) { const pa = (i - 1) >> 1; if (hv[pa] <= v) break; hv[i] = hv[pa]; hk[i] = hk[pa]; i = pa; } hv[i] = v; hk[i] = k;
  };
  const pop = () => {
    const k = hk[0], v = hv[0], lv = hv[--hn], lk = hk[hn]; let i = 0;
    while (true) { let c = 2 * i + 1; if (c >= hn) break; if (c + 1 < hn && hv[c + 1] < hv[c]) c++; if (hv[c] >= lv) break; hv[i] = hv[c]; hk[i] = hk[c]; i = c; }
    hv[i] = lv; hk[i] = lk; return k;
  };
  // Höhe über MW-Spiegel; für die Weitergabe zusätzlich 3×3-Maximum: schließt Lücken bis ~2 Zellen (Gräben und
  // Durchlässe durch Deiche haben in Wirklichkeit Siele/Schieber, Brücken fehlen im DGM)
  const eRaw = new Float32Array(N), ny_ = S.ny;
  for (let k = 0; k < N; k++) { const z = zland[k]; eRaw[k] = water[k] && active[k] ? -10 : isFinite(z) && isFinite(Hmw[k]) ? z - Hmw[k] : (water[k] ? -10 : 99); }
  // Gebietsrand: jenseits des Rechengebiets kennt das Modell weder Gelände noch Deiche. Über den Randstreifen liefe das
  // Hochwasser sonst hinter die Deiche (der Deichring schließt ja erst außerhalb). Der 2 Zellen breite Rand an Land leitet
  // deshalb kein Wasser weiter – Flächen dahinter werden nur über das Innere des Gebiets erreicht.
  for (let j = 0; j < ny_; j++) for (let i = 0; i < nx; i++) {
    if (!(i < 2 || j < 2 || i >= nx - 2 || j >= ny_ - 2)) continue; const k = j * nx + i;
    if (eRaw[k] > -10) eRaw[k] = 99;
  }
  const eEff = new Float32Array(N);
  for (let j = 0; j < ny_; j++) for (let i = 0; i < nx; i++) {
    const k = j * nx + i; if (eRaw[k] <= -10) { eEff[k] = -10; continue; }
    let m = eRaw[k];
    for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) { const a = i + di, b = j + dj; if (a < 0 || b < 0 || a >= nx || b >= ny_) continue; const v = eRaw[b * nx + a]; if (v > m && v < 50) m = v; }
    eEff[k] = m;
  }
  const pass = new Float32Array(N).fill(Infinity);
  for (let k = 0; k < N; k++) if (water[k] && active[k]) { need[k] = -10; pass[k] = -10; push(-10, k); }
  const done = new Uint8Array(N);
  while (hn) {
    const k = pop(); if (done[k]) continue; done[k] = 1;
    const i = k % nx, nb = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k - nx, k + nx];
    for (const b of nb) {
      if (b < 0 || b >= N || done[b] || pass[b] < Infinity) continue;
      need[b] = Math.max(eRaw[b], pass[k]);
      pass[b] = Math.max(eEff[b], pass[k]); push(pass[b], b);
    }
  }
  S.need = need; S.Hmw = Hmw;
  // für die Flutung je Szenario in absoluten Höhen: Weitergabe-Höhe (3×3-Maximum wie oben) und gesperrter Rand
  const zEff = new Float32Array(N);
  for (let k = 0; k < N; k++) zEff[k] = eEff[k] <= -10 ? -1e9 : eEff[k] >= 50 ? 1e9 : eEff[k] + Hmw[k];
  S.zEff = zEff;
}

// Flutung je Szenario: Das Wasser läuft von den Flusszellen aus über Land, solange sein Spiegel über dem Gelände liegt.
// Der Spiegel einer Fläche ist der ihres Zulaufs (Zelle, über die das Wasser kam), höchstens aber der Flussspiegel vor
// Ort. So füllt sich ein Polder nur, wenn das Wasser seinen Deich am Zulauf tatsächlich übersteigt – ein Polder an der
// Mulde läuft nicht voll, nur weil die Elbe an anderer Stelle 5 m gestiegen ist.
function floodFill(Hc, src) {
  const { N, nx, zland, zEff } = S, L = new Float32Array(N).fill(-Infinity);
  let hv = new Float32Array(1 << 16), hk = new Int32Array(1 << 16), hn = 0;
  const push = (v, k) => {   // Max-Heap
    if (hn === hv.length) { const a = new Float32Array(hn * 2), b = new Int32Array(hn * 2); a.set(hv); b.set(hk); hv = a; hk = b; }
    let i = hn++; while (i > 0) { const pa = (i - 1) >> 1; if (hv[pa] >= v) break; hv[i] = hv[pa]; hk[i] = hk[pa]; i = pa; } hv[i] = v; hk[i] = k;
  };
  const pop = () => {
    const k = hk[0], lv = hv[--hn], lk = hk[hn]; let i = 0;
    while (true) { let c = 2 * i + 1; if (c >= hn) break; if (c + 1 < hn && hv[c + 1] > hv[c]) c++; if (hv[c] <= lv) break; hv[i] = hv[c]; hk[i] = hk[c]; i = c; }
    hv[i] = lv; hk[i] = lk; return k;
  };
  for (let k = 0; k < N; k++) if (src[k] && isFinite(Hc[k])) { L[k] = Hc[k]; push(Hc[k], k); }
  const done = new Uint8Array(N);
  while (hn) {
    const k = pop(); if (done[k]) continue; done[k] = 1;
    const lk = L[k]; if (!(lk > zEff[k]) && !src[k]) continue;   // reicht nur zum Benetzen, nicht zum Weiterleiten
    const i = k % nx, nb = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k - nx, k + nx];
    for (const b of nb) {
      if (b < 0 || b >= N || done[b] || src[b]) continue;
      const lb = Math.min(lk, isFinite(Hc[b]) ? Hc[b] + 0.05 : lk);
      if (!(lb > zland[b]) && !(lb > zEff[b])) continue;
      if (lb > L[b]) { L[b] = lb; push(lb, b); }
    }
  }
  return L;
}

/* ------------------------------------------------------------ Tiefe */
function depth(p) {
  const { N, water, groyne, weir, rv, edt, seed, offN, sK, active, bed, distE } = S;
  const h = new Float32Array(N), nM = new Float32Array(N), d50 = new Float32Array(N);
  const dW = p.dW;                              // Wasserstand gegenüber MW in m
  const qm = Math.max(1, p.QM) / 75;
  for (let k = 0; k < N; k++) {
    if (!water[k] || !active[k]) continue;
    let hh, n = 0.026, d = p.d50E;
    const r = rv[k], s = seed[k];
    if (groyne[k]) {
      const sub = dW - p.crest;                 // Überströmung der Buhne
      hh = sub > 0.05 ? sub : 0; n = 0.06; d = p.d50E;
    } else if (weir[k]) {
      hh = Math.max(0.3, p.wehrH * Math.pow(qm, 0.6)); n = 0.03; d = p.d50M;
    } else if (r === 1 || r === 2) {
      let Dc;
      if (r === 1) { Dc = p.elbeD + dW; n = p.nE; d = p.d50E; }
      else {
        Dc = p.muldeD * Math.pow(qm, 0.35) + (p.dWM || 0) + Math.max(0, dW) * Math.exp(-distE[k] / 1500); n = p.nM; d = p.d50M;
      }
      const B = s >= 0 ? Math.max(edt[s], S.cs) : 40;
      const rr = Math.min(1, edt[k] / B);
      const shape = 0.1 + 0.9 * Math.pow(Math.sin(rr * Math.PI / 2), 0.8);
      const bend = s >= 0 ? clamp(Math.exp(-p.bendA * sK[s] * offN[k]), 0.4, 1.9) : 1;
      hh = Dc * shape * bend;
    } else if (r >= 3) {
      const hb = S.harbors[r - 3] || {}, Dh = (hb.d != null ? hb.d : p.hafenD) + dW;
      hh = Dh * Math.min(1, 0.35 + edt[k] / 20); n = 0.025; d = 0.25;
    } else {
      hh = (p.altD + dW) * Math.min(1, 0.2 + edt[k] / 40); n = 0.03; d = 0.4;
    }
    h[k] = hh; nM[k] = n; d50[k] = d / 1000;
  }
  const base = smoothMasked(h, S.smoothMask, S.nx, S.ny, 2);
  // Buhnenfelder: eigenes Querprofil (flach am Ufer, tiefer zur Kopflinie), Feinsediment im Walzenzentrum und in der
  // Nebenwalze, Kolk am Buhnenkopf
  const { fid, fxi, feta, fields, dHead } = S;
  for (let k = 0; k < N; k++) {
    if (!water[k] || !active[k] || groyne[k] || weir[k]) continue;
    if (fid[k] >= 0) {
      const f = fields[fid[k]], xi = fxi[k], eta = feta[k];
      let hm = p.fieldD * (0.12 + 0.88 * Math.pow(eta, 0.8));
      if (xi >= f.xs) { const xp = (xi - f.xs) / Math.max(0.05, 1 - f.xs); hm -= p.fieldDep * Math.exp(-((xp - 0.55) ** 2) / 0.05 - ((eta - 0.5) ** 2) / 0.06); }
      else { const x2 = xi / Math.max(0.05, f.xs); hm -= 1.3 * p.fieldDep * Math.exp(-((x2 - 0.5) ** 2) / 0.08 - ((eta - 0.3) ** 2) / 0.08); }
      base[k] = Math.max(0, hm + dW);
    }
    if (dHead[k] < 60 && (rv[k] === 1 || rv[k] === 2)) base[k] += p.headScour * Math.exp(-dHead[k] / 14) * (fid[k] >= 0 ? 0.6 : 1);
  }
  const zb = S.zbed, needW = !!(zb || S.need), wse = needW ? new Float32Array(N).fill(NaN) : null;
  const elbeH = needW ? wseFn(p) : null;
  const dry = new Uint8Array(N), flood = new Uint8Array(N), act = new Uint8Array(N);
  for (let k = 0; k < N; k++) {
    if (!water[k] || !active[k]) { h[k] = 0; continue; }
    let hh = (groyne[k] || weir[k] ? h[k] : base[k]) - bed[k];
    if (zb && elbeH) {
      let H = NaN;
      if (rv[k] === 2 && S.nearM[k] >= 0 && isFinite(S.mouthCh)) {
        // Mulde: Rückstau der Elbe (fast waagerecht) oder eigener Spiegel (MW-Spiegel + Anstieg aus dem Muldeabfluss) –
        // der höhere gilt. Früher wurden beide addiert (Elbe-Hochwasser an der Mündung + Muldegefälle + Muldeanstieg),
        // das lag bei HHW über 2 m zu hoch und ließ die Mulde über ihre Deiche laufen.
        const sM = S.sCh[S.nearM[k]], back = elbeH(S.mouthCh) + 0.0001 * sM;
        const own = (S.HmwM && isFinite(S.HmwM[k]) ? S.HmwM[k] : elbeH(S.mouthCh) - (p.dW || 0) + (p.muldeSlope || 0.0003) * sM) + (p.dWM || 0);
        H = Math.max(back, own);
      }
      else if (S.nearE[k] >= 0) H = elbeH(S.sCh[S.nearE[k]]);
      wse[k] = H;
      if (isFinite(zb[k]) && isFinite(H)) hh = H - zb[k] - bed[k];      // gemessene Sohle statt Modell
    }
    h[k] = hh > p.hmin ? hh : 0;
    act[k] = 1;
    if (groyne[k]) { if (!(h[k] > 0)) dry[k] = 3; }
    else if (!(h[k] > 0) && (rv[k] === 1 || rv[k] === 2)) dry[k] = fid[k] >= 0 ? 2 : 1;
  }
  // Hochwasser: Gelände unter dem Wasserspiegel und mit dem Fluss verbunden
  let nFl = 0;
  if (S.need) {
    const NV = [p.nWiese, p.nStrauch, p.nGebuesch, p.nWald], zl = S.zland, veg = S.veg;
    // Spiegel je Zelle; Quellen sind die Flusszellen mit ihrem Spiegel
    const Hc = new Float32Array(N), src = new Uint8Array(N);
    let anyNeed = false;
    for (let k = 0; k < N; k++) {
      if (act[k]) { src[k] = 1; Hc[k] = isFinite(wse && wse[k]) ? wse[k] : (elbeH ? cellH(elbeH, k, p.dWM) : S.Hmw[k] + dW); continue; }
      Hc[k] = elbeH ? cellH(elbeH, k, p.dWM) : S.Hmw[k] + dW;
      if (S.need[k] < Hc[k] - S.Hmw[k] - 0.02) anyNeed = true;
    }
    const Lf = anyNeed && S.zEff ? floodFill(Hc, src) : null;
    for (let k = 0; k < N; k++) {
      if (act[k] || !Lf) continue;
      const H = Lf[k];
      if (!isFinite(H) || !isFinite(zl[k])) continue;
      {
        const hh = H - zl[k]; if (!(hh > p.hmin)) continue;
        const vc = veg ? Math.min(3, veg[k]) : 0;
        h[k] = hh; nM[k] = NV[vc]; d50[k] = 0.0003; flood[k] = 1; act[k] = 1; wse[k] = H; nFl++;
      }
    }
  }
  return { h, nM, d50, wse, dry, flood, act, nFl };
}

// Wasserspiegel der Elbe (m NHN) entlang der Achse, linear zwischen den Pegeln (p.gauges: [{i, j, H}])
function wseFn(p) {
  const g = (p.gauges || []).map(q => { const k = Math.round(q.j) * S.nx + Math.round(q.i), s0 = k >= 0 && k < S.N ? S.nearE[k] : -1; return { s: s0 >= 0 ? S.sCh[s0] : NaN, H: q.H }; })
    .filter(q => isFinite(q.s) && isFinite(q.H)).sort((a, b) => a.s - b.s);
  if (!g.length) return null;
  if (g.length === 1 || g[g.length - 1].s - g[0].s < 200) { const q = g[0]; return s => q.H - 0.00025 * (s - q.s); }
  const a = g[0], b = g[g.length - 1], sl = (b.H - a.H) / (b.s - a.s);
  return s => a.H + sl * (s - a.s);
}

/* ------------------------------------------------------------ Hauptströmung */
function buildSys(nx, ny, T, src, dir) {
  const N = nx * ny, reach = new Uint8Array(N), q = [];
  for (let k = 0; k < N; k++) if (dir[k] && T[k] > 0) { reach[k] = 1; q.push(k); }
  while (q.length) {
    const k = q.pop(), i = k % nx;
    const nbs = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k >= nx ? k - nx : -1, k + nx < N ? k + nx : -1];
    for (const b of nbs) if (b >= 0 && !reach[b] && T[b] > 0) { reach[b] = 1; q.push(b); }
  }
  const id = new Int32Array(N).fill(-1); let n = 0;
  for (let k = 0; k < N; k++) if (reach[k] && !dir[k]) id[k] = n++;
  const diag = new Float64Array(n), nb = new Int32Array(n * 4).fill(-1), tc = new Float64Array(n * 4), rhs = new Float64Array(n), cell = new Int32Array(n), ci = new Int32Array(n), cj = new Int32Array(n);
  for (let k = 0; k < N; k++) {
    const a = id[k]; if (a < 0) continue;
    cell[a] = k; rhs[a] = src[k]; ci[a] = k % nx; cj[a] = (k / nx) | 0;
    const i = k % nx, nbs = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k >= nx ? k - nx : -1, k + nx < N ? k + nx : -1];
    for (let qq = 0; qq < 4; qq++) {
      const b = nbs[qq]; if (b < 0 || !reach[b]) continue;
      const tf = 2 * T[k] * T[b] / (T[k] + T[b]); if (!(tf > 0)) continue;
      diag[a] += tf;
      if (id[b] >= 0) { nb[a * 4 + qq] = id[b]; tc[a * 4 + qq] = tf; }
    }
    if (diag[a] <= 0) diag[a] = 1e-12;
  }
  return { n, id, reach, diag, nb, tc, rhs, cell, ci, cj };
}

function solveFlow(h, nM, p, D) {
  const { nx, ny, N, cs } = S, active = D && D.act ? D.act : S.active;
  const T = new Float64Array(N), src = new Float64Array(N), dir = new Uint8Array(N), srcM = new Float64Array(N);
  for (let k = 0; k < N; k++) if (h[k] > 0 && active[k]) T[k] = Math.pow(h[k], 5 / 3) / nM[k];
  let nDir = 0;
  for (const k of S.outflow) if (T[k] > 0) { dir[k] = 1; nDir++; }
  // Hochwasser: überflutete Randzellen der Aue gehören zum nächsten Zu- bzw. Abfluss (bis 8 km)
  let inflows = S.inflows;
  if (D && D.nFl) {
    const cen = cells => { let a = 0, b = 0; for (const k of cells) { a += k % nx; b += (k / nx) | 0; } return [a / cells.length, b / cells.length]; };
    const sets = inflows.map(f => ({ c: cen(f.cells), add: [] })), oc = S.outflow.length ? cen(S.outflow) : null, lim = 8000 / cs;
    for (let k = 0; k < N; k++) {
      if (!D.flood[k] || !(T[k] > 0)) continue;
      const i = k % nx, j = (k / nx) | 0; if (!(i === 0 || j === 0 || i === nx - 1 || j === ny - 1)) continue;
      let best = -2, bd = lim;
      sets.forEach((s_, n) => { const d = Math.hypot(s_.c[0] - i, s_.c[1] - j); if (d < bd) { bd = d; best = n; } });
      if (oc) { const d = Math.hypot(oc[0] - i, oc[1] - j); if (d < bd) { bd = d; best = -1; } }
      if (best === -1) { dir[k] = 1; nDir++; } else if (best >= 0) sets[best].add.push(k);
    }
    inflows = inflows.map((f, n) => ({ river: f.river, cells: f.cells.concat(sets[n].add) }));
  }
  if (!nDir) {   // Abfluss-Zellen trocken (z. B. Gelände aus DGM-W): nasse Randzellen außerhalb der Zuflüsse nehmen
    const inf = new Uint8Array(N); for (const f of inflows) for (const k of f.cells) inf[k] = 1;
    for (let k = 0; k < N; k++) { const i = k % nx, j = (k / nx) | 0; if (T[k] > 0 && !inf[k] && S.rv[k] !== 2 && (i === 0 || j === 0 || i === nx - 1 || j === ny - 1)) { dir[k] = 1; nDir++; } }
  }
  for (const f of inflows) {
    const Q = f.river === 2 ? p.QM : p.QE; let ts = 0;
    for (const k of f.cells) ts += T[k];
    if (ts > 0) for (const k of f.cells) { src[k] += Q * T[k] / ts; if (f.river === 2) srcM[k] += Q * T[k] / ts; }
  }
  const sys = buildSys(nx, ny, T, src, dir);
  const x = new Float64Array(sys.n);
  let it0 = 0;
  if (S.phi && S.phi.length === N) {
    for (let a = 0; a < sys.n; a++) { const v = S.phi[sys.cell[a]]; x[a] = isFinite(v) ? v : 0; }
  } else {
    // Grobgitter (Faktor 4) als Startwert
    const f = 4, cx = Math.ceil(nx / f), cy = Math.ceil(ny / f), CN = cx * cy;
    const Tc = new Float64Array(CN), Sc = new Float64Array(CN), Dc = new Uint8Array(CN);
    for (let k = 0; k < N; k++) {
      const c = Math.floor(((k / nx) | 0) / f) * cx + Math.floor((k % nx) / f);
      Tc[c] += T[k] / (f * f); Sc[c] += src[k]; if (dir[k]) Dc[c] = 1;
    }
    const cs_ = buildSys(cx, cy, Tc, Sc, Dc), xc = new Float64Array(cs_.n);
    it0 = pcg(cs_, xc, 1e-8, 20000).it;
    for (let a = 0; a < sys.n; a++) {
      const k = sys.cell[a], c = Math.floor(((k / nx) | 0) / f) * cx + Math.floor((k % nx) / f), b = cs_.id[c];
      x[a] = b >= 0 ? xc[b] : 0;
    }
  }
  const tq = Date.now(), st = pcg(sys, x, p.tol || 1e-7, p.maxit || 8000);
  const phi = new Float64Array(N).fill(NaN);
  for (let k = 0; k < N; k++) if (dir[k]) phi[k] = 0;
  for (let a = 0; a < sys.n; a++) phi[sys.cell[a]] = x[a];
  S.phi = phi;
  // Geschwindigkeit aus Flächenflüssen
  const u = new Float32Array(N), v = new Float32Array(N), wet = new Uint8Array(N), fE = new Float32Array(N), fS = new Float32Array(N);
  S.flux = { fE, fS, src, srcM };
  const fl = (k, b, sg) => (T[b] > 0 && isFinite(phi[b])) ? sg * 2 * T[k] * T[b] / (T[k] + T[b]) * (phi[k] - phi[b]) : 0;
  for (let k = 0; k < N; k++) {
    if (!(T[k] > 0) || !isFinite(phi[k])) continue;
    wet[k] = 1;
    const i = k % nx, j = (k / nx) | 0;
    const Fw = i > 0 ? fl(k, k - 1, -1) : 0;
    const Fe = i < nx - 1 ? fl(k, k + 1, 1) : 0;
    const Fs = j < ny - 1 ? fl(k, k + nx, -1) : 0;          // nach Norden über die Südkante
    const Fn = j > 0 ? fl(k, k - nx, 1) : 0;
    fE[k] = Fe; fS[k] = -Fs;
    const hc = h[k] * cs;
    let ux = (Fw + Fe) / (2 * hc), vy = (Fs + Fn) / (2 * hc);
    if (i === 0 || i === nx - 1) ux *= 2;
    if (j === 0 || j === ny - 1) vy *= 2;
    // Plausibilitätsgrenze: in sehr flachen Zellen (Aue, Ufer) höchstens Froude 1,3
    const sp = Math.hypot(ux, vy), cap = 1.3 * Math.sqrt(9.81 * Math.max(h[k], 0.02));
    if (sp > cap) { ux *= cap / sp; vy *= cap / sp; }
    u[k] = ux; v[k] = vy;
  }
  return { u, v, wet, it: st.it + it0, res: st.res };
}

/* ------------------------------------------------------------ Mischung Elbe/Mulde */
// Anteil Muldewasser c (0 = Elbe, 1 = Mulde): stationäre Advektion (Upwind über die Flächenflüsse) + Quervermischung
// ε ≈ 0,6·h·u* (u* ≈ 0,06·u), in Kehrwassern stark erhöht. Gelöst mit wechselnden Gauß-Seidel-Durchläufen.
function tracer(h, u, v, wet, zone, p) {
  const { nx, N } = S, { fE, fS, src, srcM } = S.flux;
  const c = new Float32Array(N), W = wetList(wet), n = W.length;
  const nbI = new Int32Array(n * 4).fill(-1), wIn = new Float32Array(n * 4), wK = new Float32Array(n * 4), sM = new Float32Array(n), sT = new Float32Array(n);
  const id = new Int32Array(N).fill(-1); for (let a = 0; a < n; a++) id[W[a]] = a;
  const K = (k, b) => { const hh = 0.5 * (h[k] + h[b]), uu = Math.max(0.05, 0.5 * (Math.hypot(u[k], v[k]) + Math.hypot(u[b], v[b]))); return (p.mixK || 1.5) * 0.036 * uu * hh * hh * ((zone[k] || zone[b]) ? 30 : 1); };
  for (let a = 0; a < n; a++) {
    const k = W[a], i = k % nx;
    const nb = [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k - nx, k + nx];
    const fin = [i > 0 ? fE[k - 1] : 0, -fE[k], k - nx >= 0 ? fS[k - nx] : 0, -fS[k]];
    for (let q = 0; q < 4; q++) { const b = nb[q]; if (b < 0 || b >= N || id[b] < 0) continue; nbI[a * 4 + q] = id[b]; wIn[a * 4 + q] = Math.max(0, fin[q]); wK[a * 4 + q] = K(k, b); }
    sM[a] = srcM[k]; sT[a] = src[k];
    c[k] = S.rv[k] === 2 ? 1 : 0;
  }
  const cc = new Float32Array(n); for (let a = 0; a < n; a++) cc[a] = c[W[a]];
  const it = p.mixIt || 240;
  for (let s = 0; s < it; s++) {
    const fw = s % 2 === 0;
    for (let t = 0; t < n; t++) {
      const a = fw ? t : n - 1 - t; let num = sM[a], den = sT[a];
      for (let q = 0; q < 4; q++) { const b = nbI[a * 4 + q]; if (b < 0) continue; const w = wIn[a * 4 + q] + wK[a * 4 + q]; num += w * cc[b]; den += w; }
      if (den > 0) cc[a] = num / den;
    }
  }
  for (let a = 0; a < n; a++) c[W[a]] = Math.min(1, Math.max(0, cc[a]));
  return c;
}

/* ------------------------------------------------------------ Kehrwasser */
function eddies(h, u, v, wet, p, excl) {
  const { nx, ny, N, cs, seed, seedAny, groyne, rv } = S;
  const spd = new Float32Array(N);
  for (let k = 0; k < N; k++) spd[k] = Math.hypot(u[k], v[k]);
  const Uref = k => { const s = seed[k] >= 0 && wet[seed[k]] ? seed[k] : seedAny[k]; return Math.max(0.05, s >= 0 ? spd[s] : 0.3); };
  const dead = new Uint8Array(N);
  for (let k = 0; k < N; k++) if (wet[k] && !(excl && excl[k]) && spd[k] < p.deadFrac * Uref(k)) dead[k] = 1;
  const comp = new Int32Array(N).fill(-1), comps = [];
  const nb4 = k => { const i = k % nx; return [i > 0 ? k - 1 : -1, i < nx - 1 ? k + 1 : -1, k >= nx ? k - nx : -1, k + nx < N ? k + nx : -1]; };
  for (let k0 = 0; k0 < N; k0++) {
    if (!dead[k0] || comp[k0] >= 0) continue;
    const id = comps.length, cells = [k0]; comp[k0] = id;
    for (let a = 0; a < cells.length; a++) for (const b of nb4(cells[a])) if (b >= 0 && dead[b] && comp[b] < 0) { comp[b] = id; cells.push(b); }
    comps.push({ cells });
  }
  const psiSrc = new Float64Array(N), inZone = new Uint8Array(N), dInt = new Float32Array(N).fill(1e9);
  const zones = [];
  for (const c of comps) {
    if (c.cells.length < 6) continue;
    const intf = []; let fx = 0, fy = 0, us = 0, nI = 0, gx = 0, gy = 0;
    for (const k of c.cells) {
      let isI = false;
      for (const b of nb4(k)) {
        if (b < 0 || !wet[b] || dead[b]) continue;
        const ur = Uref(b);
        isI = true; fx += u[b]; fy += v[b]; us += Math.max(spd[b], 0.5 * ur); nI++;
        gx += (k % nx) - (b % nx); gy += -(((k / nx) | 0) - ((b / nx) | 0));       // zeigt in die Zone (y = Nord)
      }
      if (isI) intf.push(k);
    }
    if (!intf.length) continue;
    const Uint = us / nI, cr = fx * gy - fy * gx, sgn = cr > 0 ? 1 : -1;     // Zone links der Strömung → gegen den Uhrzeigersinn (ω > 0)
    const Lc = clamp(0.7 * intf.length * cs, 2 * cs, 250);
    // Abstand zur Grenzfläche (BFS in der Zone)
    const qd = intf.slice(); for (const k of intf) dInt[k] = 0.5 * cs;
    for (let a = 0; a < qd.length; a++) { const k = qd[a]; for (const b of nb4(k)) if (b >= 0 && comp[b] === comp[k] && dInt[b] > dInt[k] + cs) { dInt[b] = dInt[k] + cs; qd.push(b); } }
    let nG = 0, nH = 0;
    for (const k of c.cells) { if (rv[k] >= 3) nH++; if (S.dGroyne[k] < 3 * cs) nG++; }
    const harbor = nH > c.cells.length * 0.5;
    // Hafenbecken: die Walze sitzt an der Einfahrt, angetrieben von der Scherschicht zum Fluss (Kehrwasser direkt am Strom);
    // tiefer im Becken ist das Wasser fast still. Daher nur den Bereich bis ~1,2 Einfahrtsbreiten hinter der Einfahrt drehen.
    const Wm = intf.length * cs, reach = harbor ? clamp(1.2 * Wm, 3 * cs, 180) : 1e9, Lz = harbor ? Math.min(Lc, 0.4 * Wm) : Lc;
    const cz = [];
    for (const k of c.cells) { if (dInt[k] > reach) continue; inZone[k] = 1; psiSrc[k] = sgn * Math.exp(-dInt[k] / Lz) * cs * cs; cz.push(k); }
    if (cz.length >= 4) zones.push({ cells: cz, Uint, sgn, Lc: Lz, nIntf: intf.length, harbor, groyne: nG > 0 });
  }
  // Poisson ∇²ψ = −ω, ψ = 0 außerhalb
  const ue = new Float32Array(N), ve = new Float32Array(N), ex = new Float32Array(N), marks = [];
  if (zones.length) {
    const T1 = new Float64Array(N), dir = new Uint8Array(N);
    const id = new Int32Array(N).fill(-1); let n = 0;
    for (let k = 0; k < N; k++) if (inZone[k]) id[k] = n++;
    const sys = { n, diag: new Float64Array(n).fill(4), nb: new Int32Array(n * 4).fill(-1), tc: new Float64Array(n * 4), rhs: new Float64Array(n) };
    for (let k = 0; k < N; k++) {
      const a = id[k]; if (a < 0) continue; sys.rhs[a] = psiSrc[k];
      const bs = nb4(k); for (let qq = 0; qq < 4; qq++) { const b = bs[qq]; if (b >= 0 && id[b] >= 0) { sys.nb[a * 4 + qq] = id[b]; sys.tc[a * 4 + qq] = 1; } }
    }
    const psi = new Float64Array(n);
    pcg(sys, psi, 1e-6, 4000);
    const P = k => (k >= 0 && k < N && id[k] >= 0) ? psi[id[k]] : 0;
    for (const z of zones) {
      let vmax = 0, kmax = z.cells[0], pmax = 0;
      for (const k of z.cells) {
        const i = k % nx;
        const a = (P(k - nx) - P(k + nx)) / (2 * cs), b = -((i < nx - 1 ? P(k + 1) : 0) - (i > 0 ? P(k - 1) : 0)) / (2 * cs);
        ue[k] = a; ve[k] = b; const s = Math.hypot(a, b); if (s > vmax) vmax = s;
        if (Math.abs(P(k)) > pmax) { pmax = Math.abs(P(k)); kmax = k; }
      }
      const f = vmax > 0 ? p.eddyA * z.Uint / vmax : 0;
      for (const k of z.cells) { ue[k] *= f; ve[k] *= f; ex[k] = Math.exp(-dInt[k] / (3 * z.Lc)); }
      const area = z.cells.length * cs * cs;
      if (area >= 900) marks.push({
        k: kmax, i: kmax % nx, j: (kmax / nx) | 0, sinn: z.sgn > 0 ? 'ccw' : 'cw', v: p.eddyA * z.Uint, uMain: z.Uint, area, L: z.Lc,
        art: z.harbor ? 'Hafen-Kehrwasser' : z.groyne ? 'Buhnenfeld-Walze' : 'Ablösung / Kehrwasser'
      });
    }
  }
  marks.sort((a, b) => b.v * Math.sqrt(b.area) - a.v * Math.sqrt(a.area));
  return { ue, ve, inZone, ex, marks };
}

/* ------------------------------------------------------------ Sohle */
// Liste der nassen Zellen (Rechnung nur dort)
function wetList(wet) { let n = 0; for (let k = 0; k < S.N; k++) n += wet[k]; const W = new Int32Array(n); n = 0; for (let k = 0; k < S.N; k++) if (wet[k]) W[n++] = k; return W; }

// Sohlschub, Shields, Geschiebe (MPM + Spiralströmung + Hangabtrieb), Exner mit Upwind-Flüssen.
// rate in m/Tag (+ = Ablagerung), cmax = größte Wellengeschwindigkeit der Sohle (m/s) für das Zeitschritt-Kriterium
function workspace() {
  const N = S.N, f = () => new Float32Array(N);
  return { tau: f(), th: f(), qx: f(), qy: f(), exu: f(), eyu: f(), rate: f(), c: [] };
}
function morph(h, u, v, wet, W, nM, d50, ex, inZone, p, ws) {
  const { nx, N, cs, border, groyne, weir } = S;
  ws = ws || workspace();
  const { tau, th, qx, qy, exu, eyu, rate } = ws;
  for (const k of W) { tau[k] = th[k] = qx[k] = qy[k] = exu[k] = eyu[k] = rate[k] = 0; }
  const ok = k => k >= 0 && k < N && wet[k];
  for (const k of W) { const s = Math.hypot(u[k], v[k]); if (s > 0.03) { exu[k] = u[k] / s; eyu[k] = v[k] / s; } }
  const cs_ = ws.c; cs_.length = 0;
  const fl = S.curFlood;
  for (const k of W) {
    if (groyne[k] || (fl && fl[k])) continue;
    const U = Math.hypot(u[k], v[k]), hh = Math.max(h[k], 0.05), d = d50[k];
    const t = RHO * G * nM[k] * nM[k] * U * U / Math.cbrt(hh); tau[k] = t;
    const theta = t / ((RHOS - RHO) * G * d); th[k] = theta;
    const exs = theta - p.thetaC; if (exs <= 0 || U < 1e-3) continue;
    const qs = 8 * Math.sqrt(SDEN * G * d * d * d) * Math.pow(exs, 1.5) * p.qsFac;
    // Stromlinienkrümmung κ = e × ((e·∇) e)
    const i = k % nx, e = i < nx - 1 && ok(k + 1) ? k + 1 : k, w = i > 0 && ok(k - 1) ? k - 1 : k, n = ok(k - nx) ? k - nx : k, so = ok(k + nx) ? k + nx : k;
    const dxw = ((e !== k) + (w !== k)) * cs || 1, dyw = ((n !== k) + (so !== k)) * cs || 1;
    const ax = exu[k] * (exu[e] - exu[w]) / dxw + eyu[k] * (exu[n] - exu[so]) / dyw;
    const ay = exu[k] * (eyu[e] - eyu[w]) / dxw + eyu[k] * (eyu[n] - eyu[so]) / dyw;
    const kap = clamp(exu[k] * ay - eyu[k] * ax, -0.5 / cs, 0.5 / cs);
    const del = Math.atan(clamp(p.spiralA * hh * kap, -0.45, 0.45));
    const c = Math.cos(del), sn = Math.sin(del), dx = u[k] / U, dy = v[k] / U;
    let e1 = dx * c - dy * sn, e2 = dx * sn + dy * c;
    // Hangabtrieb nur auf Abweichungen von der Modell-Gleichgewichtssohle (Querprofil gilt als ausgeglichen)
    const bd = S.bed, gx = ((e !== k ? bd[e] : bd[k]) - (w !== k ? bd[w] : bd[k])) / dxw, gy = ((n !== k ? bd[n] : bd[k]) - (so !== k ? bd[so] : bd[k])) / dyw;
    const fs = 9 * Math.pow(d / hh, 0.3) * Math.sqrt(theta) * (p.slopeFac || 0.5);
    e1 -= clamp(gx / fs, -0.7, 0.7); e2 -= clamp(gy / fs, -0.7, 0.7);
    qx[k] = qs * e1; qy[k] = qs * e2;
    cs_.push(3 * qs / (hh * 0.6));
  }
  const por = 0.6;
  const up = (qa, qb) => { const m = qa + qb; return m >= 0 ? qa : qb; };    // Upwind an der Kante
  for (const k of W) {
    if (groyne[k] || weir[k] || border[k] || (fl && fl[k])) continue;       // Buhnen/Wehr: feste Sohle; Aue nicht
    const i = k % nx;
    const Fe = i < nx - 1 && ok(k + 1) ? up(qx[k], qx[k + 1]) : 0;
    const Fw = i > 0 && ok(k - 1) ? up(qx[k - 1], qx[k]) : 0;
    const Fn = ok(k - nx) ? up(qy[k], qy[k - nx]) : 0;
    const Fs = ok(k + nx) ? up(qy[k + nx], qy[k]) : 0;
    let r = -((Fe - Fw) + (Fn - Fs)) / cs / por;                            // m/s
    if (inZone[k] && tau[k] < p.tauCD) r += p.ssc * p.ws * (1 - tau[k] / p.tauCD) * ex[k] / p.rhoDry;   // Schwebstoff-Verlandung
    rate[k] = r * 86400;
  }
  cs_.sort((a, b) => a - b);
  const cmax = cs_.length ? cs_[Math.floor(cs_.length * 0.95)] : 0;
  // seitlicher Ausgleich (Turbulenz) gegen streifige Instabilität
  const sm = smoothMasked(rate, wet, nx, S.ny, 1); for (const k of W) rate[k] = sm[k];
  return { tau, th, rate, cmax };
}

/* ------------------------------------------------------------ Hotspots */
// lokale Abweichung: großräumige Ein-/Auftiefung abziehen (Mittel über ca. 2 Flussbreiten)
function anomaly(f, wet) {
  const passes = clamp(Math.round(150 / S.cs), 3, 25);
  const m = smoothMasked(f, wet, S.nx, S.ny, passes), out = new Float32Array(S.N);
  for (let k = 0; k < S.N; k++) if (wet[k]) out[k] = f[k] - m[k];
  return out;
}
function hotspots(field, h, wet, inZone, thrNeg, thrPos, isDz) {
  const { nx, N, cs, rv, seed, sK, offN, groyne } = S;
  const lists = { kolke: [], baenke: [] };
  const conf = S.lineEnds.filter(e => e.river === 2).map(e => e.end);
  const seen = new Uint8Array(N);
  for (const sign of [-1, 1]) {
    for (let k0 = 0; k0 < N; k0++) {
      if (seen[k0] || !wet[k0] || groyne[k0]) continue;
      const val = field[k0];
      if (!(sign < 0 ? val < thrNeg : val > thrPos)) continue;
      const cells = [k0]; seen[k0] = 1;
      for (let a = 0; a < cells.length; a++) {
        const k = cells[a], i = k % nx;
        for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
          if ((i === 0 && di < 0) || (i === nx - 1 && di > 0)) continue;
          const b = k + dj * nx + di; if (b < 0 || b >= N || seen[b] || !wet[b] || groyne[b]) continue;
          const vb = field[b]; if (sign < 0 ? vb < thrNeg : vb > thrPos) { seen[b] = 1; cells.push(b); }
        }
      }
      if (cells.length < 3) continue;
      let pk = cells[0], sx = 0, sy = 0, w = 0, nZ = 0, nH = 0, outer = 0, inner = 0, nGr = 0, nWe = 0, hmin = 99;
      for (const k of cells) {
        const a = Math.abs(field[k]); sx += (k % nx) * a; sy += ((k / nx) | 0) * a; w += a;
        if (Math.abs(field[k]) > Math.abs(field[pk])) pk = k;
        if (inZone[k]) nZ++; if (rv[k] >= 3) nH++;
        if (S.dGroyne[k] < 2.5 * cs) nGr++;
        if (S.dWeir[k] < 250) nWe++;
        const s = seed[k]; if (s >= 0 && (rv[k] === 1 || rv[k] === 2)) { const b = sK[s] * offN[k]; if (Math.abs(sK[s]) > 1 / 3000) { if (b < 0) outer++; else inner++; } }
        if (h[k] < hmin) hmin = h[k];
      }
      const ci = sx / w, cj = sy / w, n = cells.length;
      const nearConf = conf.some(c => Math.hypot(c[0] - ci, c[1] - cj) * cs < 350);
      let art;
      if (sign < 0) {
        art = nWe > n * 0.3 ? 'Kolk unterhalb des Wehrs' : nGr > n * 0.25 ? 'Buhnenkopf-Kolk' : nearConf ? 'Mündungskolk (Mulde/Elbe)'
          : nH > n * 0.5 ? 'Kolk an der Hafeneinfahrt' : outer > Math.max(inner, n * 0.3) ? 'Kolk am Prallhang (Außenkurve)' : 'Strömungskolk (Einschnürung)';
      } else {
        art = nH > n * 0.5 ? 'Verlandung im Hafen' : nZ > n * 0.4 && nGr > 0 ? 'Buhnenfeld-Verlandung' : nearConf ? 'Mündungsbank (Mulde-Schwemmfächer)'
          : inner > Math.max(outer, n * 0.3) ? 'Sandbank am Gleithang (Innenkurve)' : nZ > n * 0.4 ? 'Ablagerung im Kehrwasser' : 'Sandbank / Riffel im Stromstrich';
      }
      const item = { i: ci, j: cj, pk, peak: field[pk], area: n * cs * cs, art, hmin, score: Math.abs(field[pk]) * Math.sqrt(n), trocken: sign > 0 && hmin < 0.4 };
      (sign < 0 ? lists.kolke : lists.baenke).push(item);
    }
  }
  for (const l of Object.values(lists)) { l.sort((a, b) => b.score - a.score); l.length = Math.min(l.length, 25); }
  return lists;
}

/* ------------------------------------------------------------ Buhnenfeld-Strömung */
// Stromfunktion je Walze ψ = A·sin(πξ)·sin(πη) im Feldkoordinatensystem (ξ stromab, η vom Ufer zur Kopflinie):
// u_s = −∂ψ/∂n, u_n = ∂ψ/∂s → an der Kopflinie stromab, am Ufer stromauf (Hauptwalze); Nebenwalze gegenläufig.
// Bei Überströmung (Wasserstand über Buhnenkrone) wird die Walze abgebaut und das Feld zunehmend durchströmt.
function fieldFlow(D, F, p) {
  const { N, nx, cs, fid, fxi, feta, fields, seed, sT, offN } = S, { u, v, wet } = F, h = D.h;
  const fld = new Uint8Array(N), zone = new Uint8Array(N), marks = [], psiF = new Float32Array(N);
  if (!fields.length) return { fld, zone, marks, f: 0, geo: new Float32Array(0), psi: psiF };
  const sub = p.dW - p.crest, hg = p.fieldD + p.crest;
  const fs = sub <= 0 ? 1 : clamp(1 - sub / (0.6 * hg), 0, 1);
  // Strömung am Kopf je Feld (Mittel der Achsgeschwindigkeit, 75 %)
  const us = new Float64Array(fields.length), un = new Int32Array(fields.length);
  for (let k = 0; k < N; k++) { const f = fid[k]; if (f < 0 || !wet[k]) continue; const s0 = seed[k]; if (s0 >= 0 && wet[s0]) { us[f] += Math.hypot(u[s0], v[s0]); un[f]++; } }
  const best = fields.map(() => ({ p1: 0, k1: -1, p2: 0, k2: -1, n: 0 }));
  for (let k = 0; k < N; k++) {
    const id = fid[k]; if (id < 0 || !wet[k] || !(h[k] > 0)) continue;
    const f = fields[id], Ut = un[id] ? 0.75 * us[id] / un[id] : 0.3, xi = fxi[k], eta = feta[k];
    const Lint = f.LA + (f.LB - f.LA) * (f.r === 1 ? xi : 1 - xi);
    let a, b, A, Lx, sgn = 1, part;
    if (xi >= f.xs) { a = (xi - f.xs) / Math.max(0.05, 1 - f.xs); b = eta; Lx = Math.max(cs, f.Lp); A = p.gyreA * Ut * Lint / Math.PI; part = 1; }
    else { a = xi / Math.max(0.05, f.xs); b = Math.min(1, eta / 0.7); Lx = Math.max(cs, f.xs * f.gap); A = 0.35 * p.gyreA * Ut * 0.7 * Lint / Math.PI; sgn = -1; part = 2; }
    if (eta > 0.7 && part === 2) { b = 1; }
    const psi = sgn * A * Math.sin(Math.PI * a) * Math.sin(Math.PI * b);
    psiF[k] = (offN[k] > 0 ? 1 : -1) * psi * fs;   // vorzeichenrichtig (links des Stroms ↺), für die Partikel
    const uS = -sgn * A * Math.PI * Math.sin(Math.PI * a) * Math.cos(Math.PI * b) / (part === 1 ? Lint : 0.7 * Lint);
    const uN = sgn * A * Math.PI * Math.cos(Math.PI * a) * Math.sin(Math.PI * b) / Lx;
    const s0 = seed[k], tx = sT[s0 * 2], ty = sT[s0 * 2 + 1], side = offN[k] > 0 ? 1 : -1;
    const nxv = side > 0 ? ty : -ty, nyv = side > 0 ? -tx : tx;              // Richtung Ufer → Fahrrinne
    const gu = uS * tx + uN * nxv, gv = uS * ty + uN * nyv;
    u[k] = fs * gu + (1 - fs) * u[k]; v[k] = fs * gv + (1 - fs) * v[k];
    fld[k] = eta > 0.82 && fs > 0.3 ? 3 : part; if (fs > 0.2) zone[k] = 1;
    const B = best[id], ap = Math.abs(psi);
    if (part === 1 && ap > B.p1) { B.p1 = ap; B.k1 = k; } if (part === 2 && ap > B.p2) { B.p2 = ap; B.k2 = k; }
    B.n++;
  }
  const G = 18, geo = new Float32Array(fields.length * G), mt = new Float64Array(fields.length * 2);
  for (let k = 0; k < N; k++) { const f = fid[k]; if (f < 0 || seed[k] < 0) continue; mt[2 * f] += sT[seed[k] * 2]; mt[2 * f + 1] += sT[seed[k] * 2 + 1]; }
  fields.forEach((f, id) => {
    const Ut0 = un[id] ? 0.75 * us[id] / un[id] : 0.3, P = k => [k % nx, (k / nx) | 0];
    const hU = P(f.hU), hD = P(f.hD), rU = P(f.rU), rD = P(f.rD);
    const o2 = id * G, tl = Math.hypot(mt[2 * id], mt[2 * id + 1]) || 1, Ln = Math.max(cs, (f.LA + f.LB) / 2);
    // 0–7 Köpfe/Wurzeln, 8 Walzengeschw., 9 xs, 10 zwei Walzen, 11 Walzenfaktor, 12/13 Stromrichtung (x, y nach oben),
    // 14 Seite (+1 links ↺), 15 Feldtiefe Ln, 16 Länge Hauptwalze, 17 Feldlänge
    geo.set([hU[0], hU[1], hD[0], hD[1], rU[0], rU[1], rD[0], rD[1], p.gyreA * Ut0 * fs, f.xs, f.two ? 1 : 0, fs, mt[2 * id] / tl, mt[2 * id + 1] / tl, f.side, Ln, Math.max(cs, f.Lp), Math.max(cs, f.gap)], o2);
  });
  fields.forEach((f, id) => {
    const B = best[id], Ut = un[id] ? 0.75 * us[id] / un[id] : 0.3, area = B.n * cs * cs;
    if (fs < 0.15 || B.n < 4) return;
    const sinn1 = f.side > 0 ? 'ccw' : 'cw', sinn2 = f.side > 0 ? 'cw' : 'ccw';
    const extra = { AR: f.AR, feld: Math.round(f.gap), buhne: Math.round((f.LA + f.LB) / 2), ueberstroemt: sub > 0 };
    if (B.k1 >= 0) marks.push(Object.assign({ k: B.k1, i: B.k1 % nx, j: (B.k1 / nx) | 0, sinn: sinn1, v: p.gyreA * Ut * fs, uMain: Ut, area, L: f.Lp, art: 'Buhnenfeld-Walze' }, extra));
    if (f.two && B.k2 >= 0) marks.push(Object.assign({ k: B.k2, i: B.k2 % nx, j: (B.k2 / nx) | 0, sinn: sinn2, v: 0.35 * p.gyreA * Ut * fs, uMain: Ut, area: area * f.xs, L: f.xs * f.gap, art: 'Buhnenfeld-Nebenwalze' }, extra));
  });
  return { fld, zone, marks, f: fs, geo, psi: psiF };
}

// zusammenhängende trockene Flächen (Niedrigwasser): Sandbänke, trockene Buhnenfelder, freie Buhnen
function dryList(dry, h) {
  const { nx, N, cs, sK, offN, seed, rv } = S, seen = new Uint8Array(N), out = [];
  const conf = S.lineEnds.filter(e => e.river === 2).map(e => e.end);
  for (let k0 = 0; k0 < N; k0++) {
    if (seen[k0] || !(dry[k0] === 1 || dry[k0] === 2)) continue;
    const cells = [k0]; seen[k0] = 1;
    for (let a = 0; a < cells.length; a++) {
      const k = cells[a], i = k % nx;
      for (let dj = -1; dj <= 1; dj++) for (let di = -1; di <= 1; di++) {
        if ((i === 0 && di < 0) || (i === nx - 1 && di > 0)) continue;
        const b = k + dj * nx + di; if (b >= 0 && b < N && !seen[b] && (dry[b] === 1 || dry[b] === 2)) { seen[b] = 1; cells.push(b); }
      }
    }
    if (cells.length < 4) continue;
    let sx = 0, sy = 0, nF = 0, inner = 0, outer = 0;
    for (const k of cells) { sx += k % nx; sy += (k / nx) | 0; if (dry[k] === 2) nF++; const s = seed[k]; if (s >= 0 && Math.abs(sK[s]) > 1 / 3000) { if (sK[s] * offN[k] > 0) inner++; else outer++; } }
    const ci = sx / cells.length, cj = sy / cells.length, n = cells.length;
    const nearConf = conf.some(c => Math.hypot(c[0] - ci, c[1] - cj) * cs < 350);
    const art = nF > n * 0.5 ? 'Buhnenfeld fällt trocken' : nearConf ? 'Mündungsbank (Mulde)' : inner > outer && inner > n * 0.3 ? 'Sandbank am Gleithang' : 'freie Sandbank / Uferstreifen';
    out.push({ i: ci, j: cj, area: n * cs * cs, art, r: rv[cells[0]] });
  }
  out.sort((a, b) => b.area - a.area); out.length = Math.min(out.length, 30);
  return out;
}

/* ------------------------------------------------------------ Lauf */
function run(p, full) {
  const t0 = Date.now();
  const D = depth(p);
  const F = solveFlow(D.h, D.nM, p, D);
  const N = S.N, excl = new Uint8Array(N);
  for (let k = 0; k < N; k++) if (D.flood[k] || S.fid[k] >= 0) excl[k] = 1;
  const E = eddies(D.h, F.u, F.v, F.wet, p, excl);
  for (let k = 0; k < N; k++) { if (E.inZone[k]) { F.u[k] += E.ue[k]; F.v[k] += E.ve[k]; } }
  const FF = fieldFlow(D, F, p);
  for (let k = 0; k < N; k++) if (FF.zone[k]) E.inZone[k] = 1;
  E.marks = E.marks.concat(FF.marks); E.marks.sort((a, b) => b.v * Math.sqrt(b.area) - a.v * Math.sqrt(a.area));
  S.curFlood = D.flood;
  { const a = smoothMasked(F.u, F.wet, S.nx, S.ny, 1), b = smoothMasked(F.v, F.wet, S.nx, S.ny, 1); F.u.set(a); F.v.set(b); }
  const W = wetList(F.wet);
  const M = morph(D.h, F.u, F.v, F.wet, W, D.nM, D.d50, E.ex, E.inZone, p);
  const out = { h: D.h, u: F.u, v: F.v, wet: F.wet, W, D, E, M, rate: M.rate, tau: M.tau, theta: M.th, zone: E.inZone, marks: E.marks, it: F.it, res: F.res, ms: 0, flood: D.flood, dry: D.dry, fld: FF.fld, fgeo: FF.geo, psi: FF.psi };
  if (full) {
    out.rate = smoothMasked(M.rate, F.wet, S.nx, S.ny, 2);
    out.mix = tracer(D.h, F.u, F.v, F.wet, E.inZone, p);
    if (D.wse) out.wse = D.wse;
    out.hot = hotspots(out.rate, D.h, F.wet, E.inZone, -p.kolkThr, p.bankThr, false);
    let vmax = 0, hs = 0, nW = 0, dry = 0, nR = 0, fl = 0, flW = 0, vAue = 0, nDry = 0;
    for (const k of W) {
      const s = Math.hypot(F.u[k], F.v[k]);
      if (D.flood[k]) { fl++; if (S.veg && S.veg[k] >= 2) flW++; if (s > vAue) vAue = s; continue; }
      nW++; hs += D.h[k]; if (s > vmax && !S.border[k]) vmax = s; if ((S.rv[k] === 1 || S.rv[k] === 2) && D.h[k] < 0.4) dry++;
    }
    for (let k = 0; k < N; k++) if (D.dry[k] === 1 || D.dry[k] === 2) nDry++;
    out.dryList = dryList(D.dry, D.h);
    out.stats = { nass: nW * S.cs * S.cs / 1e6, hMittel: hs / Math.max(1, nW), vmax, flachZellen: dry, cs: S.cs, aue: fl * S.cs * S.cs / 1e6, aueWald: fl ? flW / fl : 0, vAue, trocken: nDry * S.cs * S.cs / 1e4, walzenFaktor: FF.f, felder: S.fields.length };
    delete out.W; delete out.D; delete out.E; delete out.M;
  }
  out.ms = Date.now() - t0;
  return out;
}

// Prognose: Hochrechnung der aktuellen Tendenz (lokale Abweichung) über t Tage mit Sättigung, dazu Vergleich mit einem
// Referenzzustand (z. B. Mittelwasser): welche Stellen springen bei diesem Pegel stärker an?
// Bewusst KEINE Langzeit-Morphodynamik (dafür fehlen Peilungen); Ergebnis = Größenordnung und Lage.
function progn(p, days, pRef) {
  let ref = null;
  if (pRef) { const rr = run(pRef, false); ref = smoothMasked(rr.M.rate, rr.wet, S.nx, S.ny, 2); emit('progress', { tag: 'progn', done: 1, steps: 2 }); }
  const r = run(p, true);
  const an = anomaly(r.rate, r.wet), dz = new Float32Array(S.N), diff = new Float32Array(S.N);
  for (let k = 0; k < S.N; k++) {
    if (!r.wet[k]) continue;
    const A = clamp(0.25 * r.h[k] + 0.2, 0.2, 1.5);
    dz[k] = A * Math.tanh(an[k] * (p.kalib || 0.03) * days / A);
    if (ref) diff[k] = r.rate[k] - ref[k];
  }
  r.dz = dz; r.diff = diff; r.days = days;
  r.hot = hotspots(dz, r.h, r.wet, r.zone, -p.dzThr, p.dzThr, true);
  emit('progress', { tag: 'progn', done: 2, steps: 2 });
  sendResult(r);
}

function sendResult(r) {
  const tr = [r.h.buffer, r.u.buffer, r.v.buffer, r.wet.buffer, r.rate.buffer, r.tau.buffer, r.theta.buffer, r.zone.buffer, r.flood.buffer, r.dry.buffer, r.fld.buffer, r.fgeo.buffer, r.psi.buffer];
  if (r.dz) tr.push(r.dz.buffer, r.diff.buffer);
  if (r.mix) tr.push(r.mix.buffer);
  if (r.wse) tr.push(r.wse.buffer);
  emit('result', { r }, tr);
}

if (typeof module !== 'undefined') module.exports = { setup, run, progn, nearestSeed, pcg, get S() { return S; }, set emit(f) { emit = f; } };
