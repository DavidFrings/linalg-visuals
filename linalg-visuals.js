/*! linalg-visuals: step-by-step linear algebra pictures with exact numbers.
 *
 * Usage: write one command as text into an element with class "rb", then load this file.
 *   <pre class="rb">gauss "4 -1; 2 3" "5 13" --schritt 1</pre>
 *   <script src="https://cdn.jsdelivr.net/gh/DavidFrings/linalg-visuals@COMMIT/linalg-visuals.js"></script>
 * See README.md for all commands and options. Labels in the pictures are German.
 */
(function (root) {
'use strict';

// ---------- exact numbers ----------

const abs = n => (n < 0n ? -n : n);
const gcd = (a, b) => { a = abs(a); b = abs(b); while (b) [a, b] = [b, a % b]; return a; };

/** Fraction n/d with BigInt parts, always reduced, d > 0. */
class F {
  constructor(n, d = 1n) {
    if (d === 0n) throw new Error('Division durch null');
    if (d < 0n) { n = -n; d = -d; }
    const g = gcd(n, d) || 1n;
    this.n = n / g; this.d = d / g;
  }
  add(o) { return new F(this.n * o.d + o.n * this.d, this.d * o.d); }
  mul(o) { return new F(this.n * o.n, this.d * o.d); }
  neg() { return new F(-this.n, this.d); }
  inv() { return new F(this.d, this.n); }
  eq(o) { return this.n === o.n && this.d === o.d; }
  num() { return Number(this.n) / Number(this.d); }
  toString() { return minus(this.n + (this.d === 1n ? '' : '/' + this.d)); }
}
const F0 = new F(0n);
const minus = s => String(s).replace(/-/g, '−');

/** Return [s, d] with n = s*s*d and d squarefree. */
function splitSquare(n) {
  const neg = n < 0n;
  let s = 1n;
  n = abs(n);
  for (let k = 2n; k * k <= n; k++) while (n % (k * k) === 0n) { n /= k * k; s *= k; }
  return [s, neg ? -n : n];
}

/** a + b*sqrt(d), d squarefree. d = -1 gives complex numbers. */
class Q {
  constructor(a = F0, b = F0, d = 1n) {
    if (d === 1n) { a = a.add(b); b = F0; }
    this.a = a; this.b = b; this.d = b.n ? d : 1n;
  }
  static of(x) { return x instanceof Q ? x : x instanceof F ? new Q(x) : new Q(new F(BigInt(x))); }
  field(o) {
    if (this.b.n && o.b.n && this.d !== o.d) throw new Error('Zwei verschiedene Wurzeln gemischt, das geht hier nicht exakt.');
    return this.b.n ? this.d : o.d;
  }
  add(o) { o = Q.of(o); return new Q(this.a.add(o.a), this.b.add(o.b), this.field(o)); }
  neg() { return new Q(this.a.neg(), this.b.neg(), this.d); }
  sub(o) { return this.add(Q.of(o).neg()); }
  mul(o) {
    o = Q.of(o);
    const d = this.field(o);
    return new Q(this.a.mul(o.a).add(this.b.mul(o.b).mul(new F(d))), this.a.mul(o.b).add(this.b.mul(o.a)), d);
  }
  conj() { return new Q(this.a, this.b.neg(), this.d); }
  div(o) {
    o = Q.of(o);
    const n = o.a.mul(o.a).add(o.b.mul(o.b).mul(new F(-o.d)));
    return this.mul(o.conj()).mul(new Q(n.inv()));
  }
  eq(o) { o = Q.of(o); return this.a.eq(o.a) && this.b.eq(o.b) && this.d === o.d; }
  get nz() { return this.a.n !== 0n || this.b.n !== 0n; }  // not zero
  get rational() { return this.b.n === 0n; }
  get real() { return this.d > 0n; }
  get negative() { return this.a.n < 0n || (this.a.n === 0n && this.b.n < 0n); }
  get compound() { return this.a.n !== 0n && this.b.n !== 0n; }
  num() { return this.a.num() + this.b.num() * Math.sqrt(Number(this.d)); }
  toString() {
    if (this.rational) return this.a.toString();
    const ad = abs(this.d), root = this.d === -1n ? 'i' : (this.d < 0n ? 'i' : '') + '√' + ad;
    const den = this.a.d * this.b.d / gcd(this.a.d, this.b.d);
    const a = this.a.n * (den / this.a.d), b = this.b.n * (den / this.b.d);
    const tail = (abs(b) === 1n ? '' : abs(b)) + root;
    if (!a) { const h = (b < 0n ? '−' : '') + tail; return den === 1n ? h : `${h}/${den}`; }
    const t = `${minus(a)} ${b < 0n ? '−' : '+'} ${tail}`;
    return den === 1n ? t : `(${t})/${den}`;
  }
}
const q = x => Q.of(x);
const O = q(0), I1 = q(1);

function sqrt(x) {
  x = q(x);
  if (!x.rational) throw new Error(`Die Wurzel aus ${x} hat keine einfache Form. Nimm 'frei' für diesen Schritt.`);
  if (!x.nz) return O;
  const [s, d] = splitSquare(x.a.n * x.a.d);
  return new Q(F0, new F(s, x.a.d), d);
}

// ---------- linear algebra ----------

const range = (a, b) => { if (b === undefined) { b = a; a = 0; } const r = []; for (let i = a; i < b; i++) r.push(i); return r; };
const T = A => A[0].map((_, j) => A.map(r => r[j]));
const dot = (u, v) => u.reduce((s, x, i) => s.add(x.mul(v[i])), O);
const mul = (A, B) => { const C = T(B); return A.map(r => C.map(c => dot(r, c))); };
const eye = n => range(n).map(i => range(n).map(j => q(i === j ? 1 : 0)));
const copy = M => M.map(r => r.slice());
const sub = i => String(i).replace(/\d/g, c => '₀₁₂₃₄₅₆₇₈₉'[c]);

/** Forward elimination, then (jordan) zeros above the pivots, then scaling. */
function rowReduce(A, ncols, jordan) {
  const M = copy(A), n = ncols == null ? M[0].length : ncols, steps = [], piv = [];
  let r = 0;
  const record = (kind, i, p, f, c, change) => {
    const before = copy(M);
    change();
    steps.push({ kind, i, p, f, c, before, after: copy(M) });
  };
  const eliminate = (i, p, c) => {
    const f = M[i][c].div(M[p][c]);
    if (f.nz) record('add', i, p, f, c, () => { M[i] = M[i].map((x, k) => x.sub(f.mul(M[p][k]))); });
  };
  for (let c = 0; c < n && r < M.length; c++) {
    const k = range(r, M.length).find(i => M[i][c].nz);
    if (k === undefined) continue;
    if (k !== r) record('swap', r, k, null, c, () => { [M[r], M[k]] = [M[k], M[r]]; });
    for (let i = r + 1; i < M.length; i++) eliminate(i, r, c);
    piv.push(c);
    r++;
  }
  if (jordan) {
    for (let p = piv.length - 1; p >= 0; p--) for (let i = p - 1; i >= 0; i--) eliminate(i, p, piv[p]);
    piv.forEach((c, p) => {
      const f = I1.div(M[p][c]);
      if (!f.eq(1)) record('scale', p, p, f, c, () => { M[p] = M[p].map(x => x.mul(f)); });
    });
  }
  return [steps, M, piv];
}

function nullspace(A) {
  const n = A[0].length, [, R, piv] = rowReduce(A, null, true);
  return range(n).filter(c => !piv.includes(c)).map(f => {
    const v = range(n).map(() => O);
    v[f] = I1;
    piv.forEach((c, r) => { v[c] = R[r][f].neg(); });
    return v;
  });
}

function detOf(A) {
  const [st, U, piv] = rowReduce(A);
  if (piv.length < A.length) return O;
  let d = q(st.filter(s => s.kind === 'swap').length % 2 ? -1 : 1);
  A.forEach((_, i) => { d = d.mul(U[i][i]); });
  return d;
}

function inverseOf(A) {
  const n = A.length, E = eye(n), [, R, piv] = rowReduce(A.map((r, i) => r.concat(E[i])), n, true);
  return piv.length === n ? R.map(r => r.slice(n)) : null;
}

/** Coefficients of det(A - x I), highest power first (Faddeev-LeVerrier). */
function charpoly(A) {
  const n = A.length, c = [I1];
  let M = eye(n);
  for (let k = 1; k <= n; k++) {
    const AM = mul(A, M);
    const ck = range(n).reduce((s, i) => s.add(AM[i][i]), O).mul(new F(-1n, BigInt(k)));
    c.push(ck);
    M = AM.map((r, i) => r.map((x, j) => (i === j ? x.add(ck) : x)));
  }
  return n % 2 ? c.map(x => x.neg()) : c;
}

const divisors = n => { const out = []; for (let i = 1n; i * i <= n; i++) if (n % i === 0n) { out.push(i); if (i * i !== n) out.push(n / i); } return out; };
const horner = (c, x) => c.reduce((v, k) => v.mul(x).add(k), O);

/** Exact roots with multiplicity: rational roots first, then one quadratic. */
function roots(coeffs) {
  let c = coeffs.map(x => x.div(coeffs[0]));
  const out = [];
  while (c.length > 1) {
    if (c.length === 3) {
      const h = c[1].div(-2), w = sqrt(h.mul(h).sub(c[2]));
      out.push(h.add(w), h.sub(w));
      break;
    }
    let x = O;
    if (c[c.length - 1].nz) {
      const den = c.reduce((d, k) => d * k.a.d / gcd(d, k.a.d), 1n), last = abs(c[c.length - 1].a.n * (den / c[c.length - 1].a.d));
      const cand = [];
      for (const v of divisors(den)) for (const u of divisors(last)) cand.push(new Q(new F(u, v)), new Q(new F(-u, v)));
      cand.sort((s, t) => Math.abs(s.num()) - Math.abs(t.num()) || t.num() - s.num());
      x = cand.find(k => !horner(c, k).nz);
      if (!x) throw new Error('Die Eigenwerte sind nicht als einfache Brüche oder Wurzeln darstellbar.');
    }
    out.push(x);
    const nxt = [c[0]];
    for (const k of c.slice(1, -1)) nxt.push(k.add(x.mul(nxt[nxt.length - 1])));
    c = nxt;
  }
  return out;
}

// ---------- layout: blocks -> drawing primitives -> SVG ----------

const PAD = 14, W0 = 360;
const CLS = { blau: 'c-blue', gruen: 'c-teal', lila: 'c-purple', gelb: 'c-amber', rot: 'c-coral', grau: 'c-gray', rosa: 'c-pink' };
const LINE = { blau: '--text-accent', gruen: '--text-success', gelb: '--text-warning', rot: '--text-danger', lila: '--text-secondary', grau: '--text-muted' };
const ROWCOL = ['blau', 'gruen', 'lila', 'rosa', 'grau'];
const FRAC = /(\d*√\d+|\d+|p(?=\/2))\/(\d*√\d+|\d+)/g;
const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

let probe = null;  // SVG text element used to measure the real font of the page
const seen = new Map();
function width(s, size, bold) {
  const key = size + (bold ? 'b' : 'n') + s;
  if (!seen.has(key)) {
    let w = 0;
    if (probe) {
      probe.setAttribute('class', bold ? 'th' : 't');
      probe.setAttribute('style', `font-size:${size}px;white-space:pre`);
      probe.textContent = s;
      try { w = probe.getComputedTextLength(); } catch (e) { w = 0; }
    }
    seen.set(key, w || s.length * size * 0.6);
  }
  return seen.get(key);
}

class Canvas {
  constructor() { this.out = []; this.texts = []; }
  rect(x, y, w, h, fill, stroke, r = 6) {
    const box = `<rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${w.toFixed(1)}" height="${h.toFixed(1)}" rx="${r}"`;
    this.out.push(fill ? `<g class="${CLS[fill]}">${box}/></g>` : `${box} style="fill:none;stroke:var(${LINE[stroke]});stroke-width:2"/>`);
  }
  line(p, color, w = 1.6) {
    const d = 'M' + p.map(a => a.map(v => v.toFixed(1)).join(' ')).join('L');
    const v = color === 'gitter' ? '--border' : color === 'text' ? '--text-primary' : LINE[color];
    this.out.push(color ? `<path d="${d}" style="fill:none;stroke:var(${v});stroke-width:${w}"/>` : `<path class="arr" fill="none" d="${d}"/>`);
  }
  fill(shape, color) { this.out.push(`<${shape} style="fill:var(${LINE[color]});stroke:none"/>`); }
  text(x, y, s, size = 16, color, bold, anchor = 'start') {
    this.texts.push(s);
    const cls = color === 'ts' ? 'ts' : bold ? 'th' : 't';
    const t = `<text class="${cls}" x="${x.toFixed(1)}" y="${(y + size * 0.35).toFixed(1)}" text-anchor="${anchor}" style="font-size:${size}px">${esc(s)}</text>`;
    this.out.push(CLS[color] ? `<g class="${CLS[color]}">${t}</g>` : t);
  }
}

/** One unbreakable word; fractions such as 3/2 are stacked. */
class Wort {
  constructor(s, color, bold, size = 16) {
    Object.assign(this, { s, color, bold, size, parts: [] });
    let pos = 0;
    for (const m of s.matchAll(FRAC)) {
      if (m.index > pos) this.parts.push(s.slice(pos, m.index));
      this.parts.push([m[1], m[2]]);
      pos = m.index + m[0].length;
    }
    if (pos < s.length) this.parts.push(s.slice(pos));
    this.h = size * (this.parts.some(Array.isArray) ? 2.1 : 1.45);
    this.w = this.parts.reduce((t, p) => t + this.pw(p), 0);
  }
  pw(p) { return Array.isArray(p) ? Math.max(...p.map(k => width(k, this.size * 0.82, this.bold))) + 5 : width(p, this.size, this.bold); }
  draw(cv, x, y, color) {
    const c = color || this.color;
    for (const p of this.parts) {
      const w = this.pw(p);
      if (Array.isArray(p)) {
        const k = this.size * 0.82;
        cv.text(x + w / 2, y - k * 0.62, p[0], k, c, this.bold, 'middle');
        cv.text(x + w / 2, y + k * 0.66, p[1], k, c, this.bold, 'middle');
        cv.line([[x + 1, y], [x + w - 1, y]], 'text', 1.2);
      } else cv.text(x, y, p, this.size, c, this.bold);
      x += w;
    }
  }
}

/** Matrix or vector. o: aug (column index of the line), zeilen/spalten/zellen (index -> color), pivots, det, name. */
class Mat {
  constructor(rows, o = {}) {
    Object.assign(this, { zeilen: {}, spalten: {}, zellen: {}, pivots: [] }, o);
    this.cells = rows.map(r => r.map(x => new Wort(String(x), null, String(x) === '?')));
    const gap = rows[0].length < 6 ? 14 : 9;
    this.cw = T(this.cells).map(col => Math.max(24, Math.max(...col.map(c => c.w)) + gap));
    this.rh = Math.max(30, Math.max(...this.cells.flat().map(c => c.h)) + 6);
    this.extra = this.aug != null ? 8 : 0;
    this.w = this.cw.reduce((a, b) => a + b, 0) + this.extra + 14;
    this.body = this.rh * rows.length;
    this.h = this.body + 8 + (this.name ? 36 : 0);
  }
  draw(cv, x, y, color) {
    const top = y - this.body / 2 - 1, bot = y + this.body / 2 + 1, xs = [];
    let cx = x + 7, ax = null;
    this.cw.forEach((w, j) => {
      if (j === this.aug) { ax = cx + 4; cx += this.extra; }
      xs.push(cx);
      cx += w;
    });
    for (const j in this.spalten) cv.rect(xs[j] + 1.5, top + 2, this.cw[j] - 3, this.body - 2, this.spalten[j]);
    for (const i in this.zeilen) cv.rect(x + 6, top + 2 + i * this.rh, this.w - 12, this.rh - 2, this.zeilen[i]);
    if (ax != null) cv.line([[ax, top], [ax, bot]]);
    this.cells.forEach((r, i) => r.forEach((c, j) => {
      const yy = top + 1 + (i + 0.5) * this.rh, box = this.zellen[i + ',' + j];
      if (box) cv.rect(xs[j] + 1.5, yy - this.rh / 2 + 1.5, this.cw[j] - 3, this.rh - 3, box);
      if (this.pivots.includes(i + ',' + j)) cv.rect(xs[j] + 1.5, yy - this.rh / 2 + 2, this.cw[j] - 3, this.rh - 4, null, 'gelb');
      c.draw(cv, xs[j] + (this.cw[j] - c.w) / 2, yy, c.bold ? 'rot' : box || this.zeilen[i] || this.spalten[j] || color);
    }));
    for (const [bx, s] of [[x + 2, 1], [x + this.w - 2, -1]]) {
      const k = this.det ? 0 : 5 * s;
      cv.line([[bx + k, top], [bx, top], [bx, bot], [bx + k, bot]]);
    }
    if (this.name) cv.text(x + this.w / 2, bot + 10, this.name, 13, 'ts', false, 'middle');
  }
}

const OPS = ['=', '+', '−', '·'];
const split = s => s.split(/\s+/).filter(Boolean);

function flow(items, avail) {
  const lines = [];
  let cur = [], w = 0;
  for (const it of items) {
    if (cur.length && w + 6 + it.w > avail) {
      const last = cur[cur.length - 1];
      // an operator at the line end moves to the next line
      const carry = cur.length > 1 && OPS.includes(last.s) ? [cur.pop()] : [];
      lines.push(cur);
      cur = carry;
      w = carry.reduce((t, c) => t + c.w, 0);
    }
    w += it.w + (cur.length ? 6 : 0);
    cur.push(it);
  }
  if (cur.length) lines.push(cur);
  return lines;
}

/** One line of text and matrices. Items: string, [text, color] or Mat. */
class Zeile {
  constructor(items, o = {}) {
    const { size = 16, color = null, bold = false, mitte = false } = o;
    this.mitte = mitte;
    this.items = [].concat(items instanceof Mat ? [items] : items).flatMap(it => {
      if (it instanceof Mat) return [it];
      if (it && it.farbe) return split(it.text).map(w => new Wort(w, it.farbe, true, size));
      return split(it).map(w => new Wort(w, color, bold, size));
    });
  }
  need() { return Math.max(0, ...this.items.map(i => i.w)); }
  place(cv, x, y, avail, color) {
    for (const ln of flow(this.items, avail)) {
      const h = Math.max(...ln.map(i => i.h)), tot = ln.reduce((t, i) => t + i.w, 0) + 6 * (ln.length - 1);
      let cx = this.mitte ? x + (avail - tot) / 2 : x;
      for (const it of ln) { it.draw(cv, cx, y + h / 2, it.color ? null : color); cx += it.w + 6; }
      y += h + 2;
    }
    return y;
  }
}
const Z = (items, o) => new Zeile(items, o);
const M_ = (...items) => new Zeile(items, { mitte: true });
const Titel = s => new Zeile(s, { size: 17, bold: true });
const Notiz = s => new Zeile(s, { size: 13, color: 'ts' });
const farbig = (text, farbe) => ({ text, farbe });

class Kasten {
  constructor(farbe, zeilen) { this.farbe = farbe; this.lines = zeilen.map(z => (z instanceof Zeile ? z : new Zeile(z))); }
  need() { return Math.max(...this.lines.map(z => z.need())) + 24; }
  place(cv, x, y, avail) {
    const dry = new Canvas();
    let end = y + 8, yy = y + 8;
    for (const z of this.lines) end = z.place(dry, x + 12, end, avail - 24);
    cv.rect(x, y, avail, end + 6 - y, this.farbe, null, 8);
    for (const z of this.lines) yy = z.place(cv, x + 12, yy, avail - 24, this.farbe);
    return end + 6;
  }
}
const K = (farbe, zeilen) => new Kasten(farbe, zeilen);

/** 2D plot. geraden: [a, b, c, color, label] for a*x + b*y = c; pfeile: [x0, y0, x1, y1, color, label]; punkte: [x, y, color, label]. */
class Plot {
  constructor({ geraden = [], pfeile = [], punkte = [] }) {
    Object.assign(this, { geraden, pfeile, punkte });
    const v = pfeile.flatMap(p => p.slice(0, 4)).concat(punkte.flatMap(p => p.slice(0, 2))).map(Math.abs);
    for (const [a, b, c] of geraden) for (const k of [a, b]) if (k && Math.abs(c / k) < 12) v.push(Math.abs(c / k));
    this.r = Math.max(3, Math.ceil(Math.max(...(v.length ? v : [3])) + 0.6));
  }
  need() { return 300; }
  place(cv, x, y, avail) {
    const size = Math.min(avail, 328), r = this.r, u = size / (2 * r), legend = [];
    x += (avail - size) / 2;
    const y0 = y, X = v => x + (v + r) * u, Y = v => y0 + (r - v) * u, step = Math.max(1, Math.ceil(r / 6));
    for (let k = -Math.floor(r / step) * step; k <= r; k += step) {
      cv.line([[X(k), Y(-r)], [X(k), Y(r)]], 'gitter', 0.8);
      cv.line([[X(-r), Y(k)], [X(r), Y(k)]], 'gitter', 0.8);
      if (k) {
        cv.text(X(k), Y(0) + 9, minus(k), 11, 'ts', false, 'middle');
        cv.text(X(0) - 5, Y(k), minus(k), 11, 'ts', false, 'end');
      }
    }
    cv.line([[X(-r), Y(0)], [X(r), Y(0)]]);
    cv.line([[X(0), Y(-r)], [X(0), Y(r)]]);
    cv.text(X(r) - 2, Y(0) - 10, 'x₁', 13, 'ts', false, 'end');
    cv.text(X(0) + 6, Y(r) + 8, 'x₂', 13, 'ts');
    for (const [a, b, c, col, lab] of this.geraden) {
      const p = [];  // intersections with the frame
      for (const s of [-r, r]) {
        if (b && Math.abs((c - a * s) / b) <= r) p.push([s, (c - a * s) / b]);
        if (a && Math.abs((c - b * s) / a) <= r) p.push([(c - b * s) / a, s]);
      }
      p.sort((s, t) => s[0] - t[0] || s[1] - t[1]);
      if (p.length > 1) cv.line([p[0], p[p.length - 1]].map(k => [X(k[0]), Y(k[1])]), col, 2.6);
      legend.push([lab, col]);
    }
    for (const [x0, y1, x2, y2, col, lab] of this.pfeile) {
      const ax = X(x0), ay = Y(y1), bx = X(x2), by = Y(y2), n = Math.hypot(bx - ax, by - ay);
      if (n < 1) continue;
      const dx = (bx - ax) / n, dy = (by - ay) / n;
      cv.line([[ax, ay], [bx - 8 * dx, by - 8 * dy]], col, 2.8);
      const tip = [[bx, by], [bx - 11 * dx - 5 * dy, by - 11 * dy + 5 * dx], [bx - 11 * dx + 5 * dy, by - 11 * dy - 5 * dx]];
      cv.fill(`polygon points="${tip.map(k => k.map(v => v.toFixed(1)).join()).join(' ')}"`, col);
      legend.push([lab, col]);
    }
    for (const [px, py, col, lab] of this.punkte) {
      cv.fill(`circle cx="${X(px).toFixed(1)}" cy="${Y(py).toFixed(1)}" r="5"`, col);
      legend.push([lab, col]);
    }
    y += size + 8;
    for (const [lab, col] of legend) {
      cv.line([[x, y + 12], [x + 20, y + 12]], col, 3.5);
      y = Z([farbig(lab, col)]).place(cv, x + 28, y, size - 28);
    }
    return y;
  }
}

/** Lay out blocks; the picture grows when a matrix is wider than the phone width. */
function scene(blocks) {
  const W = Math.max(W0, ...blocks.map(b => b.need() + 2 * PAD)), cv = new Canvas();
  let y = 6;
  for (const b of blocks) y = b.place(cv, PAD, y, W - 2 * PAD) + 8;
  return { cv, W, H: y };
}

// ---------- input and formatting helpers ----------

const fail = t => { throw new Error(t); };
const passt = (ok, t) => { if (!ok) fail(t); };

function zahl(s) {
  const m = /^([-−+]?)(\d+)(?:[.,](\d+))?(?:\/(\d+))?$/.exec(s);
  if (!m || m[4] && !+m[4]) fail(`'${s}' ist keine Zahl. Erlaubt: 3, -2, 1/2, 0.5. Für Variablen nimm 'frei'.`);
  const k = m[3] || '', n = BigInt(m[2] + k);
  return new Q(new F(m[1] && m[1] !== '+' ? -n : n, 10n ** BigInt(k.length) * BigInt(m[4] || 1)));
}
function matrix(s) {
  const M = s.split(';').filter(r => r.trim()).map(r => split(r).map(zahl));
  passt(M.length && M.every(r => r.length === M[0].length), `Die Zeilen von '${s}' sind verschieden lang oder leer.`);
  return M;
}
const vektor = s => { const M = matrix(s); return M.length === 1 ? M[0] : M.map(r => r[0]); };

const kl = x => { x = q(x); return x.negative || x.compound ? `(${x})` : String(x); };
const zn = i => 'Z' + sub(i + 1);
const vr = j => 'x' + sub(j + 1);
const vars = n => range(n).map(vr);
const fz = i => ROWCOL[i % ROWCOL.length];
const bunt = n => Object.fromEntries(range(n).map(i => [i, fz(i)]));
const summe = (u, v) => u.map((x, i) => `${kl(x)}·${kl(v[i])}`).join(' + ');
const alle = (n, f) => Object.fromEntries(range(n).map(j => [j, f]));
const diagF = (n, f) => Object.fromEntries(range(n).map(j => [j + ',' + j, f]));

function terme(koeff, namen) {
  let out = '';
  koeff.forEach((k, i) => {
    if (!k.nz) return;
    const neg = k.negative && !k.compound, a = neg ? k.neg() : k, t = (a.eq(1) ? '' : kl(a)) + namen[i];
    out += out ? (neg ? ' − ' : ' + ') + t : (neg ? '−' : '') + t;
  });
  return out || '0';
}
function wurzel(x, hide) {
  x = q(x);
  const roh = x.compound || x.a.d > 1n || x.negative ? `√(${x})` : `√${x}`, wert = String(sqrt(x));
  return wert === roh ? roh : `${roh} = ${hide ? '?' : wert}`;
}
const spalte = (v, farbe, name) => new Mat(v.map(x => [x]), { spalten: farbe ? { 0: farbe } : {}, name });
const fragen = n => range(n).map(() => '?');
const sp = (v, h, farbe) => spalte(h ? fragen(v.length) : v, farbe);
const off = (M, h) => (h ? M.map(r => fragen(r.length)) : M);
const oder = (x, h) => (h ? '?' : String(x));
const mitB = (A, b) => A.map((r, i) => r.concat([b[i]]));

/** [n, w]: the unit vector of v is 1/√n · w with small integers in w. */
function normFaktor(v) {
  if (!v.every(x => x.rational)) return [null, v];
  const den = v.reduce((d, x) => d * x.a.d / gcd(d, x.a.d), 1n), w = v.map(x => x.a.n * (den / x.a.d));
  const g = w.reduce((a, b) => gcd(a, b), 0n) || 1n, u = w.map(k => new Q(new F(k / g)));
  return [dot(u, u), u];
}
const ganz = v => normFaktor(v)[1];
function einheit(v, farbe, h) {
  const [n, w] = normFaktor(v);
  if (n === null) return [`1/√(${dot(v, v)}) ·`, spalte(v, farbe)];
  const [s, d] = splitSquare(n.a.n), f = d === 1n ? (s === 1n ? '' : `1/${s} ·`) : `1/${s === 1n ? '' : s}√${d} ·`;
  return (f ? [h ? '?' : f] : []).concat([sp(w, h, farbe)]);
}

// ---------- shared step builders; a step is [title, hidden => blocks] ----------

function gaussSchritte(A, aug, jordan, extra) {
  const [steps, R, piv] = rowReduce(A, aug, jordan), out = [];
  for (const s of steps) {
    const { i, p, f } = s;
    let op, info, neu = [i];
    if (s.kind === 'swap') {
      op = `${zn(i)} ↔ ${zn(p)}`;
      info = `Beim Pivot steht 0. Darum die Zeilen ${i + 1} und ${p + 1} tauschen.`;
      neu = [i, p];
    } else if (s.kind === 'scale') {
      op = `${zn(i)} → ${kl(f)}·${zn(i)}`;
      info = `Pivot auf 1 bringen: Zeile ${i + 1} mal ${f}`;
    } else {
      const g = f.negative ? f.neg() : f;
      op = `${zn(i)} → ${zn(i)} ${f.negative ? '+' : '−'} ${g.eq(1) ? '' : kl(g) + '·'}${zn(p)}`;
      info = `Ziel: 0 in Zeile ${i + 1}, Spalte ${s.c + 1}`;
    }
    out.push([op, h => {
      const { before, after } = s, farben = { [p]: 'blau' }, rot = {};
      neu.forEach(k => { farben[k] = 'rot'; rot[k] = 'rot'; });
      const rech = [Z(op, { size: 17, bold: true })];
      if (s.kind === 'add') {
        const g = f.negative ? f.neg() : f;
        for (let j = s.c; j < before[i].length; j++) rech.push(`${before[i][j]} ${f.negative ? '+' : '−'} ${kl(g)}·${kl(before[p][j])} = ${oder(after[i][j], h)}`);
      } else if (s.kind === 'scale') before[i].forEach((a, j) => { if (a.nz) rech.push(`${kl(a)}·${kl(f)} = ${oder(after[i][j], h)}`); });
      return [Notiz(info), M_(new Mat(before, { aug, zeilen: farben, pivots: s.kind === 'add' ? [p + ',' + s.c] : [] })), K('rot', rech),
        M_(new Mat(after.map((r, k) => (h && neu.includes(k) ? fragen(r.length) : r)), { aug, zeilen: rot }))].concat(extra ? extra(s, h) : []);
    }]);
  }
  return [out, R, piv];
}

function probeBloecke(A, x, b, h, ohneX) {
  return A.map((r, i) => {
    if (ohneX) return K(fz(i), [terme(r, vars(x.length)) + ` = ${b[i]} ?`]);
    const y = dot(r, x);
    return K(fz(i), [`${summe(r, x)} = ${oder(y, h)}`, `soll ${b[i]} sein` + (h ? '' : y.eq(b[i]) ? ' ✓' : ' ✗')]);
  });
}

function loesungSchritte(A, b) {
  const n = A[0].length, [st, R, piv] = gaussSchritte(mitB(A, b), n);
  const wi = R.findIndex(r => !r.slice(0, n).some(x => x.nz) && r[n].nz);
  if (wi >= 0) {
    st.push(['Lösbarkeit prüfen', h => [M_(new Mat(R, { aug: n, zeilen: { [wi]: 'rot' } })),
      K('rot', [`Zeile ${wi + 1}: 0 = ${R[wi][n]}`, h ? 'Also: ?' : 'Das ist nie erfüllt, also gibt es keine Lösung.'])]]);
    return st;
  }
  if (piv.length === n) {
    const x = range(n).map(() => O);
    for (let i = n - 1; i >= 0; i--) {
      const js = range(i + 1, n).filter(j => R[i][j].nz), rest = js.reduce((s, j) => s.add(R[i][j].mul(x[j])), O);
      x[i] = R[i][n].sub(rest).div(R[i][i]);
      const xi = x[i], ein = js.map(j => `${kl(R[i][j])}·${kl(x[j])}`).join(' + ');
      st.push([`Rückwärts einsetzen: Zeile ${i + 1}`, h => {
        const ln = [terme(R[i].slice(0, n), vars(n)) + ` = ${R[i][n]}`], d = R[i][i];
        if (js.length) {
          const kopf = d.eq(1) ? '' : d.eq(-1) ? '−' : String(d);
          ln.push(`${kopf}${vr(i)} + ${ein} = ${R[i][n]}`, `${kopf}${vr(i)} = ${oder(R[i][n].sub(rest), h)}`);
        }
        if (!d.eq(1) || ln.length === 1) ln.push([farbig(`${vr(i)} = ${oder(xi, h)}`, 'rot')]);
        return [M_(new Mat(R, { aug: n, zeilen: { [i]: fz(i) } })), K(fz(i), ln)];
      }]);
    }
    st.push(['Lösung und Probe', h => [M_('x =', sp(x, h, 'gelb')), ...probeBloecke(A, x, b, h, h)]]);
    return st;
  }
  const [st2, RR] = gaussSchritte(R, n, true), xp = range(n).map(() => O);
  piv.forEach((c, r) => { xp[c] = RR[r][n]; });
  return st.concat(st2, allgemein(RR, n, piv, xp, nullspace(A)));
}

function allgemein(RR, n, piv, xp, N) {
  const frei = range(n).filter(j => !piv.includes(j)), aug = RR[0].length > n ? n : null, namen = 'cdefgh';
  const spalten = Object.fromEntries(range(n).map(j => [j, piv.includes(j) ? 'blau' : 'gelb'])), nz = L => L.map(vr).join(', ') || 'keine';
  const bild = () => M_(new Mat(RR, { aug, spalten }));
  const out = [['Pivot- und freie Spalten', h => [bild(),
    K('blau', ['Pivot-Variablen: ' + oder(nz(piv), h), 'Rang = ' + oder(piv.length, h)]),
    K('gelb', ['Freie Variablen: ' + oder(nz(frei), h), `Anzahl = n − Rang = ${n} − ${oder(piv.length, h)} = ${oder(frei.length, h)}`])]]];
  if (xp) out.push(['Spezielle Lösung xp', h => [Notiz('Alle freien Variablen = 0 setzen und ablesen'), bild(), M_('xp =', sp(xp, h, 'gruen'))]]);
  frei.forEach((j, k) => out.push([`Nullraum-Vektor zu ${vr(j)}`, h => [
    Notiz(`${vr(j)} = 1 setzen, alle anderen freien Variablen = 0, rechte Seite = 0`), M_(new Mat(RR.map(r => r.slice(0, n)), { spalten })),
    M_(spalte(h ? range(n).map(i => (i === j ? '1' : frei.includes(i) ? '0' : '?')) : N[k], 'gelb'))]]));
  out.push([xp ? 'Allgemeine Lösung' : 'Nullraum N(A)', h => {
    const it = ['x ='];
    if (xp) it.push(sp(xp, h, 'gruen'));
    N.forEach((v, k) => { if (it.length > 1) it.push('+'); it.push(namen[k % 6] + ' ·', sp(v, h, 'gelb')); });
    if (it.length === 1) it.push(spalte(fragen(n).map(() => 0)));
    return [Z(it), Notiz(N.length ? 'Beliebige reelle Zahlen: ' + [...namen.slice(0, N.length)].join(', ') : 'Der Nullraum enthält nur den Nullvektor.')];
  }]);
  return out;
}

// ---------- commands: (args, options) => [title, task blocks, steps] ----------

const B = {};
const quad = (A, t) => passt(A.length === A[0].length, t);
const gleich = (A, b) => passt(A.length === b.length, 'A und b haben verschieden viele Zeilen.');

B.lgs = a => {
  const A = matrix(a[0]), b = vektor(a[1]), n = A[0].length;
  gleich(A, b);
  const gl = () => A.map((r, i) => K(fz(i), [terme(r, vars(n)) + ` = ${b[i]}`]));
  return ['Gleichungssystem', gl(), [['Erweiterte Matrix (A | b)', h => [...gl(), M_(new Mat(off(mitB(A, b), h), { aug: n, zeilen: bunt(A.length) }))]]]];
};

B.gauss = (a, o) => {
  const A = matrix(a[0]), b = a[1] ? vektor(a[1]) : null, n = b ? A[0].length : null;
  if (b) gleich(A, b);
  const Ab = b ? mitB(A, b) : A;
  return ['Gauß-Elimination', [M_(new Mat(Ab, { aug: n, zeilen: bunt(A.length) }))], b && !o.rref ? loesungSchritte(A, b) : gaussSchritte(Ab, n, o.rref)[0]];
};

B.matvec = (a, o) => {
  const A = matrix(a[0]), x = vektor(a[1]), m = A.length, n = A[0].length;
  passt(n === x.length, `A hat ${n} Spalten, der Vektor hat ${x.length} Einträge. Das passt nicht.`);
  const y = A.map(r => dot(r, x));
  if (o.sicht !== 'spalte') return ['Matrix mal Vektor', [M_(new Mat(A, { zeilen: bunt(m) }), '·', spalte(x, 'gelb'), '=', spalte(fragen(m)))],
    range(m).map(i => [`Eintrag ${i + 1}: Zeile ${i + 1} mal Vektor`, h => [
      M_(new Mat(A, { zeilen: { [i]: fz(i) } }), '·', spalte(x, 'gelb'), '=', new Mat(y.map((v, k) => [k < i || k === i && !h ? v : k === i ? '?' : '·']), { zellen: { [i + ',0']: fz(i) } })),
      K(fz(i), [`Zeile ${i + 1} mal x`, `${summe(A[i], x)} = ${oder(y[i], h)}`]), Notiz('Paarweise malnehmen, dann addieren')]])];
  const S = T(A), P = S.map((c, j) => c.map(e => x[j].mul(e)));
  const kombi = (V, mitX, h) => M_(...V.flatMap((v, j) => [...(j ? ['+'] : []), ...(mitX ? [farbig(`${kl(x[j])} ·`, fz(j))] : []), sp(v, h, fz(j))]));
  const auf = () => M_(new Mat(A, { spalten: bunt(n) }), '·', spalte(x), '=', spalte(fragen(m)));
  return ['Matrix mal Vektor', [auf()], [
    ['Spalten mit x gewichten', h => [auf(), h ? Z('Jede Spalte bekommt ihren Faktor aus x: ?') : kombi(S, true)]],
    ['Spalten vervielfachen', h => [kombi(S, true), M_('='), kombi(P, false, h)]],
    ['Spalten addieren', h => [kombi(P), M_('=', sp(y, h, 'gelb'))]]]];
};

B.matmul = a => {
  const A = matrix(a[0]), C0 = matrix(a[1]), m = A.length, n = A[0].length, p = C0[0].length;
  if (n !== C0.length) return ['Matrix mal Matrix', [M_(new Mat(A), '·', new Mat(C0))], [['Größen prüfen', h => [M_(new Mat(A), '·', new Mat(C0)),
    K('rot', [`(${m}×${n}) · (${C0.length}×${p})`, h ? 'Geht das?' : `Innen steht ${n} und ${C0.length}: Das Produkt gibt es nicht.`])]]]];
  const C = mul(A, C0), st = [];
  for (const i of range(m)) for (const j of range(p)) st.push([`Zeile ${i + 1} mal Spalte ${j + 1}`, h => {
    const k = i * p + j, res = C.map((r, s) => r.map((v, t) => { const l = s * p + t; return l < k || l === k && !h ? v : l === k ? '?' : '·'; }));
    return [Notiz(`Größe: (${m}×${n}) · (${n}×${p}) = (${m}×${p})`), M_(new Mat(A, { zeilen: { [i]: fz(i) } }), '·', new Mat(C0, { spalten: { [j]: 'gelb' } })),
      K(fz(i), [`Zeile ${i + 1} mal Spalte ${j + 1}`, `${summe(A[i], C0.map(r => r[j]))} = ${oder(C[i][j], h)}`]), M_('=', new Mat(res, { zellen: { [i + ',' + j]: fz(i) } }))];
  }]);
  return ['Matrix mal Matrix', [M_(new Mat(A, { zeilen: bunt(m) }), '·', new Mat(C0)), M_('=', new Mat(off(C, true)))], st];
};

B.inverse = a => {
  const A = matrix(a[0]), n = A.length;
  quad(A, 'Eine Inverse gibt es nur für quadratische Matrizen.');
  const E = eye(n), AI = A.map((r, i) => r.concat(E[i])), auf = [M_(new Mat(AI, { aug: n })), Notiz('Ziel: links die Einheitsmatrix, dann steht rechts A⁻¹')];
  const rang = rowReduce(AI, n)[2].length;
  if (rang < n) {
    const [st, U] = gaussSchritte(AI, n);
    st.push(['Invertierbar?', h => [M_(new Mat(U, { aug: n, zeilen: { [n - 1]: 'rot' } })), K('rot', [`Pivots: ${oder(rang, h)} von ${n}`,
      h ? 'Also: ?' : 'Links fehlt ein Pivot. A ist singulär, es gibt keine Inverse.'])]]);
    return ['Inverse mit (A | I)', auf, st];
  }
  const [st, R] = gaussSchritte(AI, n, true), V = R.map(r => r.slice(n)), gr = alle(n, 'gruen');
  st.push(['Inverse ablesen', h => [M_(new Mat(R, { aug: n, spalten: Object.fromEntries(range(n, 2 * n).map(j => [j, 'gruen'])) })), M_('A⁻¹ =', new Mat(off(V, h), { spalten: gr }))]]);
  st.push(['Probe: A · A⁻¹ = I', h => [M_(new Mat(A), '·', new Mat(V, { spalten: gr }), '=', new Mat(off(E, h)))].concat(h ? [] : [Notiz('Einheitsmatrix, also stimmt die Inverse ✓')])]);
  return ['Inverse mit (A | I)', auf, st];
};

B.probe = a => {
  const A = matrix(a[0]), x = vektor(a[1]), b = vektor(a[2]);
  passt(A[0].length === x.length && A.length === b.length, 'Die Größen von A, x und b passen nicht zusammen.');
  const auf = () => M_(new Mat(A, { zeilen: bunt(A.length) }), '·', spalte(x, 'gelb'), '=', spalte(b), '?'), ok = A.every((r, i) => dot(r, x).eq(b[i]));
  return ['Probe durch Einsetzen', [auf()], [['Einsetzen', h => [auf(), ...probeBloecke(A, x, b, h),
    ...(h ? [] : [Z(ok ? 'Alle Zeilen passen ✓' : 'Mindestens eine Zeile passt nicht ✗', { bold: true })])]]]];
};

B.lu = a => {
  const A = matrix(a[0]), n = A.length;
  quad(A, 'A muss hier quadratisch sein.');
  const perm = range(n), M = copy(A);
  for (;;) {  // find the row order that needs no further swaps
    const s = rowReduce(M)[0].find(t => t.kind === 'swap');
    if (!s) break;
    [M[s.i], M[s.p]] = [M[s.p], M[s.i]];
    [perm[s.i], perm[s.p]] = [perm[s.p], perm[s.i]];
  }
  const P = perm.map(k => range(n).map(j => q(j === k ? 1 : 0))), tausch = perm.some((k, i) => k !== i), L = eye(n), stand = {}, st0 = [], roh = rowReduce(M)[0];
  if (tausch) st0.push(['Zeilen tauschen', h => [Notiz('Ohne Tausch stünde eine 0 beim Pivot. P merkt sich den Tausch.'), M_(new Mat(P), '·', new Mat(A), '=', new Mat(off(M, h)))]]);
  for (const s of roh) { L[s.i][s.p] = s.f; stand[s.i + ',' + s.c] = copy(L); }
  passt(roh.every(s => s.p === s.c), "Eine Spalte hat keinen Pivot. Diesen Sonderfall bitte mit 'gauss' und 'frei' zeigen.");
  const [st, U] = gaussSchritte(M, null, false, (s, h) => {
    const key = s.i + ',' + s.c;
    return [Z(['L bisher:', new Mat(stand[key].map((r, i) => r.map((x, j) => (h && i + ',' + j === key ? '?' : x))), { zellen: { [key]: 'gelb' } })]),
      Notiz('Der Faktor beim Abziehen kommt mit seinem Vorzeichen nach L.')];
  });
  st.push(['Ergebnis und Probe', h => [Z(['L =', new Mat(off(L, h)), 'U =', new Mat(off(U, h))]), Z(['L · U =', new Mat(off(mul(L, U), h)), h ? '' : tausch ? '= P · A ✓' : '= A ✓'])]]);
  return ['LU-Zerlegung', [M_('A =', new Mat(A)), M_(`Gesucht: ${tausch ? 'P · A' : 'A'} = L · U`)], st0.concat(st)];
};

B.nullraum = a => {
  const A = matrix(a[0]), [st, R, piv] = gaussSchritte(A, null, true);
  return ['Nullraum bestimmen', [M_(new Mat(A), '· x = 0')], st.concat(allgemein(R, A[0].length, piv, null, nullspace(A)))];
};

B.raeume = a => {
  const A = matrix(a[0]), m = A.length, n = A[0].length, [, R, piv] = rowReduce(A, null, true), r = piv.length;
  const arten = [['Spaltenraum C(A)', 'blau', piv.map(c => A.map(z => z[c])), 'r', r, m, 'Pivot-Spalten aus A selbst (nicht aus R)'],
    ['Zeilenraum C(Aᵀ)', 'gruen', R.slice(0, r), 'r', r, n, 'Zeilen ≠ 0 aus R'],
    ['Nullraum N(A)', 'gelb', nullspace(A), 'n − r', n - r, n, 'Spezielle Lösungen von A · x = 0'],
    ['Linker Nullraum N(Aᵀ)', 'lila', nullspace(T(A)), 'm − r', m - r, m, 'Spezielle Lösungen von Aᵀ · y = 0']];
  const sB = Object.fromEntries(piv.map(c => [c, 'blau']));
  const st = [['Rang ablesen', h => [Z(['A =', new Mat(A), 'R =', new Mat(R, { pivots: h ? [] : piv.map((c, i) => i + ',' + c) })]), K('grau', [`m = ${m}, n = ${n}, r = ${oder(r, h)}`])]]];
  for (const [name, f, basis, formel, dim, um, info] of arten) st.push([name, h => [Z(['A =', new Mat(A, { spalten: sB }), 'R =', new Mat(R)]),
    K(f, [`Dimension = ${formel} = ${oder(dim, h)}`, `liegt im ℝ${'⁰¹²³⁴⁵⁶⁷⁸⁹'[um]}`]), Notiz(info),
    Z(['Basis:'].concat(h ? ['?'] : basis.length ? basis.flatMap((v, i) => (i ? [',', spalte(v, f)] : [spalte(v, f)])) : ['keine, der Raum ist {0}']))]]);
  return ['Die vier Unterräume', [M_('A =', new Mat(A))], st];
};

B.skalar = a => {
  const u = vektor(a[0]), v = vektor(a[1]);
  passt(u.length === v.length, 'Die Vektoren sind verschieden lang.');
  const s = dot(u, v), uu = dot(u, u), vv = dot(v, v), lang = (w, n) => `‖${n}‖ = √(${w.map(x => kl(x) + '²').join(' + ')})`;
  const auf = () => M_('a =', spalte(u, 'blau'), 'b =', spalte(v, 'gelb'));
  const st = [['Skalarprodukt', h => [auf(), K('lila', ['⟨a, b⟩ = Summe der Produkte', `${summe(u, v)} = ${oder(s, h)}`]),
    Notiz(h || s.nz ? 'Ergebnis 0 bedeutet: a und b stehen senkrecht aufeinander' : 'Ergebnis 0: a ⊥ b')]],
  ['Längen', h => [auf(), K('blau', [lang(u, 'a'), `= ${wurzel(uu, h)}`]), K('gelb', [lang(v, 'b'), `= ${wurzel(vv, h)}`])]]];
  if (uu.nz && vv.nz) {
    const c = s.div(sqrt(uu.mul(vv)));
    st.push(['Winkel', h => [auf(), K('gruen', ['cos φ = ⟨a, b⟩ geteilt durch ‖a‖ · ‖b‖', `cos φ = ${s} : (${sqrt(uu)} · ${sqrt(vv)})`, `= ${oder(c, h)}`])]]);
  }
  return ['Skalarprodukt und Länge', [auf()], st];
};

B.projektion = a => {
  const u = vektor(a[0]), b = vektor(a[1]);
  passt(u.length === b.length && u.some(x => x.nz), 'a und b müssen gleich lang sein und a ≠ 0.');
  const ab = dot(u, b), aa = dot(u, u), x = ab.div(aa), p = u.map(k => x.mul(k)), e = b.map((k, i) => k.sub(p[i]));
  const auf = () => M_('a =', spalte(u, 'blau'), 'b =', spalte(b, 'gelb'));
  const st = [['Faktor x', h => [auf(), K('lila', ['x = ⟨a, b⟩ geteilt durch ⟨a, a⟩', `⟨a, b⟩ = ${summe(u, b)} = ${oder(ab, h)}`, `⟨a, a⟩ = ${summe(u, u)} = ${oder(aa, h)}`, `x = ${h ? '?' : `${ab} : ${aa} = ${x}`}`])]],
    ['Projektion p = x · a', h => [M_(`p = ${kl(x)} ·`, spalte(u, 'blau'), '=', sp(p, h, 'gruen'))]],
    ['Fehlervektor e und Probe', h => [M_('e = b − p =', spalte(b, 'gelb'), '−', spalte(p, 'gruen'), '=', sp(e, h, 'rot')), K('rot', ['Probe: e ⊥ a', h ? '⟨a, e⟩ = ?' : `⟨a, e⟩ = ${summe(u, e)} = 0 ✓`])]]];
  if (u.length === 2) {
    const [fu, fb, fp] = [u, b, p].map(v => v.map(k => k.num()));
    st.push(['Zeichnung', h => [new Plot({ pfeile: [[0, 0, ...fu, 'blau', 'a'], [0, 0, ...fb, 'gelb', 'b']].concat(h ? [] : [[0, 0, ...fp, 'gruen', 'p'], [...fp, ...fb, 'rot', 'e = b − p']]) })]]);
  }
  return ['Projektion auf einen Vektor', [auf(), Notiz('Gesucht: p, der Schatten von b auf der Geraden durch a')], st];
};

B.quadrate = a => {
  const A = matrix(a[0]), b = vektor(a[1]);
  gleich(A, b);
  const At = T(A), N = mul(At, A), r = At.map(k => dot(k, b));
  passt(detOf(N).nz, 'Die Spalten von A sind linear abhängig, die Normalengleichung hat keine eindeutige Lösung.');
  const x = inverseOf(N).map(k => dot(k, r)), p = A.map(k => dot(k, x)), e = b.map((k, i) => k.sub(p[i]));
  const st = [['AᵀA berechnen', h => [M_(new Mat(At, { name: 'Aᵀ' }), '·', new Mat(A, { name: 'A' })), M_('AᵀA =', new Mat(off(N, h)))]],
    ['Aᵀb berechnen', h => [M_(new Mat(At, { name: 'Aᵀ' }), '·', spalte(b, 'gelb', 'b')), M_('Aᵀb =', sp(r, h))]]];
  for (const [t, f] of loesungSchritte(N, r).slice(0, -1)) st.push(['Normalengleichung: ' + t, f]);
  st.push(['Projektion p und Fehler e', h => [Z(['p = A · x =', new Mat(A), '·', spalte(x), '=', sp(p, h, 'gruen')]), Z(['e = b − p =', sp(e, h, 'rot')])].concat(h ? [] : [Notiz('Probe: Aᵀ · e = 0 ✓')])]);
  return ['Kleinste Quadrate', [M_('A =', new Mat(A), 'b =', spalte(b, 'gelb')), M_('Normalengleichung: AᵀA · x = Aᵀb')], st];
};

B.qr = a => {
  const S = T(matrix(a[0])), n = S.length, W = [], st = [], nm = i => 'a' + sub(i + 1), nt = i => 'ã' + sub(i + 1);
  S.forEach((v, i) => {
    const fs = W.map(w => dot(w, v).div(dot(w, w))), vor = W.slice();
    const neu = vor.reduce((s, w, j) => s.map((p, k) => p.sub(fs[j].mul(w[k]))), v);
    passt(neu.some(x => x.nz), `Spalte ${i + 1} ist von den vorigen Spalten linear abhängig.`);
    st.push([i ? `${nt(i)}: senkrecht machen` : `${nt(0)} wählen`, h => {
      if (!i) return [Notiz('Der erste Vektor bleibt, wie er ist.'), M_(`${nt(0)} = ${nm(0)} =`, sp(v, h, fz(0)))];
      const it = [nt(i) + ' =', spalte(v, fz(i))];
      vor.forEach((w, j) => it.push(h ? '− ? ·' : `− ${kl(fs[j])} ·`, spalte(w, fz(j))));
      return [...vor.map((w, j) => K(fz(j), [`⟨${nt(j)}, ${nm(i)}⟩ = ${oder(dot(w, v), h)}`, `⟨${nt(j)}, ${nt(j)}⟩ = ${oder(dot(w, w), h)}`, `Faktor = ${oder(fs[j], h)}`])),
        Z([...it, '=', sp(neu, h, fz(i))]), Notiz('Von jedem Vektor den Anteil in Richtung der vorigen abziehen')];
    }]);
    W.push(neu);
  });
  const len = W.map(w => sqrt(dot(w, w))), R = range(n).map(i => range(n).map(j => (j >= i ? dot(W[i], S[j]).div(len[i]) : O)));
  st.push(['Normieren auf Länge 1', h => W.flatMap((w, i) => [K(fz(i), [`‖${nt(i)}‖ = ${wurzel(dot(w, w), h)}`]), Z(['q' + sub(i + 1) + ' =', ...einheit(w, fz(i), h)])])]);
  st.push(['R = Qᵀ · A', h => [Notiz('Diagonale: Längen. Darüber: ⟨q, a⟩. Darunter: 0.'), M_('R =', new Mat(R.map((r, i) => r.map((x, j) => (j < i || !h ? x : '?')))))]]);
  return ['Gram-Schmidt und QR', [M_(...S.flatMap((v, i) => [nm(i) + ' =', spalte(v, fz(i))]))], st];
};

B.det = (a, o) => {
  const A = matrix(a[0]), n = A.length;
  quad(A, 'Die Determinante gibt es nur für quadratische Matrizen.');
  const D = detOf(A), art = o.methode || (n === 2 ? 'formel' : n === 3 ? 'kofaktor' : 'gauss');
  let st = [];
  if (art === 'formel') {
    passt(n === 2 || n === 3, 'Die Formel gibt es hier nur für 2×2 und 3×3.');
    if (n === 2) {
      const [[p, r], [s, t]] = A;
      st = [['a·d − c·b', h => [M_(new Mat(A, { zellen: { '0,0': 'blau', '1,1': 'blau', '0,1': 'rot', '1,0': 'rot' } })), K('blau', [`${kl(p)}·${kl(t)} = ${oder(p.mul(t), h)}`]),
        K('rot', [`${kl(s)}·${kl(r)} = ${oder(s.mul(r), h)}`]), Z('det(A) = ' + (h ? '?' : `${p.mul(t)} − ${kl(s.mul(r))} = ${D}`), { size: 17, bold: true })]]];
    } else {
      const pl = range(3).map(k => range(3).map(i => [i, (i + k) % 3])), mi = range(3).map(k => range(3).map(i => [i, (k - i + 3) % 3]));
      const pr = t => t.reduce((s, [i, j]) => s.mul(A[i][j]), I1), sm = L => L.reduce((s, t) => s.add(pr(t)), O);
      const teil = (vz, f, L) => h => [M_(...L.map(t => new Mat(A, { zellen: Object.fromEntries(t.map(c => [c.join(), f])) }))),
        K(f, [...L.map(t => `${vz} ${t.map(([i, j]) => kl(A[i][j])).join('·')} = ${oder(pr(t), h)}`), `Summe = ${oder(sm(L), h)}`])];
      st = [['Produkte mit Plus', teil('+', 'blau', pl)], ['Produkte mit Minus', teil('−', 'rot', mi)],
        ['Zusammenrechnen', h => [M_(new Mat(A)), Z(`det(A) = ${sm(pl)} − ${kl(sm(mi))} = ${oder(D, h)}`, { size: 17, bold: true })]]];
    }
  } else if (art === 'kofaktor') {
    const i = Number(o.zeile || 1) - 1, teile = [];
    passt(i >= 0 && i < n && n > 1, `Zeile ${i + 1} gibt es nicht.`);
    for (const j of range(n)) {
      const M = A.filter((_, r) => r !== i).map(r => r.filter((_, c) => c !== j)), m = detOf(M), vz = (i + j) % 2 ? '−' : '+', e = A[i][j];
      teile.push([vz, e, m]);
      st.push([`Eintrag in Spalte ${j + 1}`, h => {
        const zellen = {};
        for (const r of range(n)) for (const c of range(n)) if (r === i || c === j) zellen[r + ',' + c] = 'grau';
        zellen[i + ',' + j] = 'gelb';
        if (!e.nz) return [M_(new Mat(A, { zellen })), K('gelb', ['Eintrag 0: Dieser Summand fällt weg.'])];
        const z = [`Vorzeichen: (−1) hoch (${i + 1}+${j + 1}) = ${vz === '+' ? '+1' : '−1'}`];
        if (n === 3) z.push(`${kl(M[0][0])}·${kl(M[1][1])} − ${kl(M[1][0])}·${kl(M[0][1])} = ${oder(m, h)}`);
        return [Notiz(`Zeile ${i + 1} und Spalte ${j + 1} streichen`), M_(new Mat(A, { zellen })), Z([`${vz} ${kl(e)} · det`, new Mat(M, { det: true }), `= ${vz} ${kl(e)}·${oder(kl(m), h)}`]), K('gelb', z)];
      }]);
    }
    st.push(['Zusammenrechnen', h => [M_('det', new Mat(A)), K('gelb', [teile.map(([vz, e, m], k) => `${k || vz === '−' ? vz : ''} ${kl(e)}·${kl(m)}`).join(' ').trim() + ` = ${oder(D, h)}`])]]);
  } else {
    const [s, U] = gaussSchritte(A), sw = rowReduce(A)[0].filter(t => t.kind === 'swap').length;
    st = s.concat([['Diagonale multiplizieren', h => [M_(new Mat(U, { zellen: diagF(n, 'blau') })), K(sw ? 'rot' : 'grau', [`Zeilentausche: ${sw}, Vorzeichen ${sw % 2 ? '−' : '+'}`]),
      K('blau', [`det(A) = ${sw % 2 ? '− ' : ''}${range(n).map(i => kl(U[i][i])).join(' · ')} = ${oder(D, h)}`])]]]);
  }
  return ['Determinante', [M_('det', new Mat(A), '= ?')], st];
};

const HOCH = ['', 'λ', 'λ²', 'λ³', 'λ⁴', 'λ⁵'];
function poly(c) {
  const n = c.length - 1;
  let t = '';
  c.forEach((x, k) => {
    if (!x.nz) return;
    const a = x.negative ? x.neg() : x, s = (a.eq(1) && k < n ? '' : a) + (HOCH[n - k] ?? `λ^${n - k}`);
    t += t ? (x.negative ? ' − ' : ' + ') + s : (x.negative ? '−' : '') + s;
  });
  return t;
}
function eigenDaten(A) {
  const c = charpoly(A), al = roots(c), ew = al.filter((l, i) => al.findIndex(k => k.eq(l)) === i);
  if (ew.every(l => l.real)) ew.sort((s, t) => t.num() - s.num());
  return [c, ew.map(l => {
    const S = A.map((r, i) => r.map((x, j) => (i === j ? x.sub(l) : x)));
    return { l, viel: al.filter(k => k.eq(l)).length, S, V: nullspace(S).map(ganz) };
  })];
}

B.eigen = (a, o) => {
  const A = matrix(a[0]), n = A.length;
  quad(A, 'Eigenwerte gibt es nur für quadratische Matrizen.');
  const [c, E] = eigenDaten(A), sym = A.map((r, i) => r.map((x, j) => (i !== j ? x : x.nz ? `${x}−λ` : '−λ'))), liste = E.flatMap(e => range(e.viel).map(() => e.l));
  const st = [['Matrix A − λI', h => [Notiz('Von jedem Diagonaleintrag λ abziehen'), M_('A − λI =', new Mat(sym.map((r, i) => r.map((x, j) => (h && i === j ? '?' : x))), { zellen: diagF(n, 'gelb') }))]],
    ['Charakteristisches Polynom', h => {
      const f = x => (x.nz ? `(${x} − λ)` : '(−λ)'), ln = n === 2 ? [`${f(A[0][0])}·${f(A[1][1])} − ${kl(A[1][0])}·${kl(A[0][1])}`] : [];
      return [M_('det', new Mat(sym)), K('gelb', [...ln, `= ${h ? '?' : poly(c)}`]), Z('Nullstellen davon sind die Eigenwerte.')];
    }],
    ['Eigenwerte', h => {
      const bl = [K('gelb', [`${poly(c)} = 0`])];
      if (n === 2) {
        const p = A[0][0].add(A[1][1]).neg(), d = detOf(A), w = p.mul(p).div(4).sub(d);
        bl.push(K('grau', ['λ = −p/2 ± √((p/2)² − q)', `p = ${p}, q = ${d}`, `λ = ${p.div(-2)} ± ${h ? '√?' : wurzel(w).split(' = ')[0]}`]));
      }
      return [...bl, K('blau', h ? ['Eigenwerte: ?'] : liste.map((l, k) => `λ${sub(k + 1)} = ${l}`))];
    }]];
  for (const { l, S, V } of E) {
    st.push([`Eigenvektoren zu λ = ${l}`, h => [Notiz(`Nullraum von A − ${kl(l)}·I bestimmen`), M_(new Mat(S), '· s = 0'),
      Z(['Eigenvektor:', ...(h ? ['?'] : V.flatMap((v, i) => (i ? [',', spalte(v, 'gruen')] : [spalte(v, 'gruen')])))]), Notiz('Auch jedes Vielfache ≠ 0 ist ein Eigenvektor.')]]);
    if (l.real) st.push([`Probe zu λ = ${l}`, h => [M_(new Mat(A), '·', spalte(V[0], 'gruen'), '=', sp(A.map(r => dot(r, V[0])), h)),
      M_(`${kl(l)} ·`, spalte(V[0], 'gruen'), '=', sp(V[0].map(x => l.mul(x)), h)), ...(h ? [] : [Notiz('Beide Seiten gleich ✓')])]]);
  }
  if (o.diag) {
    const vs = E.flatMap(e => e.V.map(v => [e.l, v]));
    if (vs.length < n) st.push(['Diagonalisierbar?', h => [K('rot', [`Unabhängige Eigenvektoren: ${oder(vs.length, h)} von ${n}`, h ? 'Also: ?' : 'Nicht diagonalisierbar'])]]);
    else {
      const S = T(vs.map(v => v[1])), L = vs.map((v, i) => range(n).map(j => (i === j ? v[0] : O))), Si = inverseOf(S), spalten = bunt(n);
      st.push(['S und Λ aufstellen', h => [Notiz('Eigenvektoren als Spalten von S, Eigenwerte in gleicher Reihenfolge in Λ'), Z(['S =', new Mat(off(S, h), { spalten }), 'Λ =', new Mat(off(L, h), { spalten })])]],
        ['A = S · Λ · S⁻¹', h => [Z(['S⁻¹ =', new Mat(off(Si, h))]), M_(new Mat(S, { spalten }), '·', new Mat(L), '·', new Mat(off(Si, h)), '= A')]]);
    }
  }
  return ['Eigenwerte und Eigenvektoren', [M_('A =', new Mat(A))], st];
};

B.definit = a => {
  const A = matrix(a[0]), n = A.length;
  passt(n === A[0].length && A.every((r, i) => r.every((x, j) => x.eq(A[j][i]))), 'Die Matrix ist nicht symmetrisch.');
  passt(!rowReduce(A)[0].some(s => s.kind === 'swap'), "Hier ist ein Zeilentausch nötig, dann sagen die Pivots nichts über das Vorzeichen. Nimm 'eigen'.");
  const [st, U] = gaussSchritte(A), d = range(n).map(i => U[i][i]), pos = d.filter(x => x.num() > 0).length, neg = d.filter(x => x.num() < 0).length;
  const urteil = pos && neg ? 'indefinit' : pos === n ? 'positiv definit' : neg === n ? 'negativ definit' : !neg ? 'positiv semidefinit' : 'negativ semidefinit';
  st.push(['Vorzeichen der Pivots', h => [M_(new Mat(U, { zellen: diagF(n, 'blau') })), K('blau', [`Diagonale: ${d.join(', ')}`, `Also: ${h ? '?' : urteil}`])]]);
  return ['Definitheit', [M_('A =', new Mat(A))], st];
};

B.komplex = a => {
  passt(a.every(t => t.split(',').length === 2), 'So eingeben: komplex "2,3" "1,-1" für 2+3i und 1−i');
  const [[p, r], [s, t]] = a.map(x => x.split(',').map(k => zahl(k.trim()))), C = (x, y) => new Q(x.a, y.a, -1n), u = C(p, r), v = C(s, t), nn = s.mul(s).add(t.mul(t));
  const auf = () => [K('blau', [`z = ${u}`]), K('gelb', [`w = ${v}`])];
  const st = [['Addieren', h => [...auf(), K('gruen', [`z + w = (${p} + ${kl(s)}) + (${r} + ${kl(t)})i`, `= ${oder(u.add(v), h)}`])]],
    ['Multiplizieren', h => [...auf(), K('gruen', [`z · w = (${u}) · (${v})`, `Realteil: ${kl(p)}·${kl(s)} − ${kl(r)}·${kl(t)} = ${oder(p.mul(s).sub(r.mul(t)), h)}`,
      `Imaginärteil: ${kl(p)}·${kl(t)} + ${kl(r)}·${kl(s)} = ${oder(p.mul(t).add(r.mul(s)), h)}`]), Notiz('weil i² = −1')]],
    ['Betrag', h => [...auf(), K('blau', [`|z| = √(${kl(p)}² + ${kl(r)}²) = ${oder(sqrt(p.mul(p).add(r.mul(r))), h)}`])]]];
  if (v.nz) st.push(['Dividieren', h => [...auf(), Notiz('Oben und unten mit dem konjugierten Nenner malnehmen'), K('gruen', [`konjugiert: ${oder(v.conj(), h)}`,
    h ? 'Zähler: ?' : `Zähler: (${u}) · (${v.conj()}) = ${u.mul(v.conj())}`, `Nenner: ${kl(s)}² + ${kl(t)}² = ${oder(nn, h)}`, `z : w = ${oder(u.div(v), h)}`])]]);
  return ['Komplexe Zahlen', auf(), st];
};

B.svd = a => {
  const A = matrix(a[0]), m = A.length, n = A[0].length, At = T(A), G = mul(At, A);
  passt(A.flat().some(x => x.nz), 'Die Nullmatrix hat keine Singulärwerte > 0.');
  const [c, E] = eigenDaten(G);
  passt(E.every(e => e.l.rational), "Die Singulärwerte wären hier Wurzeln aus Wurzeln. Nimm andere Zahlen oder 'frei'.");
  const ortho = vs => vs.reduce((out, v) => out.concat([ganz(out.reduce((s, w) => { const f = dot(w, s).div(dot(w, w)); return s.map((x, k) => x.sub(f.mul(w[k]))); }, v))]), []);
  const V = E.flatMap(e => ortho(e.V).map(v => [e.l, v])), pos = V.filter(v => v[0].nz), U = pos.map(([, v]) => ganz(A.map(r => dot(r, v)))).concat(ortho(nullspace(At)));
  const S = range(m).map(i => range(n).map(j => (i === j && i < pos.length ? sqrt(pos[i][0]) : O))), vek = (vs, name, h) => vs.map((v, i) => Z([name + sub(i + 1) + ' =', ...einheit(v, fz(i), h)]));
  return ['Singulärwertzerlegung', [M_('A =', new Mat(A)), M_('Gesucht: A = U · Σ · Vᵀ')], [
    ['AᵀA berechnen', h => [M_(new Mat(At, { name: 'Aᵀ' }), '·', new Mat(A, { name: 'A' }), '=', new Mat(off(G, h)))]],
    ['Eigenwerte von AᵀA', h => [M_(new Mat(G)), K('gelb', [`${h ? '?' : poly(c)} = 0`]), K('blau', V.map(([l], i) => `λ${sub(i + 1)} = ${oder(l, h)}`))]],
    ['Singulärwerte σ = √λ', h => [K('blau', pos.map(([l], i) => `σ${sub(i + 1)} = ${wurzel(l, h)}`))]],
    ['V: normierte Eigenvektoren', h => vek(V.map(v => v[1]), 'v', h)],
    ['U: u = 1/σ · A · v', h => vek(U, 'u', h).concat(U.length > pos.length ? [Notiz(`Ab u${sub(pos.length + 1)}: mit Vektoren aus N(Aᵀ) ergänzt`)] : [])],
    ['Σ aufstellen', h => [M_('Σ =', new Mat(off(S, h))), M_('A = U · Σ · Vᵀ')]]]];
};

B.zeilenbild = a => {
  const A = matrix(a[0]), b = vektor(a[1]);
  passt(A[0].length === 2 && A.length === b.length, 'Das Zeilenbild braucht genau 2 Unbekannte und passend viele rechte Seiten.');
  const geraden = A.map((r, i) => [r[0].num(), r[1].num(), b[i].num(), fz(i), terme(r, vars(2)) + ` = ${b[i]}`]), [, R, piv] = rowReduce(mitB(A, b), 2, true);
  const ok = piv.length === 2 && !R.slice(2).some(r => r[2].nz), gl = () => geraden.map(g => K(g[3], [g[4]]));
  const punkte = ok ? [[R[0][2].num(), R[1][2].num(), 'rot', `Schnittpunkt (${R[0][2]} | ${R[1][2]})`]] : [];
  return ['Zeilenbild', gl(), [['Geraden zeichnen', h => (h ? gl() : [new Plot({ geraden })])],
    ['Schnittpunkt', h => [new Plot({ geraden, punkte: h ? [] : punkte }), ...(h ? [Z('Schnittpunkt: ?')] : ok ? [] : [Z('Kein eindeutiger Schnittpunkt')])]]]];
};

B.vektoren = (a, o) => {
  const V = a.map(vektor), b = o.ziel ? vektor(o.ziel) : null;
  passt(V.concat(b ? [b] : []).every(v => v.length === 2), 'Zeichnen geht nur in 2D.');
  const pf = V.map((v, i) => [0, 0, v[0].num(), v[1].num(), fz(i), `a${sub(i + 1)} = (${v[0]} | ${v[1]})`]);
  const auf = [M_(...V.flatMap((v, i) => [`a${sub(i + 1)} =`, spalte(v, fz(i))]), ...(b ? ['b =', spalte(b, 'rot')] : []))];
  if (!b) return ['Vektoren', auf, [['Pfeile', () => [new Plot({ pfeile: pf })]]]];
  passt(V.length === 2, 'Mit --ziel bitte genau zwei Vektoren angeben.');
  const pb = [0, 0, b[0].num(), b[1].num(), 'rot', `b = (${b[0]} | ${b[1]})`], inv = inverseOf(T(V)), alles = new Plot({ pfeile: [...pf, pb] });
  return ['Spaltenbild', auf, [['Vektoren und Ziel b', () => [alles]], ['Linearkombination', h => {
    if (h) return [alles, Z(inv ? 'b = ? · a₁ + ? · a₂' : '?')];
    if (!inv) return [alles, Z('a₁ und a₂ liegen auf einer Geraden (linear abhängig).')];
    const x = inv.map(r => dot(r, b)), m = V[0].map(k => x[0].mul(k).num());
    return [new Plot({ pfeile: [[0, 0, ...m, 'blau', `${kl(x[0])} · a₁`], [...m, b[0].num(), b[1].num(), 'gruen', `${kl(x[1])} · a₂`], pb] })];
  }]]];
};

/** Free picture, does not calculate. "?7" shows ? first and 7 after the reveal. */
B.frei = a => {
  const st = [['', []]];
  let titel = 'Rechnung';
  const auf = (s, h) => s.replace(/\?([^\s;|\]?]+)/g, (_, v) => (h ? '?' : v)).replace(/-/g, '−');
  const teile = (s, h) => auf(s, h).split(/(\[[^\]]*\])/).filter(t => t.trim()).map(t => {
    if (t[0] !== '[') return t;
    const roh = t.slice(1, -1).split(';').map(split), aug = roh[0].indexOf('|'), rows = roh.map(r => r.filter(x => x !== '|'));
    passt(rows[0].length && rows.every(r => r.length === rows[0].length), `Die Zeilen in ${t} sind verschieden lang.`);
    return new Mat(rows, { aug: aug < 0 ? null : aug, zeilen: rows.length > 1 && rows[0].length > 1 ? bunt(rows.length) : {}, spalten: rows[0].length === 1 ? { 0: 'gelb' } : {} });
  });
  for (const s of a) {
    const m = /^(blau|gruen|lila|gelb|rot|grau|rosa):\s*(.*)/.exec(s), last = st[st.length - 1];
    if (s.trim() === '---') st.push(['', []]);
    else if (s[0] === '#') { const t = s.replace(/^[#\s]+/, ''); if (st.length === 1 && !last[1].length) titel = t; else last[0] = t; }
    else if (s[0] === '>') last[1].push(h => Notiz(auf(s.slice(1), h)));
    else if (m) last[1].push(h => K(m[1], m[2].split('//').map(t => Z(teile(t, h)))));
    else last[1].push(h => Z(teile(s, h)));
  }
  // a picture without "---" is one step, so that its ?values can be revealed
  return [titel, st.length > 1 ? st[0][1].map(f => f(true)) : [], (st.length > 1 ? st.slice(1) : st).map(([t, L]) => [t, h => L.map(f => f(h))]), st.length === 1 || !st[0][1].length];
};

// ---------- command line and page ----------

const NEED = { lgs: [2, 2], gauss: [1, 2], matvec: [2, 2], matmul: [2, 2], probe: [3, 3], skalar: [2, 2], projektion: [2, 2], quadrate: [2, 2], komplex: [2, 2], zeilenbild: [2, 2], vektoren: [1, 99], frei: [1, 99] };
const FLAGS = ['offen', 'fertig', 'rref', 'diag'], VALUES = ['schritt', 'titel', 'sicht', 'methode', 'zeile', 'ziel'];

/** Parse one command; for "frei" every further line is one argument. */
function parse(text) {
  const o = {}, args = [], zeilen = text.trim().split('\n').map(s => s.trim()).filter(Boolean), frei = /^frei\b/.test(zeilen[0] || '');
  const tok = [...(frei ? zeilen[0] : zeilen.join(' ')).matchAll(/"([^"]*)"|(\S+)/g)].map(m => ({ s: m[1] ?? m[2], roh: m[1] === undefined }));
  const cmd = tok.length ? tok[0].s : '';
  for (let i = 1; i < tok.length; i++) {
    const m = tok[i].roh && /^--([a-z]+)$/.exec(tok[i].s);
    if (!m) args.push(tok[i].s);
    else if (FLAGS.includes(m[1])) o[m[1]] = true;
    else if (VALUES.includes(m[1]) && tok[i + 1]) o[m[1]] = tok[++i].s;
    else fail(`Option --${m[1]} gibt es nicht oder ihr Wert fehlt.`);
  }
  if (frei) args.push(...zeilen.slice(1));
  passt(Object.hasOwn(B, cmd), `Befehl '${cmd}' gibt es nicht. Vorhanden: ${Object.keys(B).join(', ')}`);
  const [lo, hi] = NEED[cmd] || [1, 1];
  passt(args.length >= lo && args.length <= hi, `'${cmd}' braucht ${lo === hi ? lo : `${lo} bis ${hi}`} Angaben, bekommen: ${args.length}. Matrizen in Anführungszeichen setzen.`);
  return { cmd, args, o };
}

/** Return {titel, wahl, bild(k, hidden)}. Step 0 is the task without any result. */
function build(text) {
  const { cmd, args, o } = parse(text), [t0, aufgabe, st, ohne0] = B[cmd](args, o), titel = o.titel || t0, last = st.length;
  let wahl = range(ohne0 ? 1 : 0, last + 1);
  if (o.schritt) {
    const m = /^(\d+)(?:-(\d+))?$/.exec(o.schritt);
    passt(m, '--schritt braucht eine Zahl oder einen Bereich wie 1-3.');
    wahl = range(+m[1], +(m[2] || m[1]) + 1);
    passt(wahl.length && wahl[wahl.length - 1] <= last, `Es gibt nur die Schritte 0 bis ${last}.`);
  }
  const bild = (k, h) => {
    if (!k) return [Titel(titel), ...aufgabe];
    const [t, f] = st[k - 1];
    return [...(t ? [Notiz(titel + (last > 1 ? ` · Schritt ${k}` : '')), Titel(t)] : [Titel(titel)]), ...f(h)];
  };
  return { titel, wahl, o, last, bild };
}

function svg(blocks) {
  const { cv, W, H } = scene(blocks);
  return `<svg viewBox="0 0 ${W.toFixed(0)} ${H.toFixed(0)}" width="100%" style="display:block" role="img" aria-label="${esc(cv.texts.join(' ')).replace(/"/g, '&quot;')}">${cv.out.join('')}</svg>`;
}

function show(el) {
  const text = el.textContent, box = document.createElement('div');
  box.style.cssText = 'max-width:460px;margin:auto;color:var(--text-primary)';
  el.replaceWith(box);
  const pic = document.createElement('div'), nav = document.createElement('div'), mess = document.createElement('div');
  mess.innerHTML = '<svg width="10" height="10" style="position:absolute;visibility:hidden"><text></text></svg>';
  box.append(mess, pic, nav);
  probe = mess.querySelector('text');
  try {
    const { wahl, o, bild } = build(text);
    let i = 0, offen = true;
    nav.style.cssText = 'display:flex;gap:8px;margin-top:8px';
    const knopf = (t, f) => { const b = document.createElement('button'); b.textContent = t; b.style.cssText = 'flex:1;min-height:44px;border:1px solid var(--border);border-radius:8px;background:var(--surface-1);color:var(--text-primary);font:inherit'; b.onclick = f; nav.append(b); return b; };
    const zur = knopf('Zurück', () => { i--; offen = false; draw(); });
    const erg = knopf('Ergebnis', () => { offen = false; draw(); });
    const wei = knopf('Weiter', () => { i++; offen = true; draw(); });
    // --offen: never reveal, --fertig: always solved, default: button reveals
    const draw = () => {
      probe = mess.querySelector('text');
      const zu = svg(bild(wahl[i], true)), auf = svg(bild(wahl[i], false)), geheim = zu !== auf;
      pic.innerHTML = o.offen || offen && !o.fertig ? zu : auf;
      zur.disabled = !i;
      wei.disabled = i === wahl.length - 1;
      erg.disabled = !(geheim && offen);
      for (const b of [zur, erg, wei]) b.style.opacity = b.disabled ? 0.4 : 1;
      erg.hidden = !!(o.offen || o.fertig);
      zur.hidden = wei.hidden = wahl.length === 1;
      nav.hidden = wahl.length === 1 && (erg.hidden || !geheim);
      nav.style.display = nav.hidden ? 'none' : 'flex';
    };
    draw();
  } catch (e) {
    pic.textContent = 'Fehler: ' + e.message;
  }
}

const start = () => document.querySelectorAll('.rb').forEach(show);
if (typeof module !== 'undefined' && module.exports) module.exports = { build, scene, svg, zahl, B };
else {
  root.linalgVisuals = { start, show };
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
}
})(typeof self !== 'undefined' ? self : this);
