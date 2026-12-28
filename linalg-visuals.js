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

// ---------- LaTeX look: Computer Modern, italic variables, real sub- and superscripts ----------

const FONT = "'Linalg Serif','Linalg Symbols','CMU Serif','Latin Modern Roman',serif", SCALE = 1.15;  // Computer Modern looks smaller than UI fonts
const LOW = '₀₁₂₃₄₅₆₇₈₉', HIGH = '⁰¹²³⁴⁵⁶⁷⁸⁹⁻ᵀ', HIGH_AS = '0123456789−T';
const RUNS = /([₀-₉]+)|([⁰¹²³⁴-⁹⁻ᵀ]+)|((?<![A-Za-zÄÖÜäöüß])(?:LU|QR|xp|[A-Za-zã])(?![A-Za-zäöüß])|[λσφ])/g;

/** SVG markup of a string; size is the final font size in px. */
function markup(s, size) {
  let out = '', pos = 0, back = 0;
  const add = (t, dy, style) => {
    const shift = dy + back;
    back = -dy;
    out += shift || style ? `<tspan${shift ? ` dy="${shift.toFixed(2)}"` : ''}${style ? ` style="${style}"` : ''}>${esc(t)}</tspan>` : esc(t);
  };
  for (const m of s.matchAll(RUNS)) {
    if (m.index > pos) add(s.slice(pos, m.index), 0, '');
    const small = `font-size:${(size * 0.7).toFixed(1)}px`;
    if (m[1]) add([...m[1]].map(c => LOW.indexOf(c)).join(''), size * 0.17, small);
    else if (m[2]) add([...m[2]].map(c => HIGH_AS[HIGH.indexOf(c)]).join(''), -size * 0.36, small + (m[2] === 'ᵀ' ? ';font-style:italic' : ''));
    else add(m[3], 0, 'font-style:italic');
    pos = m.index + m[0].length;
  }
  if (pos < s.length) add(s.slice(pos), 0, '');
  return out;
}

let probe = null;  // SVG text element used to measure the real font of the page
const seen = new Map();
function width(s, size, bold) {
  const key = size + (bold ? 'b' : 'n') + s;
  if (!seen.has(key)) {
    let w = 0;
    if (probe) {
      probe.setAttribute('class', bold ? 'th' : 't');
      probe.setAttribute('style', `font-family:${FONT};font-size:${size * SCALE}px;white-space:pre`);
      probe.innerHTML = markup(s, size * SCALE);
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
    this.out.push(fill ? `<g class="${CLS[fill]}">${box} style="stroke:none;fill-opacity:.5"/></g>` : `${box} style="fill:none;stroke:var(${LINE[stroke]});stroke-width:2"/>`);
  }
  line(p, color, w = 1.6) {
    const d = 'M' + p.map(a => a.map(v => v.toFixed(1)).join(' ')).join('L');
    const v = color === 'gitter' ? '--border' : color === 'text' ? '--text-primary' : LINE[color];
    this.out.push(color ? `<path d="${d}" style="fill:none;stroke:var(${v});stroke-width:${w}"/>` : `<path class="arr" fill="none" d="${d}"/>`);
  }
  /** Square bracket like in LaTeX. dir 1 opens to the right. */
  bracket(x, top, bot, dir) {
    this.line([[x + dir * 6, top], [x, top], [x, bot], [x + dir * 6, bot]], 'text', 1.4);
  }
  fill(shape, color) { this.out.push(`<${shape} style="fill:var(${LINE[color]});stroke:none"/>`); }
  text(x, y, s, size = 16, color, bold, anchor = 'start') {
    this.texts.push(s);
    const cls = color === 'ts' ? 'ts' : bold ? 'th' : 't';
    const t = `<text class="${cls}" x="${x.toFixed(1)}" y="${(y + size * 0.36).toFixed(1)}" text-anchor="${anchor}" style="font-family:${FONT};font-size:${(size * SCALE).toFixed(1)}px">${markup(s, size * SCALE)}</text>`;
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
        cv.line([[x + 1, y], [x + w - 1, y]], 'text', 1);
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
    this.w = this.cw.reduce((a, b) => a + b, 0) + this.extra + 18;
    this.body = this.rh * rows.length;
    this.h = this.body + 8 + (this.name ? 36 : 0);
  }
  draw(cv, x, y, color) {
    const top = y - this.body / 2 - 1, bot = y + this.body / 2 + 1, xs = [];
    let cx = x + 9, ax = null;
    this.cw.forEach((w, j) => {
      if (j === this.aug) { ax = cx + 4; cx += this.extra; }
      xs.push(cx);
      cx += w;
    });
    for (const j in this.spalten) cv.rect(xs[j] + 1.5, top + 2, this.cw[j] - 3, this.body - 2, this.spalten[j]);
    for (const i in this.zeilen) cv.rect(x + 9, top + 2 + i * this.rh, this.w - 18, this.rh - 2, this.zeilen[i]);
    if (ax != null) cv.line([[ax, top], [ax, bot]], 'text', 1);
    this.cells.forEach((r, i) => r.forEach((c, j) => {
      const yy = top + 1 + (i + 0.5) * this.rh, box = this.zellen[i + ',' + j];
      if (box) cv.rect(xs[j] + 1.5, yy - this.rh / 2 + 1.5, this.cw[j] - 3, this.rh - 3, box);
      if (this.pivots.includes(i + ',' + j)) cv.rect(xs[j] + 1.5, yy - this.rh / 2 + 2, this.cw[j] - 3, this.rh - 4, null, 'gelb');
      c.draw(cv, xs[j] + (this.cw[j] - c.w) / 2, yy, c.bold ? 'rot' : box || this.zeilen[i] || this.spalten[j] || color);
    }));
    for (const [bx, s] of [[x + 2, 1], [x + this.w - 2, -1]]) {
      if (this.det) cv.line([[bx, top], [bx, bot]], 'text', 1.2);
      else cv.bracket(bx, top - 1, bot + 1, s);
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
      if (it instanceof Mat && last.s === '=') {  // keep a name such as "P · A =" together with its matrix
        while (cur.length > 1 && cur[cur.length - 1] instanceof Wort && !OPS.includes(cur[cur.length - 1].s)) {
          carry.unshift(cur.pop());
          if (cur.length > 1 && cur[cur.length - 1].s === '·' && cur[cur.length - 2] instanceof Wort) carry.unshift(cur.pop()); else break;
        }
      }
      lines.push(cur);
      cur = carry;
      w = carry.reduce((t, c) => t + c.w + 6, -6);
      if (!carry.length) w = 0;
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
    this.size = size;
    this.items = [].concat(items instanceof Mat ? [items] : items).flatMap(it => {
      if (it instanceof Mat || it instanceof Pfeil) return [it];
      if (it && it.farbe) return split(it.text).map(w => new Wort(w, it.farbe, true, size));
      return split(it).map(w => new Wort(w, color, bold, size));
    });
  }
  need() { return Math.max(0, ...this.items.map(i => i.w)); }
  nat() { return this.items.reduce((t, i) => t + i.w + 6, -6); }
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
  nat() { return Math.max(...this.lines.map(z => z.nat())) + 26; }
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

/** Arrow with the row operations above it, stands between two matrices. */
class Pfeil {
  constructor(ops) {
    this.ops = ops.map(t => new Wort(t.replace(/ /g, '\u00a0'), 'ts', false, 13));
    this.w = Math.max(40, ...this.ops.map(o => o.w)) + 8;
    this.hoch = this.ops.reduce((t, o) => t + o.h, 0);
    this.h = 2 * this.hoch + 14;  // symmetric, so that the arrow itself is on the center line
  }
  draw(cv, x, y) {
    let yy = y - this.hoch - 6;
    for (const o of this.ops) { o.draw(cv, x + (this.w - o.w) / 2, yy + o.h / 2); yy += o.h; }
    cv.line([[x + 2, y], [x + this.w - 2, y]], 'text', 1.2);
    cv.line([[x + this.w - 8, y - 4], [x + this.w - 2, y], [x + this.w - 8, y + 4]], 'text', 1.2);
  }
}

/** Equations below each other with aligned "=". Rows: {name, l, r, note, soll}; name starts a new group. */
class Gls {
  constructor(rows) {
    // each unknown keeps its own color
    const worte = t => split(t).map(w => { const m = /[xyc]([₁-₉])$/.exec(w); return new Wort(w, m ? ['blau', 'gruen', 'lila', 'rosa', 'gelb'][(LOW.indexOf(m[1]) - 1) % 5] : null, false, 16); });
    const breite = a => a.reduce((t, w) => t + w.w + 6, a.length ? -6 : 0);
    this.rows = rows.map(z => {
      const l = worte(z.l), re = worte('= ' + z.r), note = z.note ? split('| ' + z.note).map(w => new Wort(w, 'ts', false, 14)) : [], name = z.name ? [new Wort(z.name.replace(/ /g, '\u00a0'), null, true, 15)] : [];
      if (z.soll !== undefined) re[re.length - 1].soll = String(z.soll);
      const klein = z.klein ? [new Wort(z.klein.replace(/ /g, '\u00a0'), 'ts', false, 13)] : [];
      const teile = [name.length ? name : klein, l, re, note];
      return { teile, w: teile.map(breite), h: Math.max(...teile.flat().map(t => t.h)) + 2, neu: !!z.name, l: z.l };
    });
    this.sp = [0, 1, 2, 3].map(j => Math.max(...this.rows.map(z => z.w[j])));
  }
  nat() { return this.sp[0] + (this.sp[0] ? 14 : 0) + this.sp[1] + 6 + this.sp[2] + (this.sp[3] ? 14 + this.sp[3] : 0); }
  need() { return this.nat(); }
  place(cv, x, y) {
    const x1 = x + this.sp[0] + (this.sp[0] ? 14 : 0), x2 = x1 + this.sp[1] + 6, x3 = x2 + this.sp[2] + 14;
    this.rows.forEach((z, i) => {
      if (z.neu && i) { cv.line([[x, y + 4], [x + this.nat(), y + 4]], 'gitter', 1); y += 9; }
      [x, x2 - 6 - z.w[1], x2, x3].forEach((cx, j) => { for (const w of z.teile[j]) { w.draw(cv, cx, y + z.h / 2); cx += w.w + 6; } });
      y += z.h;
    });
    return y;
  }
}

/** 2D plot. geraden: [a, b, c, color, label] for a*x + b*y = c; pfeile: [x0, y0, x1, y1, color, label]; punkte: [x, y, color, label]. */
class Plot {
  constructor({ geraden = [], pfeile = [], punkte = [] }) {
    Object.assign(this, { geraden, pfeile, punkte });
    const v = pfeile.flatMap(p => p.slice(0, 4)).concat(punkte.flatMap(p => p.slice(0, 2))).map(Math.abs);
    for (const [a, b, c] of geraden) for (const k of [a, b]) if (k && Math.abs(c / k) < 12) v.push(Math.abs(c / k));
    this.r = Math.max(3, Math.ceil(Math.max(...(v.length ? v : [3])) + 0.6));
  }
  need() { return 300; }
  nat() { return 328; }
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

/** Equations of a triangular system as written by hand; order gives the row numbers in the order of solving. */
function einsetzen(M, rhs, name, order, h) {
  const n = M.length, wert = [], v = range(n).map(i => name + sub(i + 1)), gruppen = [], ab = x => (x.negative || x.compound || x.a.d > 1n ? `(${x})` : String(x));
  order.forEach((i, schritt) => {
    const js = range(n).filter(j => j !== i && M[i][j].nz), d = M[i][i], rest = js.reduce((t, j) => t.add(M[i][j].mul(wert[j])), O), re = rhs[i].sub(rest);
    wert[i] = re.div(d);
    const kopf = d.eq(1) ? v[i] : d.eq(-1) ? '−' + v[i] : String(d) + v[i], z = [{ l: terme(M[i], v), r: String(rhs[i]) }];
    if (js.length) {
      let t = '';
      for (const j of range(n)) if (M[i][j].nz) {
        const c = M[i][j], neg = c.negative, g = neg ? c.neg() : c, x = j === i ? (g.eq(1) ? v[j] : String(g) + v[j]) : g.eq(1) ? kl(wert[j]) : `${g} · ${kl(wert[j])}`;
        t += t ? (neg ? ' − ' : ' + ') + x : (neg ? '−' : '') + x;
      }
      z.push({ l: t, r: String(rhs[i]), note: rest.nz ? (rest.negative ? '+ ' + rest.neg() : '− ' + rest) : '' });
    }
    if (!d.eq(1)) {
      if (js.length) z.push({ l: kopf, r: String(re) });
      z[z.length - 1].note = ': ' + ab(d);
    }
    if (js.length || !d.eq(1)) z.push({ l: v[i], r: String(wert[i]) });
    if (h) z.splice(js.length || !d.eq(1) ? 1 : 0, 9, { l: v[i], r: '?', soll: wert[i] });
    z[0].name = `Zeile ${i + 1}`;
    const hinweis = !schritt ? 'zuerst' : schritt === n - 1 ? 'zuletzt' : 'danach';
    if (n > 1) if (z[1]) z[1].klein = hinweis; else z[0].name += ', ' + hinweis;
    gruppen[i] = z;
  });
  return [new Gls(gruppen.flat()), wert];
}

/** Matrices of an elimination in one line, all operations of a column on one arrow. */
function kette(A, aug, h, ende) {
  const [steps, R, piv] = rowReduce(A, aug), M = X => new Mat(X, { aug }), out = [M(A)];
  let neu = [];
  steps.forEach((s, k) => {
    neu.push(s.i, ...(s.kind === 'swap' ? [s.p] : []));
    const g = s.f && s.f.negative ? s.f.neg() : s.f, nxt = steps[k + 1];
    const op = s.kind === 'swap' ? `${zn(s.i)} ↔ ${zn(s.p)}` : `${zn(s.i)} ${s.f.negative ? '+' : '−'} ${g.eq(1) ? '' : kl(g) + '·'}${zn(s.p)}`;
    if (k && steps[k - 1].kind === s.kind && steps[k - 1].c === s.c) out[out.length - 1].push(op); else out.push([op]);
    if (!(nxt && nxt.kind === s.kind && nxt.c === s.c)) {
      out.push(!nxt && ende ? ende : '', M(s.after.map((z, i) => (h && neu.includes(i) ? fragen(z.length) : z))));
      neu = [];
    }
  });
  return [Z(out.filter(Boolean).map(x => (Array.isArray(x) ? new Pfeil(x) : x))), R, piv];
}

/** Complete solution of A x = b in the way it is written in an exam. */
B.rechenweg = (a, o) => {
  const A = matrix(a[0]), b = vektor(a[1]), n = A.length, lu = o.methode === 'lu';
  gleich(A, b);
  passt(!o.methode || lu || o.methode === 'gauss', '--methode braucht hier gauss oder lu.');
  quad(A, "'rechenweg' braucht eine quadratische Matrix. Für andere Systeme nimm 'gauss'.");
  passt(detOf(A).nz, "Hier gibt es nicht genau eine Lösung. Nimm 'gauss', das zeigt auch keine oder unendlich viele Lösungen.");
  const vs = name => spalte(range(n).map(i => name + sub(i + 1))), auf = () => [Z(['A =', new Mat(A), 'b =', spalte(b)])], st = [];
  const runter = range(n), hoch = range(n).reverse();
  let U, y, nr = 1;
  const lesen = (M, name, rhs) => new Gls(M.map((r, i) => {
    const t = r.map((c, j) => (j && !c.negative ? '+ ' : j ? '− ' : c.negative ? '−' : '') + (c.negative ? c.neg() : c) + name + sub(j + 1)).join(' ');
    return { name: String(i + 1), l: t, r: String(rhs[i]) };
  }));
  if (lu) {
    const { M, P, L, tausch } = zerlegung(A), Pb = mul(P, b.map(x => [x])).map(r => r[0]);
    if (tausch) st.push([`${nr++}. Zeilen tauschen`, h => [Notiz('Beim Pivot steht 0, durch 0 kann man nicht teilen. P merkt sich den Tausch.'), Z(['P =', new Mat(P), 'P · A =', new Mat(off(M, h)), 'P · b =', sp(Pb, h)])]]);
    U = rowReduce(M)[1];
    st.push([`${nr++}. Gauß: ${tausch ? 'P · A' : 'A'} = L · U`, h => [kette(M, null, h, 'U =')[0], Z(['L =', new Mat(L.map((z, i) => z.map((x, j) => (h && j < i ? '?' : x))))]), Notiz('Unter der Diagonale von L stehen die Faktoren aus den Gauß-Schritten.')]]);
    y = einsetzen(L, Pb, 'y', runter)[1];
    st.push([`${nr++}. L · y = ${tausch ? 'P · b' : 'b'}, von oben nach unten`, h => [Z([new Mat(L), '·', vs('y'), '=', spalte(Pb)]), einsetzen(L, Pb, 'y', runter, h)[0]]]);
  } else {
    const [, R] = kette(mitB(A, b), n);
    U = R.map(r => r.slice(0, n));
    y = R.map(r => r[n]);
    st.push([`${nr++}. Gauß mit (A | b)`, h => [kette(mitB(A, b), n, h)[0]]]);
  }
  const x = einsetzen(U, y, 'x', hoch)[1];
  st.push([`${nr++}. ${lu ? 'U · x = y' : 'Als Gleichungen'}, Zeile für Zeile abgelesen`, () => [...(lu ? [Z([new Mat(U), '·', vs('x'), '=', spalte(y)])] : []), lesen(U, 'x', y)]]);
  st.push([`${nr++}. Ausrechnen: unten anfangen, dann hoch`, h => [einsetzen(U, y, 'x', hoch, h)[0]]]);
  st.push(['Ergebnis und Probe', h => [Z(['x =', sp(x, h, 'gelb')]), new Gls(A.map((r, i) => ({ l: summe(r, x), r: h ? '?' : `${b[i]} ✓`, soll: h ? b[i] : undefined })))]]);
  return ['Löse A · x = b', auf(), st];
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

/** P A = L U; stand holds L after every single row operation. */
function zerlegung(A) {
  const n = A.length;
  const perm = range(n), M = copy(A);
  for (;;) {  // find the row order that needs no further swaps
    const s = rowReduce(M)[0].find(t => t.kind === 'swap');
    if (!s) break;
    [M[s.i], M[s.p]] = [M[s.p], M[s.i]];
    [perm[s.i], perm[s.p]] = [perm[s.p], perm[s.i]];
  }
  const P = perm.map(k => range(n).map(j => q(j === k ? 1 : 0))), tausch = perm.some((k, i) => k !== i), L = eye(n), stand = {}, roh = rowReduce(M)[0];
  for (const s of roh) { L[s.i][s.p] = s.f; stand[s.i + ',' + s.c] = copy(L); }
  passt(roh.every(s => s.p === s.c), "Eine Spalte hat keinen Pivot. Diesen Sonderfall bitte mit 'gauss' und 'frei' zeigen.");
  return { M, P, L, tausch, roh, stand };
}

B.lu = a => {
  const A = matrix(a[0]), n = A.length;
  quad(A, 'A muss hier quadratisch sein.');
  const { M, P, L, tausch, roh, stand } = zerlegung(A), st0 = [];
  if (tausch) st0.push(['Zeilen tauschen', h => [Notiz('Ohne Tausch stünde eine 0 beim Pivot. P merkt sich den Tausch.'), M_(new Mat(P), '·', new Mat(A), '=', new Mat(off(M, h)))]]);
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
    if (s[0] !== '&') last.gl = null;
    if (s.trim() === '---') st.push(['', []]);
    else if (s[0] === '#') { const t = s.replace(/^[#\s]+/, ''); if (st.length === 1 && !last[1].length) titel = t; else last[0] = t; }
    else if (s[0] === '&') {
      // "& Zeile 2: x₂ + 2 · 1 = 3 | − 2", consecutive lines are aligned at "="
      const g = /^&\s*(?:([^:=|]*[^:=|\s])\s*:\s+)?([^=]*)=([^|]*)(?:\|(.*))?$/.exec(s);
      passt(g, `'${s}' braucht die Form: & links = rechts | Umformung`);
      if (!last.gl) { const G = last.gl = []; last[1].push(h => new Gls(G.map(f => f(h)))); }
      last.gl.push(h => {
        const m = /^\s*\?(\S+)\s*$/.exec(g[3]);
        return { name: g[1], l: auf(g[2], h), r: auf(g[3], h), note: g[4] && minus(g[4].trim()), soll: h && m ? minus(m[1]) : undefined };
      });
      continue;
    }
    else if (s[0] === '>') last[1].push(h => Notiz(auf(s.slice(1), h)));
    else if (m) last[1].push(h => K(m[1], m[2].split('//').map(t => Z(teile(t, h)))));
    else last[1].push(h => Z(teile(s, h)));
  }
  // a picture without "---" is one step, so that its ?values can be revealed
  return [titel, st.length > 1 ? st[0][1].map(f => f(true)) : [], (st.length > 1 ? st.slice(1) : st).map(([t, L]) => [t, h => L.map(f => f(h))]), st.length === 1 || !st[0][1].length];
};

/** Draw a stack of blocks and return the y below it. */
const stack = (cv, blocks, x, y, w) => { for (const b of blocks) y = b.place(cv, x, y, w) + 8; return y; };

/** Place the blocks of one step side by side: title on top, then up to 4 columns in reading order. */
function row(cv, blocks, y, W) {
  const avail = W - 2 * PAD, gap = 20, klein = b => b instanceof Zeile && b.size === 13;
  let k = 0;
  while (k < blocks.length && blocks[k] instanceof Zeile && blocks[k].size !== 16) k++;
  const groups = [];  // a small note stays below the block that it explains
  for (const b of blocks.slice(k)) if (klein(b) && groups.length) groups[groups.length - 1].push(b); else groups.push([b]);
  y = stack(cv, blocks.slice(0, k), PAD, y, avail);
  if (!groups.length) return y;
  const breite = bs => Math.max(...bs.map(b => Math.max(b.need(), Math.min(b.nat(), klein(b) ? 200 : b.items && b.items.some(i => i instanceof Pfeil) ? avail - 2 : 320)))) + 2;
  let best = null;
  const versuch = cols => {
    const ws = cols.map(breite), rest = avail - ws.reduce((a, b) => a + b, 0) - gap * (cols.length - 1);
    if (rest < 0 && cols.length > 1) return;
    const w = ws.map(v => v + rest / cols.length), hs = cols.map((c, i) => stack(new Canvas(), c, 0, 0, w[i])), h = Math.max(...hs);
    // fewer columns win unless another column saves clearly
    if (!best || h < best.h * 0.92) best = { h, hs, w, cols };
  };
  const teilen = (from, cols, n) => {
    if (n === 1) return versuch([...cols, groups.slice(from).flat()]);
    for (let e = from + 1; e <= groups.length - n + 1; e++) teilen(e, [...cols, groups.slice(from, e).flat()], n - 1);
  };
  for (let n = 1; n <= Math.min(4, groups.length); n++) teilen(0, [], n);
  let x = PAD;
  best.cols.forEach((c, i) => { stack(cv, c, x, y + (best.h - best.hs[i]) / 2, best.w[i]); x += best.w[i] + gap; });
  return y + best.h;
}

/** Wide picture, one row per step. Returns null if the content needs more width. */
function wide(steps, W) {
  if (Math.max(...steps.flat().map(b => b.need())) + 2 * PAD > W) return null;
  const cv = new Canvas();
  let y = 6;
  steps.forEach((blocks, i) => {
    if (i) { cv.line([[PAD, y + 4], [W - PAD, y + 4]], 'gitter', 1); y += 14; }
    y = row(cv, blocks, y, W);
  });
  return { cv, W, H: y };
}

// ---------- command line and page ----------

const NEED = { lgs: [2, 2], gauss: [1, 2], matvec: [2, 2], matmul: [2, 2], probe: [3, 3], skalar: [2, 2], projektion: [2, 2], quadrate: [2, 2], komplex: [2, 2], zeilenbild: [2, 2], rechenweg: [2, 2], vektoren: [1, 99], frei: [1, 99] };
const FLAGS = ['offen', 'fertig', 'rref', 'diag', 'selbst', 'alles'], VALUES = ['schritt', 'titel', 'sicht', 'methode', 'zeile', 'ziel'];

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
  const bild = (k, h, kurz) => {
    if (!k) return [Titel(titel), ...aufgabe];
    const [t, f] = st[k - 1];
    return [...(t && kurz ? [Titel(t)] : t ? [Notiz(titel + (last > 1 ? ` · Schritt ${k}` : '')), Titel(t)] : [Titel(titel)]), ...f(h)];
  };
  // a worked solution is shown completely, unless single steps are wanted
  if (cmd === 'rechenweg' && !o.schritt && !o.selbst && !o.offen) o.alles = o.fertig = true;
  if (cmd === 'frei' && o.selbst && wahl[0] === 0 && !aufgabe.length) wahl.shift();
  return { titel, wahl, o, last, bild, cmd };
}

function svg(blocks, bild = scene(blocks)) {
  const { cv, W, H } = bild;
  return `<svg viewBox="0 0 ${W.toFixed(0)} ${H.toFixed(0)}" width="100%" style="display:block;max-width:${Math.max(460, W).toFixed(0)}px;margin:auto" role="img" aria-label="${esc(cv.texts.join(' ')).replace(/"/g, '&quot;')}">${cv.out.join('')}</svg>`;
}

// ---------- own answers ----------

/** Value of a short expression such as -3/4, 0,5, 2√3/3 or 1 + wurzel(2); NaN if it is not a number. */
function rechne(text) {
  const t = String(text).toLowerCase().replace(/[−–]/g, '-').replace(/[·×]/g, '*').replace(/,/g, '.').replace(/wurzel|sqrt/g, '√').replace(/\s+/g, '');
  let i = 0;
  const faktor = () => {
    if (t[i] === '-') { i++; return -faktor(); }
    if (t[i] === '+') { i++; return faktor(); }
    if (t[i] === '√') { i++; return Math.sqrt(faktor()); }
    if (t[i] === '(') { i++; const v = summe(); if (t[i++] !== ')') return NaN; return v; }
    const m = /^\d+(\.\d+)?/.exec(t.slice(i));
    if (!m) return NaN;
    i += m[0].length;
    return +m[0];
  };
  const produkt = () => {
    let v = faktor();
    for (;;) {
      if (t[i] === '*') { i++; v *= faktor(); } else if (t[i] === '/') { i++; v /= faktor(); } else if (t[i] === '√' || t[i] === '(') v *= faktor(); else return v;
    }
  };
  const summe = () => { let v = produkt(); while (t[i] === '+' || t[i] === '-') v = t[i++] === '+' ? v + produkt() : v - produkt(); return v; };
  const v = t ? summe() : NaN;
  return i === t.length ? v : NaN;
}

function stimmt(eingabe, soll) {
  const a = rechne(eingabe), b = rechne(soll), n = t => minus(t).replace(/[₀-₉]/g, c => LOW.indexOf(c)).replace(/[\s_]+/g, '').toLowerCase();
  return Number.isNaN(b) ? n(eingabe) === n(soll) : Math.abs(a - b) < 1e-9;
}

/** Compare a hidden and a solved picture: which ? has which value? Returns [{name, reihen: [{name, felder}]}]. */
function fragenZu(zu, auf, cmd) {
  const zeilen = bs => bs.flatMap(b => (b instanceof Kasten ? b.lines : b instanceof Zeile ? [b] : [])), mats = [], texte = [];
  for (const b of zu) if (b instanceof Gls) for (const z of b.rows) for (const w of z.teile[2]) if (w.soll) texte.push({ name: '', reihen: [{ name: z.l + ' =', felder: [w.soll] }] });
  const A = zeilen(zu), B = zeilen(auf);
  if (A.length === B.length) A.forEach((z, k) => {
    const u = z.items, v = B[k].items, um = u.filter(x => x instanceof Mat), vm = v.filter(x => x instanceof Mat);
    if (um.length === vm.length) um.forEach((m, i) => {
      let ab = u.indexOf(m) - 1;
      while (ab >= 0 && u[ab] instanceof Wort) ab--;
      const vor = u.slice(ab + 1, u.indexOf(m)).map(w => w.s).join(' ').replace(/\s*[=:]$/, ''), name = /[a-z]/i.test(vor) ? vor : m.name || '';
      const reihen = m.cells.map((r, a) => ({ name: m.cells.length > 1 ? `Zeile ${a + 1}` : '', felder: r.map((c, b) => (c.s === '?' && vm[i].cells[a] && vm[i].cells[a][b] && vm[i].cells[a][b].s !== '?' ? vm[i].cells[a][b].s : null)).filter(x => x !== null) })).filter(r => r.felder.length);
      if (reihen.length) mats.push({ name, reihen });
    });
    const us = u.filter(x => x instanceof Wort).map(x => x.s), vs = v.filter(x => x instanceof Wort).map(x => x.s), wo = us.findIndex(x => x.includes('?')), viele = us.filter(x => x.includes('?')).length;
    if (!viele || us.join(' ') === vs.join(' ')) return;
    if (viele > 1) {  // several open values are only clear if both lines have the same words
      if (us.length !== vs.length || us.some((x, i) => x !== '?' && x !== vs[i])) return;
      let ab = 0;
      us.forEach((x, i) => { if (x === '?' && vs[i] !== '?') { texte.push({ name: '', reihen: [{ name: us.slice(ab, i).join(' '), felder: [vs[i]] }] }); ab = i + 1; } });
      return;
    }
    const [v0, n0] = us[wo].split('?'), nach = us.length - wo - 1, wert = vs.slice(wo, vs.length - nach).join(' ');
    // whole sentences cannot be typed in exactly
    if (/[a-zäöüß]{3}/i.test(wert) || us[wo].split('?').length !== 2 || !wert.startsWith(v0) || !wert.endsWith(n0)) return;
    texte.push({ name: '', reihen: [{ name: us.slice(Math.max(0, wo - 8), wo).join(' ') + (v0 ? ' ' + v0 : ''), felder: [wert.slice(v0.length, wert.length - n0.length)] }] });
  });
  // ask only for values that can be typed: no calculations, no λ, no placeholders
  const tippbar = v => /[\da-z]/i.test(v) && (cmd === 'frei' || !/[=:·λ]/.test(v)), sauber = L => L.map(m => ({ ...m, reihen: m.reihen.map(z => ({ ...z, felder: z.felder.filter(tippbar) })).filter(z => z.felder.length) })).filter(m => m.reihen.length);
  mats.splice(0, mats.length, ...sauber(mats));
  texte.splice(0, texte.length, ...sauber(texte));
  if (mats.length > 1) mats.forEach((m, k) => { m.name = m.name || `${k + 1}. Matrix mit Fragezeichen`; });
  // the lines of a calculation lead to the matrix, so asking for the matrix is enough
  return cmd === 'frei' || !mats.length ? mats.concat(texte) : mats;
}

const WIDE = 520;  // from this width in px on, blocks are placed side by side

function show(el) {
  const text = el.textContent, box = document.createElement('div');
  box.style.cssText = 'max-width:960px;margin:auto;color:var(--text-primary)';
  el.replaceWith(box);
  const pic = document.createElement('div'), nav = document.createElement('div'), mess = document.createElement('div');
  mess.innerHTML = '<svg width="10" height="10" style="position:absolute;visibility:hidden"><text></text></svg>';
  const form = document.createElement('div');
  box.append(mess, pic, form, nav);
  probe = mess.querySelector('text');
  try {
    const { wahl, o, bild, cmd } = build(text), geloest = new Set();
    let i = 0, offen = true, breit = 0, versuche = 0;
    nav.style.cssText = 'display:flex;gap:8px;margin:8px auto 0;max-width:460px';
    const knopf = (t, f) => { const b = document.createElement('button'); b.textContent = t; b.style.cssText = 'flex:1;min-height:44px;border:1px solid var(--border);border-radius:8px;background:var(--surface-1);color:var(--text-primary);font:inherit'; b.onclick = f; nav.append(b); return b; };
    const zur = knopf('Zurück', () => { i--; offen = !!o.selbst && !geloest.has(i); draw(); frage(); });
    const erg = knopf('Ergebnis', () => { offen = false; geloest.add(i); draw(); frage(); });
    const wei = knopf('Weiter', () => { i++; offen = !geloest.has(i); draw(); frage(); });
    // --offen: never reveal, --fertig: always solved, default: button reveals
    const draw = () => {
      probe = mess.querySelector('text');
      const W = Math.floor(box.clientWidth);
      breit = W;
      const malen = h => {
        if (o.alles) {
          // one SVG per step, so that a printed page can break between them
          return wahl.map((k, n) => {
            const teil = bild(k, h, true), pic = W < WIDE ? null : wide([teil], W);
            return `<div${n ? ' style="border-top:1px solid var(--border);margin-top:6px;padding-top:6px"' : ''}>${pic ? svg(null, pic) : svg(teil)}</div>`;
          }).join('');
        }
        const jetzt = bild(wahl[i], h);
        if (W < WIDE) return svg(jetzt);
        // the previous step stays visible above if both fit on a screen
        const zwei = i ? wide([bild(wahl[i - 1], !!o.offen), jetzt], W) : null, pic = zwei && zwei.H <= 640 ? zwei : wide([jetzt], W);
        return pic ? svg(null, pic) : svg(jetzt);
      };
      const zu = malen(true), auf = malen(false), geheim = zu !== auf;
      pic.innerHTML = o.offen || offen && !o.fertig ? zu : auf;
      zur.disabled = !i;
      wei.disabled = i === wahl.length - 1;
      erg.disabled = !(geheim && offen);
      for (const b of [zur, erg, wei]) b.style.opacity = b.disabled ? 0.4 : 1;
      erg.hidden = !!(o.offen || o.fertig);
      zur.hidden = wei.hidden = wahl.length === 1 || !!o.alles;
      if (o.selbst) {
        // the next step opens only after an own answer
        const muss = geheim && offen && fragenZu(bild(wahl[i], true), bild(wahl[i], false), cmd).length > 0;
        erg.hidden = !geheim || !offen || muss && versuche < 2;
        erg.textContent = muss ? 'Lösung zeigen' : 'Ergebnis';
        if (geheim && offen) { wei.disabled = true; wei.style.opacity = 0.4; }
      }
      nav.hidden = (wahl.length === 1 || !!o.alles) && (erg.hidden || !geheim);
      nav.style.display = nav.hidden ? 'none' : 'flex';
    };
    /** Input fields for every ? of the current step. */
    const frage = () => {
      form.replaceChildren();
      versuche = 0;
      if (!o.selbst || !offen) return;
      const teile = fragenZu(bild(wahl[i], true), bild(wahl[i], false), cmd), felder = [];
      if (!teile.length) return;
      const neu = (tag, css, t) => { const e = document.createElement(tag); e.style.cssText = css; if (t) e.textContent = t; return e; };
      const f = neu('form', 'max-width:460px;margin:10px auto 0;padding:12px;border:1px solid var(--border);border-radius:10px');
      f.append(neu('div', 'font-weight:500;margin-bottom:6px', 'Deine Antwort'));
      for (const t of teile) {
        if (t.name) { const n = neu('div', `font-family:${FONT};font-size:18px;margin:6px 0 2px`); n.textContent = t.name; f.append(n); }
        for (const r of t.reihen) {
          const z = neu('div', 'display:flex;flex-wrap:wrap;align-items:center;gap:8px;margin:6px 0');
          if (r.name) z.append(neu('span', `font-family:${FONT};font-size:18px;min-width:58px`, r.name));
          for (const soll of r.felder) {
            const e = neu('input', 'width:62px;min-height:42px;box-sizing:border-box;text-align:center;font-size:18px;border:1.5px solid var(--border);border-radius:8px;background:transparent;color:var(--text-primary)');
            e.type = 'text'; e.autocomplete = 'off'; e.setAttribute('autocapitalize', 'off'); e.setAttribute('aria-label', `${t.name} ${r.name}`.trim() || 'Antwort');
            if (soll.length > 5) e.style.width = '110px';
            e.oninput = () => { e.style.borderColor = 'var(--border)'; };
            felder.push([e, soll]);
            z.append(e);
          }
          f.append(z);
        }
      }
      const sag = neu('div', 'margin:6px 0;min-height:1.3em'), ok = neu('button', 'width:100%;min-height:44px;border:1px solid var(--border);border-radius:8px;background:var(--surface-1);color:var(--text-primary);font:inherit', 'Prüfen');
      sag.setAttribute('role', 'status');
      f.append(sag, ok);
      f.onsubmit = ev => {
        ev.preventDefault();
        if (felder.some(([e]) => !e.value.trim())) { sag.textContent = 'Füll zuerst alle Felder aus.'; sag.style.color = 'var(--text-secondary)'; return; }
        const gut = felder.map(([e, soll]) => stimmt(e.value, soll)), n = gut.filter(Boolean).length;
        felder.forEach(([e], k) => { e.style.borderColor = `var(${gut[k] ? '--text-success' : '--text-danger'})`; });
        if (n === felder.length) {
          offen = false;
          geloest.add(i);
          draw();
          form.replaceChildren(neu('div', 'max-width:460px;margin:10px auto 0;color:var(--text-success);font-weight:500', 'Richtig!'));
          return;
        }
        versuche++;
        sag.style.color = 'var(--text-danger)';
        sag.textContent = (felder.length > 1 ? `${n} von ${felder.length} richtig. Rechne die roten Felder nochmal.` : 'Das stimmt noch nicht. Rechne nochmal nach.');
        if (versuche === 2) draw();
      };
      // buttons inside a sandboxed frame may not submit forms, so check on click and on Enter
      ok.type = 'button';
      ok.onclick = f.onsubmit;
      f.onkeydown = ev => { if (ev.key === 'Enter') f.onsubmit(ev); };
      form.append(f);
    };
    draw();
    frage();
    // draw again when the page gets wider or narrower, for example after turning a tablet
    if (root.ResizeObserver) new ResizeObserver(() => { const W = Math.floor(box.clientWidth); if (W && W !== breit && Math.max(W, breit) >= WIDE) draw(); }).observe(box);
  } catch (e) {
    pic.textContent = 'Fehler: ' + e.message;
  }
}

// Subsets of CMU Serif (regular, bold, italic) and KaTeX_Main (a few symbols), SIL Open Font License 1.1, see fonts/OFL.txt
const FONTS = [
  ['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', '400', 'normal'],
  ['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', '500 700', 'normal'],
  ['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', '400 700', 'italic'],
  ['d09GMgABAAAAAAOQAAsAAAAAB5AAAANFAAEAAAAAAAAAAAAAAAAAAAAAAAAAAAAABmAARBEICoMUglIBNgIkAxILDAAEIAWHWAcgG4EGEYXsEfxIyNz01CyhOLl4wiK2c6Vm0XP5RMQdD8/ft859r52zdo0CDyRuF99tx0BKcAR3HRux+T7/dp/3zSw/yGoFtgQDVq5S5aRpVugC+GptSLuSNmJq7Wfv3VulZUrmf+7n6+7x8YAewYgnElU2qgqfUHFqpFfqmmiAX9C+urFIukHHPLJMzzkiX0CKu2QRZdKVegzupZH4hVdQKOg17m5SHleKSP2q9SWt+99RTE8QHiAg3qg7oI8gIaOJFmhyMQI1NYnBw3Db+vL/f4B6cZuLuvPFUQsEQIjiP7igDBooYQN4AjAQBTHZmCsRVmxsMGdwlO3lirgH+dtkiDutibfk+/vPtUHRXtdiU7a6ypi+NMrDAo6Y5Fs4Jv66RNAPpvCvfMh6+M3feD/xFZz1ISnbdYO5JnZhF+Tt22RMS9ZPhk6lG1LpDHNGPphbkH8QO8wZ8drx4JFolTGtGCpgfMjmsMRMOk/dXpltuFKdoe3No5liVqnM2CqOLquMkQzzhmMkZZXi6FJveWkeoOmtybhiKE/Xdh+d5RI5P7G0KV751MQWNniAhytwxbtW9rzvh+THsPQq61pdmRMbP4veTt9UvQSeRZZH54za02Iq0dFEwHfv1vb6l7qIwfe6PwAQCKx2fxhu6Ncal34BsDU/HAT+CrdDvdqFW36Y3oEaChCQT/8fFOcXArTzQwQAQMkv3s/SmYGAGFOvLQnKYiSBBtuwqmJppOQJeAFCCJUvQuF4kunSR9wo/BB2KvXfJodvTjZnssQcMpHEAzJYWaCmoqKryIzqaQ8WeK6GYRDc8Qh4BtvoC8AW1VdCHDBVDejo9yRoDtO/iDg8XexAZkAaEbiL6SiTxnXDE/k0yFFEUyq3LVEhk+xUA6H4DynRIY9EgSIlJodoJBtLLGeOOpyFFL3A9guIDjKPBNzwXDxHgMcBKyaDB5wgHZ/xAB4/+GAcIZmhhGDIJZG59Iw7AIERMjgcGNRrZGx44AIHPoND4Og9Et7Ef+sAnFmaKIfsgxEUWK+kcsmjelBVkqQF4/vrAQp2sdcgSuOIYFjorJq6ouN5eohKHo+lp6zMxXLILB5XiUumRd3+ZWcrB60orcJVjPAG', '400 700', 'normal', 'Linalg Symbols'],
];

const start = () => document.querySelectorAll('.rb').forEach(show);
if (typeof module !== 'undefined' && module.exports) module.exports = { build, scene, svg, zahl, B, fragenZu, rechne, stimmt };
else {
  root.linalgVisuals = { start, show };
  // The fonts are embedded, so no page rule can block them. Drawing waits for them to measure text correctly.
  const load = FONTS.map(([data, weight, style, family = 'Linalg Serif']) => {
    const f = new FontFace(family, Uint8Array.from(atob(data), c => c.charCodeAt(0)), { weight, style });
    document.fonts.add(f);
    return f.load();
  });
  const ready = Promise.race([Promise.allSettled(load), new Promise(ok => setTimeout(ok, 1500))]);
  ready.then(() => { if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start(); });
}
})(typeof self !== 'undefined' ? self : this);
