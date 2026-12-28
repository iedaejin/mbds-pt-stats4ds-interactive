/* Statistics for Data Science (MBDS-PT) - shared helpers for the interactive gallery.
   No external libraries. Distributions, random numbers, small SVG charts and form helpers. */
"use strict";

/* ---------- numbers and formatting ---------- */
const S = {};
S.fmt = (x, k = 2) => (Number.isFinite(x) ? x.toLocaleString("en-US", { minimumFractionDigits: k, maximumFractionDigits: k }) : "–");
S.pct = (x, k = 1) => (Number.isFinite(x) ? (100 * x).toFixed(k) + "%" : "–");
S.int = x => (Number.isFinite(x) ? Math.round(x).toLocaleString("en-US") : "–");
S.pval = p => (!Number.isFinite(p) ? "–" : p < 0.001 ? "< 0.001" : p.toFixed(3));
S.pTxt = p => (!Number.isFinite(p) ? "p = –" : p < 0.001 ? "p < 0.001" : "p = " + p.toFixed(3));
S.sum = a => a.reduce((s, x) => s + x, 0);
S.mean = a => S.sum(a) / a.length;
S.sd = a => { const m = S.mean(a); return Math.sqrt(S.sum(a.map(x => (x - m) ** 2)) / (a.length - 1)); };
S.quantile = (a, q) => { // type 7, as in R, Excel and jamovi
  const s = [...a].sort((x, y) => x - y), h = (s.length - 1) * q, lo = Math.floor(h);
  return s[lo] + (h - lo) * ((s[Math.min(lo + 1, s.length - 1)]) - s[lo]);
};
S.median = a => S.quantile(a, 0.5);
S.cor = (x, y) => {
  const mx = S.mean(x), my = S.mean(y);
  let sxy = 0, sxx = 0, syy = 0;
  for (let i = 0; i < x.length; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; syy += (y[i] - my) ** 2; }
  return sxy / Math.sqrt(sxx * syy);
};

/* ---------- distributions ---------- */
S.erf = x => { // Abramowitz and Stegun 7.1.26, |error| < 1.5e-7
  const t = 1 / (1 + 0.3275911 * Math.abs(x));
  const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return x >= 0 ? y : -y;
};
S.normCdf = (x, mu = 0, sd = 1) => 0.5 * (1 + S.erf((x - mu) / (sd * Math.SQRT2)));
S.normPdf = (x, mu = 0, sd = 1) => Math.exp(-0.5 * ((x - mu) / sd) ** 2) / (sd * Math.sqrt(2 * Math.PI));
S.normInv = (p, mu = 0, sd = 1) => { // Acklam's algorithm
  if (p <= 0) return -Infinity; if (p >= 1) return Infinity;
  const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
  const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
  const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
  const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
  const pl = 0.02425; let q, r, z;
  if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); z = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
  else if (p <= 1 - pl) { q = p - 0.5; r = q * q; z = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1); }
  else { q = Math.sqrt(-2 * Math.log(1 - p)); z = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
  return mu + sd * z;
};
S.lgamma = x => { // Lanczos approximation
  const g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  if (x < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * x)) - S.lgamma(1 - x);
  x -= 1; let a = c[0]; const t = x + g + 0.5;
  for (let i = 1; i < g + 2; i++) a += c[i] / (x + i);
  return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
};
S.binomPmf = (k, n, p) => {
  if (k < 0 || k > n) return 0;
  if (p === 0) return k === 0 ? 1 : 0; if (p === 1) return k === n ? 1 : 0;
  return Math.exp(S.lgamma(n + 1) - S.lgamma(k + 1) - S.lgamma(n - k + 1) + k * Math.log(p) + (n - k) * Math.log(1 - p));
};
S.binomCdf = (k, n, p) => { let s = 0; for (let i = 0; i <= Math.min(k, n); i++) s += S.binomPmf(i, n, p); return Math.min(1, s); };
S.betai = (a, b, x) => { // regularized incomplete beta (Numerical Recipes)
  if (x <= 0) return 0; if (x >= 1) return 1;
  const bt = Math.exp(S.lgamma(a + b) - S.lgamma(a) - S.lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  const cf = (a, b, x) => {
    const FPMIN = 1e-300; let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
    for (let m = 1; m <= 300; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-14) break;
    }
    return h;
  };
  return x < (a + 1) / (a + b + 2) ? bt * cf(a, b, x) / a : 1 - bt * cf(b, a, 1 - x) / b;
};
S.tCdf = (t, df) => { const p = 0.5 * S.betai(df / 2, 0.5, df / (df + t * t)); return t >= 0 ? 1 - p : p; };
S.tInv = (p, df) => { // bisection
  let lo = -1000, hi = 1000;
  for (let i = 0; i < 200; i++) { const mid = (lo + hi) / 2; if (S.tCdf(mid, df) < p) lo = mid; else hi = mid; }
  return (lo + hi) / 2;
};
S.fPval = (F, d1, d2) => (F <= 0 ? 1 : S.betai(d2 / 2, d1 / 2, d2 / (d2 + d1 * F)));
S.chi2Pval1 = x => 2 * (1 - S.normCdf(Math.sqrt(x))); // df = 1
S.simpson = (f, a, b, n = 200) => { // n even
  const h = (b - a) / n; let s = f(a) + f(b);
  for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * f(a + i * h);
  return s * h / 3;
};
/* Studentized range: P(Q < q) for k groups and df error degrees of freedom (Tukey HSD) */
S.prange = (w, k) => w <= 0 ? 0 : k * S.simpson(z => S.normPdf(z) * Math.pow(S.normCdf(z) - S.normCdf(z - w), k - 1), -8, 8, 240);
S.ptukey = (q, k, df) => {
  if (q <= 0) return 0;
  if (df > 5000) return S.prange(q, k);
  const sd = 1 / Math.sqrt(2 * df), lo = Math.max(1e-6, 1 - 9 * sd), hi = 1 + (df < 10 ? 12 : 9) * sd;
  const c = Math.log(2) + (df / 2) * Math.log(df / 2) - S.lgamma(df / 2);
  const dens = s => Math.exp(c + (df - 1) * Math.log(s) - df * s * s / 2);
  return Math.min(1, S.simpson(s => dens(s) * S.prange(q * s, k), lo, hi, 160));
};
S.qtukey = (p, k, df) => { let lo = 0, hi = 20; for (let i = 0; i < 40; i++) { const m = (lo + hi) / 2; if (S.ptukey(m, k, df) < p) lo = m; else hi = m; } return (lo + hi) / 2; };

/* ---------- random numbers (seeded, so a page can be reproduced) ---------- */
S.rng = (seed = Date.now()) => {
  let a = seed >>> 0;
  const unif = () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  const norm = (mu = 0, sd = 1) => { let u = 0; while (u === 0) u = unif(); return mu + sd * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * unif()); };
  const binom = (n, p) => { if (n > 200) { const x = Math.round(norm(n * p, Math.sqrt(n * p * (1 - p)))); return Math.max(0, Math.min(n, x)); } let k = 0; for (let i = 0; i < n; i++) if (unif() < p) k++; return k; };
  return { unif, norm, binom };
};

/* ---------- small SVG charts ---------- */
const NS = "http://www.w3.org/2000/svg";
S.svg = (parent, w = 640, h = 260, label = "Chart") => {
  const s = document.createElementNS(NS, "svg");
  s.setAttribute("viewBox", `0 0 ${w} ${h}`); s.setAttribute("role", "img"); s.setAttribute("aria-label", label);
  s.classList.add("chart"); parent.replaceChildren(s); return s;
};
S.add = (svg, tag, attrs, text) => {
  const n = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, v);
  if (text !== undefined) n.textContent = text; svg.append(n); return n;
};
S.ticks = (lo, hi, n = 5) => {
  const step0 = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(step0)), r = step0 / mag;
  const step = (r < 1.5 ? 1 : r < 3 ? 2 : r < 7 ? 5 : 10) * mag, out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
};
/* frame(svg, {xmin,xmax,ymin,ymax,xlabel,ylabel}) draws axes and returns scale functions */
S.frame = (svg, o) => {
  const [w, h] = svg.getAttribute("viewBox").split(" ").slice(2).map(Number);
  const m = { l: o.ylabel ? 58 : 20, r: 14, t: 12, b: 44 };
  const X = v => m.l + (v - o.xmin) / (o.xmax - o.xmin) * (w - m.l - m.r);
  const Y = v => h - m.b - (v - o.ymin) / (o.ymax - o.ymin) * (h - m.t - m.b);
  S.add(svg, "line", { x1: m.l, x2: w - m.r, y1: h - m.b, y2: h - m.b, class: "axis" });
  for (const t of (o.xticks || S.ticks(o.xmin, o.xmax))) {
    S.add(svg, "line", { x1: X(t), x2: X(t), y1: h - m.b, y2: h - m.b + 5, class: "axis" });
    S.add(svg, "text", { x: X(t), y: h - m.b + 18, "text-anchor": "middle", class: "tick" }, o.xfmt ? o.xfmt(t) : t);
  }
  if (o.xlabel) S.add(svg, "text", { x: (m.l + w - m.r) / 2, y: h - 6, "text-anchor": "middle", class: "lab" }, o.xlabel);
  if (o.ylabel) {
    S.add(svg, "line", { x1: m.l, x2: m.l, y1: m.t, y2: h - m.b, class: "axis" });
    for (const t of (o.yticks || S.ticks(o.ymin, o.ymax, 4))) {
      S.add(svg, "line", { x1: m.l - 5, x2: m.l, y1: Y(t), y2: Y(t), class: "axis" });
      S.add(svg, "text", { x: m.l - 8, y: Y(t) + 4, "text-anchor": "end", class: "tick" }, o.yfmt ? o.yfmt(t) : t);
    }
    S.add(svg, "text", { x: 14, y: (m.t + h - m.b) / 2, "text-anchor": "middle", class: "lab", transform: `rotate(-90 14 ${(m.t + h - m.b) / 2})` }, o.ylabel);
  }
  return { X, Y, m, w, h };
};
S.hist = (parent, values, o) => {
  const svg = S.svg(parent, o.w || 640, o.h || 240, o.label || "Histogram");
  const bins = o.bins || 30, lo = o.xmin, hi = o.xmax, wdt = (hi - lo) / bins, counts = new Array(bins).fill(0);
  for (const v of values) { const i = Math.floor((v - lo) / wdt); if (i >= 0 && i < bins) counts[i]++; }
  const ymax = o.ymax || Math.max(...counts) * 1.08 || 1;
  const f = S.frame(svg, { xmin: lo, xmax: hi, ymin: 0, ymax, xlabel: o.xlabel, xfmt: o.xfmt, xticks: o.xticks });
  counts.forEach((c, i) => { if (c) S.add(svg, "rect", { x: f.X(lo + i * wdt) + 0.5, y: f.Y(c), width: Math.max(1, f.X(lo + (i + 1) * wdt) - f.X(lo + i * wdt) - 1), height: f.Y(0) - f.Y(c), class: o.cls || "bar" }); });
  for (const v of (o.vlines || [])) S.add(svg, "line", { x1: f.X(v.x), x2: f.X(v.x), y1: f.Y(0), y2: f.Y(ymax), class: v.cls || "ref" });
  if (o.curve) { // density curve scaled to counts
    const pts = []; for (let i = 0; i <= 200; i++) { const x = lo + (hi - lo) * i / 200; pts.push(`${f.X(x)},${f.Y(o.curve(x) * values.length * wdt)}`); }
    S.add(svg, "polyline", { points: pts.join(" "), class: "curve" });
  }
  return { svg, f, counts };
};

/* ---------- form helpers ---------- */
S.$ = id => document.getElementById(id);
S.num = id => { const el = S.$(id); return el.valueAsNumber; };
S.valid = ids => ids.every(id => { // a value off the step grid is still accepted
  const el = S.$(id), v = el.validity;
  return el.value !== "" && !(v.badInput || v.rangeUnderflow || v.rangeOverflow || v.valueMissing);
});
S.bind = (root, fn) => { const r = S.$(root); r.addEventListener("input", fn); r.addEventListener("change", fn); fn(); };
S.rows = (tbody, rows) => { // rows: array of [label, value, ...]
  const t = S.$(tbody); t.replaceChildren();
  for (const r of rows) { const tr = document.createElement("tr"); r.forEach((c, i) => { const td = document.createElement(i ? "td" : "th"); if (!i) td.scope = "row"; td.textContent = c; if (i) td.className = "value"; tr.append(td); }); t.append(tr); }
};
/* ---------- course datasets (docs/data/*.csv) ---------- */
S.parseCSV = text => { // header row, comma separated, optional double quotes; empty cell = null
  const lines = text.replace(/\r/g, "").split("\n").filter(l => l !== "");
  const split = l => { const out = []; let cur = "", q = false;
    for (const ch of l) { if (ch === '"') q = !q; else if (ch === "," && !q) { out.push(cur); cur = ""; } else cur += ch; }
    out.push(cur); return out; };
  const head = split(lines[0]);
  return lines.slice(1).map(l => { const v = split(l), row = {};
    head.forEach((h, i) => { const s = (v[i] ?? "").trim(); row[h] = s === "" || /^na$/i.test(s) ? null : (isNaN(Number(s)) ? s : Number(s)); });
    return row; });
};
S._csv = {};
S.csv = name => (S._csv[name] ||= fetch("data/" + name).then(r => { if (!r.ok) throw new Error(r.status); return r.text(); }).then(S.parseCSV));
if (typeof module !== "undefined") module.exports = S;
