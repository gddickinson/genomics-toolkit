// Dependency-free SVG charts for Result plot blocks: line, scatter, step and bar series, optional error bars,
// log axes and a legend. plotSvg(spec) returns an SVG string; niceTicks is exported for the node tests.
import { esc } from './core.js';

const PALETTE = ['var(--accent)', 'var(--accent2)', 'var(--accent3)', 'var(--warn)', '#c6d4ee', '#ff8f6b'];

export function niceTicks(lo, hi, n = 5) {
  if (!(hi > lo)) { hi = lo + 1; }
  const raw = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => s >= raw) || 10 * mag;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}

export function fmt(v) {
  const a = Math.abs(v);
  if (a !== 0 && (a >= 1e5 || a < 1e-3)) return v.toExponential(1);
  return String(+v.toPrecision(4));
}

function extent(vals, log) {
  const v = vals.filter(x => x != null && isFinite(x) && (!log || x > 0));
  if (!v.length) return [0, 1];
  let lo = Math.min(...v), hi = Math.max(...v);
  if (lo === hi) { lo -= log ? lo / 2 : 0.5; hi += log ? hi : 0.5; }
  return [lo, hi];
}

export function plotSvg(spec, { width = 640, height = 340 } = {}) {
  const S = spec.series || [];
  const m = { l: 62, r: 16, t: 14, b: 46 };
  const W = width - m.l - m.r, H = height - m.t - m.b;
  const xs = S.flatMap(s => s.x || []), ys = S.flatMap(s => (s.y || []).map((y, i) => [y, s.err ? y + s.err[i] : y, s.err ? y - s.err[i] : y]).flat());
  let [x0, x1] = extent(xs, spec.logx), [y0, y1] = extent(ys, spec.logy);
  if (S.some(s => s.kind === 'bar') && !spec.logy) y0 = Math.min(0, y0);
  const tx = spec.logx ? v => Math.log10(v) : v => v, ty = spec.logy ? v => Math.log10(v) : v => v;
  const [X0, X1, Y0, Y1] = [tx(x0), tx(x1), ty(y0), ty(y1)];
  const pad = (Y1 - Y0) * 0.05;
  const sx = v => m.l + (tx(v) - X0) / (X1 - X0 || 1) * W;
  const sy = v => m.t + H - (ty(v) - (Y0 - pad)) / ((Y1 + pad) - (Y0 - pad) || 1) * H;
  const ticks = (a, b, log) => log ? niceTicks(a, b, 4).filter(Number.isInteger).map(e => 10 ** e) : niceTicks(a, b);
  const xt = ticks(X0, X1, spec.logx), yt = ticks(Y0 - pad, Y1 + pad, spec.logy);
  let g = `<rect x="${m.l}" y="${m.t}" width="${W}" height="${H}" fill="none" stroke="var(--line)"/>`;
  for (const v of xt) { const x = sx(v); if (x >= m.l - 0.5 && x <= m.l + W + 0.5) g += `<line x1="${x}" x2="${x}" y1="${m.t}" y2="${m.t + H}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${x}" y="${m.t + H + 16}" text-anchor="middle">${fmt(v)}</text>`; }
  for (const v of yt) { const y = sy(v); if (y >= m.t - 0.5 && y <= m.t + H + 0.5) g += `<line x1="${m.l}" x2="${m.l + W}" y1="${y}" y2="${y}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l - 6}" y="${y + 4}" text-anchor="end">${fmt(v)}</text>`; }
  const nb = S.filter(s => s.kind === 'bar').length;
  S.forEach((s, k) => {
    const col = s.color || PALETTE[k % PALETTE.length];
    const pts = (s.x || []).map((x, i) => [x, s.y[i], s.err ? s.err[i] : null]).filter(p => p[0] != null && p[1] != null && isFinite(p[1]));
    if (s.kind === 'scatter') pts.forEach(([x, y]) => { g += `<circle cx="${sx(x).toFixed(1)}" cy="${sy(y).toFixed(1)}" r="2.6" fill="${col}" fill-opacity=".8"/>`; });
    else if (s.kind === 'bar') {
      const bw = Math.max(2, W / Math.max(pts.length, 1) / (nb + 0.6)), bi = S.filter(t => t.kind === 'bar').indexOf(s);
      pts.forEach(([x, y]) => { const yb = sy(Math.max(y0, spec.logy ? y0 : 0)), yy = sy(y);
        g += `<rect x="${(sx(x) - bw * nb / 2 + bi * bw).toFixed(1)}" y="${Math.min(yy, yb).toFixed(1)}" width="${(bw * 0.92).toFixed(1)}" height="${Math.abs(yb - yy).toFixed(1)}" fill="${col}" fill-opacity=".75"/>`; });
    } else {
      let d = '';
      pts.forEach(([x, y], i) => {
        if (s.kind === 'step' && i) d += `H${sx(x).toFixed(1)}`;
        d += `${i ? 'L' : 'M'}${sx(x).toFixed(1)},${sy(y).toFixed(1)}`;
      });
      g += `<path d="${d}" fill="none" stroke="${col}" stroke-width="${s.width || 2}"${s.dash ? ' stroke-dasharray="6 4"' : ''}/>`;
    }
    pts.forEach(([x, y, e]) => { if (e) g += `<line x1="${sx(x)}" x2="${sx(x)}" y1="${sy(y - e)}" y2="${sy(y + e)}" stroke="${col}"/>`; });
  });
  const leg = S.filter(s => s.name).map((s, k) => `<span><i style="background:${s.color || PALETTE[S.indexOf(s) % PALETTE.length]}"></i>${esc(s.name)}</span>`).join('');
  return `<svg class="plot" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(spec.title || 'chart')}">${g}
    <text x="${m.l + W / 2}" y="${height - 6}" text-anchor="middle" class="axl">${esc(spec.xlabel || '')}</text>
    <text transform="translate(14 ${m.t + H / 2}) rotate(-90)" text-anchor="middle" class="axl">${esc(spec.ylabel || '')}</text></svg>
    ${leg ? `<div class="legend">${leg}</div>` : ''}`;
}
