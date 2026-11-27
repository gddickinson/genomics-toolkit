// Render a Result (results.py) into HTML: headline metric tiles (with tooltips), then images (with point overlays),
// tables (CSV download), plots (plot.js) and notes (markdown).
import { $$, download, esc, list, tip } from './core.js';
import { markdown } from './md.js';
import { plotSvg } from './plot.js';

function overlay(b) {
  if (!b.overlay || !b.overlay.length) return '';
  const circles = b.overlay.map(o => (o.x || []).map((x, i) =>
    `<circle cx="${x + 0.5}" cy="${o.y[i] + 0.5}" r="${o.r || 4}" fill="none" stroke="${esc(o.color || '#3dff8f')}" stroke-width="${Math.max(1, b.w / 400)}" vector-effect="non-scaling-stroke"/>`).join('')).join('');
  return `<svg class="ovl" viewBox="0 0 ${b.w} ${b.h}" preserveAspectRatio="none" aria-hidden="true">${circles}</svg>`;
}

function block(b, i) {
  const cap = b.caption ? `<figcaption>${esc(b.caption)}</figcaption>` : '';
  if (b.type === 'image') {
    return `<figure class="rimg"><h3>${esc(b.title)}</h3><div class="imgwrap"><img src="${b.src}" alt="${esc(b.title)}" width="${b.w}" height="${b.h}">${overlay(b)}</div>${cap}</figure>`;
  }
  if (b.type === 'table') {
    const more = b.n_rows > b.rows.length ? `<p class="small mute">Showing ${b.rows.length} of ${b.n_rows} rows (download for all shown rows).</p>` : '';
    return `<div class="rtab"><h3>${esc(b.title)} <button class="alt sm" data-csv="${i}">CSV</button></h3><div class="scroll tbl"><table><thead><tr>${
      list(b.columns, c => `<th>${esc(c)}</th>`)}</tr></thead><tbody>${list(b.rows.slice(0, 200), r => `<tr>${
      list(r, v => `<td class="${typeof v === 'number' ? 'num' : ''}">${esc(typeof v === 'number' ? +v.toPrecision(6) : v)}</td>`)}</tr>`)}</tbody></table></div>${
      b.rows.length > 200 ? `<p class="small mute">First 200 rows shown.</p>` : ''}${more}${cap}</div>`;
  }
  if (b.type === 'plot') return `<figure class="rplot"><h3>${esc(b.title)}</h3>${plotSvg(b)}${cap}</figure>`;
  if (b.type === 'note') return `<div class="callout a md">${markdown(b.text)}</div>`;
  return '';
}

export function renderResult(host, r) {
  const wide = b => b.type === 'table' || b.type === 'note' || b.type === 'plot';
  host.innerHTML = `${r.title ? `<h2>${esc(r.title)}</h2>` : ''}
    ${r.metrics.length ? `<div class="tiles">${list(r.metrics, m => `<div class="tile"><b>${esc(m.value ?? '—')}<small>${esc(m.unit)}</small></b><span>${esc(m.label)} ${tip(m.help)}</span></div>`)}</div>` : ''}
    <div class="rgrid">${r.blocks.map((b, i) => `<div class="${wide(b) ? 'span' : ''}">${block(b, i)}</div>`).join('')}</div>
    <p class="small mute">Parameters: <span class="mono">${esc(JSON.stringify(r.meta.params || {}))}</span> · input: ${esc(r.meta.filename || r.meta.input || '')}</p>`;
  $$('[data-csv]', host).forEach(btn => btn.addEventListener('click', () => {
    const b = r.blocks[+btn.dataset.csv];
    const q = v => (/[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : v);
    download(`${(b.title || 'table').replace(/\W+/g, '_')}.csv`, [b.columns, ...b.rows].map(row => row.map(q).join(',')).join('\n'), 'text/csv');
  }));
}
