// Tools: the catalogue (search, area and level filters) and one page per tool: help, a parameter form generated from
// the registry (every parameter has a tooltip), file upload, Run, and the result (demo result shown on arrival).
import { $, $$, api, app, esc, go, isStatic, list, needsServer, route, tip } from './core.js';
import { markdown } from './md.js';
import { renderResult } from './result.js';

const levelTag = l => `<span class="tag ${l === 'advanced' ? 'b' : 'a'}">${l === 'advanced' ? 'advanced' : 'routine'}</span>`;

export function toolCard(t) {
  return `<a class="card" href="#/tool/${esc(t.id)}"><b>${esc(t.title)}</b><small>${esc(t.area)}</small>${levelTag(t.level)}
    <span>${esc(t.summary)}</span></a>`;
}

route('tools', async (args, q) => {
  const [info, tools] = await Promise.all([api('/info'), api('/tools')]);
  app().innerHTML = `<p class="kicker">${tools.length} tools · ${info.areas.length} areas</p><h1>Tools</h1>
    <p class="lead">Every tool runs on synthetic demo data with a known answer, so you can see what it does before using your own files.
      <b>Routine</b> tools are the established methods; <b>advanced</b> ones are newer, research-grade methods.</p>
    <div class="row filters">
      <div><label for="f-q">Search ${tip('Matches tool names, summaries and tags.')}</label><input id="f-q" placeholder="e.g. tracking" value="${esc(q.q || '')}"></div>
      <div><label for="f-area">Area</label><select id="f-area"><option value="">All areas</option>${list(info.areas, a => `<option${q.area === a ? ' selected' : ''}>${esc(a)}</option>`)}</select></div>
      <div><label for="f-level">Level ${tip(Object.values(info.levels).join(' '))}</label><select id="f-level"><option value="">All</option><option value="routine">Routine</option><option value="advanced">Advanced</option></select></div>
    </div><div id="tl"></div>`;
  const draw = () => {
    const s = $('#f-q').value.toLowerCase(), a = $('#f-area').value, l = $('#f-level').value;
    const hit = t => (!a || t.area === a) && (!l || t.level === l) &&
      (!s || [t.title, t.summary, t.id, ...(t.tags || [])].join(' ').toLowerCase().includes(s));
    $('#tl').innerHTML = list(info.areas, area => {
      const ts = tools.filter(t => t.area === area && hit(t));
      return ts.length ? `<h2>${esc(area)}</h2><div class="grid">${list(ts, toolCard)}</div>` : '';
    }) || '<p class="mute">No tool matches.</p>';
  };
  $$('.filters input, .filters select').forEach(e => e.addEventListener('input', draw));
  draw();
});

function control(p) {
  const id = `p-${p.name}`, lab = `<label for="${id}">${esc(p.label)}${p.unit ? ` <span class="mute">(${esc(p.unit)})</span>` : ''} ${tip(p.help)}</label>`;
  if (p.kind === 'bool') return `<div class="ctl chk"><label><input type="checkbox" id="${id}" data-p="${p.name}"${p.default ? ' checked' : ''}> ${esc(p.label)} ${tip(p.help)}</label></div>`;
  if (p.kind === 'choice') return `<div class="ctl">${lab}<select id="${id}" data-p="${p.name}">${list(p.choices, c => `<option${String(c) === String(p.default) ? ' selected' : ''}>${esc(c)}</option>`)}</select></div>`;
  if (p.kind === 'str') return `<div class="ctl">${lab}<input id="${id}" data-p="${p.name}" value="${esc(p.default)}"></div>`;
  const attrs = ['min', 'max', 'step'].filter(k => p[k] != null).map(k => `${k}="${p[k]}"`).join(' ');
  return `<div class="ctl">${lab}<input type="number" id="${id}" data-p="${p.name}" value="${p.default}" ${attrs || (p.kind === 'float' ? 'step="any"' : '')}></div>`;
}

function readParams(t) {
  const out = {};
  for (const p of t.params) {
    const el = $(`[data-p="${p.name}"]`);
    out[p.name] = p.kind === 'bool' ? el.checked : (p.kind === 'int' || p.kind === 'float') ? +el.value : el.value;
  }
  return out;
}

route('tool', async ([id]) => {
  const tools = await api('/tools');
  const t = tools.find(x => x.id === id);
  if (!t) { app().innerHTML = `<h1>Unknown tool</h1><p><a href="#/tools">All tools</a></p>`; return; }
  const i = tools.indexOf(t), prev = tools[i - 1], next = tools[i + 1];
  app().innerHTML = `<p class="kicker">${esc(t.area)} · <span class="mono">${esc(t.id)}</span></p>
    <h1>${esc(t.title)} ${levelTag(t.level)}</h1><p class="lead">${esc(t.summary)}</p>
    <div class="side">
      <form class="panel" id="form" autocomplete="off">
        <h3>Input ${tip(t.input_help || 'Upload a file, or leave empty to use the synthetic demo data.')}</h3>
        ${t.input_kind === 'none' ? '<p class="small mute">No input file: this tool works from its parameters.</p>' : `
        <input type="file" id="file" aria-label="Input file" ${t.input_kind === 'bundle' ? 'multiple' : ''} ${isStatic() ? 'disabled' : ''}>
        <p class="small mute">${esc(t.input_help || '')} Empty = demo data.</p>${isStatic() ? needsServer('Uploading your own file') : ''}`}
        ${t.params.length ? `<h3>Parameters</h3>${list(t.params, control)}` : ''}
        <button type="submit" id="go">Run</button><button type="button" class="alt" id="reset">Defaults</button>
        ${isStatic() && t.params.length ? '<p class="static-note">Static demo: results are shown for the default parameters.</p>' : ''}
      </form>
      <div><details class="panel help" ${t.help ? 'open' : ''}><summary>How it works, when to use it</summary><div class="md">${markdown(t.help)}</div>
        ${t.references.length ? `<h3>References</h3><ul class="small">${list(t.references, r => `<li>${esc(r)}</li>`)}</ul>` : ''}
        <p class="small mute">${esc(t.level_help)}</p></details>
        <p class="small mute">Command line: <code>python -m ${'genokit'} run ${esc(t.id)} [FILE] -p name=value</code></p></div>
    </div>
    <div id="out" aria-live="polite"><p class="mute">Running the demo…</p></div>
    <p class="pager">${prev ? `<a href="#/tool/${prev.id}">← ${esc(prev.title)}</a>` : ''}<a href="#/tools">All tools</a>${next ? `<a href="#/tool/${next.id}">${esc(next.title)} →</a>` : ''}</p>`;
  const out = $('#out');
  const show = async promise => {
    $('#go').disabled = true;
    try { renderResult(out, await promise); } catch (e) { out.innerHTML = `<p class="err">${esc(e.message)}</p>`; }
    $('#go').disabled = false;
  };
  show(api('/demo/' + t.id));
  $('#form').addEventListener('submit', e => {
    e.preventDefault();
    out.innerHTML = '<p class="mute">Running…</p>';
    const fd = new FormData();
    fd.append('params', JSON.stringify(readParams(t)));
    const f = $('#file');
    if (f) for (const x of f.files) fd.append('file', x);
    show(api('/run/' + t.id, { body: fd }));
  });
  $('#reset').addEventListener('click', () => go(`#/tool/${t.id}?r=${Date.now()}`));
});
