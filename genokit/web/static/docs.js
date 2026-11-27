// The repo's markdown docs (README, usage guide, methods), the glossary and About.
import { $, $$, api, app, esc, isStatic, list, route } from './core.js';
import { markdown, wireAnchors } from './md.js';

async function doc(name, kicker) {
  const d = await api('/docs/' + name);
  const src = d.markdown.replace(/!\[[^\]]*\]\([^)]*\)/g, '');
  const title = (src.match(/^#\s+(.*)$/m) || [, d.title])[1];
  app().innerHTML = `<p class="kicker">${esc(kicker)} · <span class="mono">${esc(d.file)}</span></p><h1>${esc(title)}</h1>
    <div class="md">${markdown(src, { skipTitle: true })}</div>`;
  wireAnchors(app());
}
route('readme', () => doc('readme', 'README'));
route('usage', () => doc('usage', 'Usage guide'));
route('methods', () => doc('methods', 'Methods and validation'));

route('glossary', async () => {
  const g = await api('/glossary');
  app().innerHTML = `<p class="kicker">${g.length} terms</p><h1>Glossary</h1>
    <input id="gq" placeholder="Filter terms" aria-label="Filter terms"><dl class="gloss">${list(g, x =>
      `<div data-t="${esc((x.term + ' ' + x.text).toLowerCase())}"><dt>${esc(x.term)}</dt><dd>${esc(x.text)}</dd></div>`)}</dl>`;
  $('#gq').addEventListener('input', e => $$('.gloss > div').forEach(d => { d.hidden = !d.dataset.t.includes(e.target.value.toLowerCase()); }));
});

route('about', async () => {
  const info = await api('/info');
  app().innerHTML = `<p class="kicker">About</p><h1>About</h1>
  <p class="lead">${esc(info.title)} (v${esc(info.version)}): ${esc(info.tagline)}</p>
  <p>${isStatic() ? 'You are on the static demo site: tool help and demo results only.' : 'You are running the local app: tools run in Python on this computer.'}</p>
  <h2>Run it</h2>
  <h3>Install</h3>
  <pre>git clone ${esc(info.repo)}.git
cd ${esc(info.repo.split('/').pop())}
python -m venv .venv &amp;&amp; source .venv/bin/activate
pip install -r requirements-web.txt</pre>
  <h3>Web app</h3><pre>python run_web.py                     # then open the address it prints</pre>
  <h3>Command line</h3><pre>python -m genokit list               # all tools
python -m genokit help TOOL          # what it does, parameters, references
python -m genokit run TOOL [FILE] -p name=value -o results/</pre>
  <h3>Python</h3><pre>from genokit import registry
res = registry.get("TOOL").execute(data, {"name": value})
res.save("results/")</pre>
  <h3>Static demo site</h3><pre>python scripts/build_static.py --out site</pre>
  <h2>Credits</h2>
  <p>By George Dickinson, built with AI assistance from Claude (Anthropic); MIT licence. Methods are credited on each tool page.
    Source: <a href="${esc(info.repo)}" target="_blank" rel="noopener">${esc(info.repo)}</a>.</p>`;
});
