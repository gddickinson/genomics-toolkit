// Home: hero, counts from the registry, one card per tool grouped by area, and how to use the site.
import { api, app, esc, isStatic, list, route } from './core.js';
import { toolCard } from './tools.js';

route('home', async () => {
  const [info, tools] = await Promise.all([api('/info'), api('/tools')]);
  app().innerHTML = `
  <section class="hero">
    <p class="kicker">NGS · variants · cancer genomics</p>
    <h1 class="glow">${esc(info.title)}</h1>
    <p class="lead">${esc(info.tagline)}</p>
    <a class="btn" href="#/tools">Browse the tools</a><a class="btn alt" href="#/workflows">Worked workflows</a><a class="btn alt" href="#/usage">Usage guide</a>
  </section>
  <div class="tiles">
    <div class="tile"><b>${info.n_tools}</b><span>tools</span></div>
    <div class="tile"><b>${info.n_routine}</b><span>routine methods</span></div>
    <div class="tile"><b>${info.n_advanced}</b><span>advanced methods</span></div>
    <div class="tile"><b>${info.areas.length}</b><span>areas</span></div>
  </div>
  ${isStatic() ? `<div class="callout">Static demo: each tool's result below was computed by the Python package on synthetic data
    with a known answer. To analyse your own files or change parameters, run the app locally (About → Run it).</div>` : ''}
  <h2>How to use it</h2>
  <ol class="stages"><li><b>Pick a tool</b> by area, or follow a <a href="#/workflows">workflow</a> for a whole task.</li>
    <li><b>Read the help</b> on the tool page; hover or tap any <span class="tip demo">?</span> for what a parameter does.</li>
    <li><b>See the demo result</b>, then upload your file and run it (local app), or use the same tool from Python or the command line.</li></ol>
  ${list(info.areas, a => `<h2>${esc(a)}</h2><div class="grid">${list(tools.filter(t => t.area === a), toolCard)}</div>`)}`;
});
