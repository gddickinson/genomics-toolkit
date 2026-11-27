// Workflows: tools chained for a whole task, with the reason for each step and the roles that do this work.
import { api, app, esc, list, route } from './core.js';

route('workflows', async () => {
  const [wf, tools] = await Promise.all([api('/workflows'), api('/tools')]);
  const title = id => (tools.find(t => t.id === id) || { title: id }).title;
  app().innerHTML = `<p class="kicker">${wf.length} workflows</p><h1>Workflows</h1>
    <p class="lead">Common analysis tasks, step by step: which tool to use at each stage and why.</p>
    ${list(wf, w => `<section class="panel" id="wf-${esc(w.id)}"><h2>${esc(w.title)}</h2><p>${esc(w.goal)}</p>
      <p class="small">${list(w.roles, r => `<span class="tag c">${esc(r)}</span>`)}</p>
      <ol class="stages">${list(w.steps, s => `<li><a href="#/tool/${esc(s.tool)}"><b>${esc(title(s.tool))}</b></a><br><span class="small">${esc(s.why)}</span></li>`)}</ol></section>`)}`;
});
