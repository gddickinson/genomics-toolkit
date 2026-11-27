// Entry point: lazy page modules, the mode label, a faint animated background, then the router.
import { $, app, isStatic, lazy, route, start } from './core.js';
import { background } from './background.js';

const PAGES = { 'home.js': ['home'], 'tools.js': ['tools', 'tool'], 'workflows.js': ['workflows'],
  'docs.js': ['readme', 'usage', 'methods', 'about', 'glossary'] };
lazy(Object.fromEntries(Object.entries(PAGES).flatMap(([file, names]) => names.map(n => [n, () => import('./' + file)]))));
route('notfound', () => { app().innerHTML = '<h1>Not found</h1><p><a href="#/">Back to the start</a></p>'; });

$('#mode').textContent = isStatic()
  ? 'static demo: every result was computed by the Python tools on synthetic data; run the app locally for your own files'
  : 'local app: tools run in Python on this computer';
background($('#bg'));
start();
