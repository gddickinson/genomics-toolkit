// Static-site data layer: answers api() calls from the JSON exported by scripts/build_static.py. A run with the default
// parameters and no file returns the precomputed demo; anything else needs the local Python app.
const files = new Map();
async function file(rel) {
  if (!files.has(rel)) files.set(rel, fetch('api/' + rel + '.json').then(r => { if (!r.ok) throw new Error(`${r.status} ${rel}`); return r.json(); }));
  return files.get(rel);
}

export const NEEDS_SERVER = 'needs the full app running locally (Python): see About, "Run it"';

export async function staticApi(path, body) {
  const clean = path.split('?')[0].replace(/^\/+/, '');
  const m = clean.match(/^run\/(.+)$/);
  if (m) {
    const f = body && body.get ? body.get('file') : null;
    if (f && f.name) throw new Error(`Analysing your own file ${NEEDS_SERVER}.`);
    const tools = await file('tools');
    const tool = tools.find(t => t.id === m[1]);
    const given = JSON.parse((body && body.get && body.get('params')) || '{}');
    const changed = tool && tool.params.filter(p => p.name in given && String(given[p.name]) !== String(p.default));
    if (changed && changed.length) throw new Error(`Changing parameters (${changed.map(p => p.label).join(', ')}) ${NEEDS_SERVER}. The static site shows each tool's demo with its default settings.`);
    return file('demo/' + m[1]);
  }
  return file(clean);
}
