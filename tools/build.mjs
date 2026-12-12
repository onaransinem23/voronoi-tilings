// Build: bundle js/ + vendored Three.js into one classic
// script (dist/app.js), so index.html also works when opened from disk (file://), where
// browsers block ES modules. Also writes dist/voronoi-tilings.html (single self-contained file).
// Usage: npm run build
import { build } from 'esbuild';
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const app = join(dirname(fileURLToPath(import.meta.url)), '..');
mkdirSync(join(app, 'dist'), { recursive: true });
await build({
  entryPoints: [join(app, 'js/main.js')],
  bundle: true, format: 'iife', minify: true, legalComments: 'eof', target: 'es2020',
  alias: {
    three: join(app, 'vendor/three/three.module.js'),
    'three/addons/controls/TrackballControls.js': join(app, 'vendor/three/controls/TrackballControls.js'),
  },
  outfile: join(app, 'dist/app.js'),
  logLevel: 'warning',
});
const html = readFileSync(join(app, 'index.html'), 'utf8');
const css = readFileSync(join(app, 'css/style.css'), 'utf8');
const js = readFileSync(join(app, 'dist/app.js'), 'utf8').replace(/<\/script/gi, '<\\/script');
const single = html
  .replace('<link rel="stylesheet" href="css/style.css">', () => `<style>\n${css}\n</style>`)
  .replace('<script src="dist/app.js" defer></script>', () => `<script>\n${js}\n</script>`)
  .replace(/ · <a href="PROJECT\.md"[^>]*>.*?<\/a>/, '');
if (single === html) throw new Error('standalone build: placeholders not found in index.html');
writeFileSync(join(app, 'dist/voronoi-tilings.html'), single);
console.log('built dist/app.js and dist/voronoi-tilings.html');
