// <lastmod> for @astrojs/sitemap: the date of the last git commit that touched each page's source
// file (src/pages/<route>, or src/content/<collection>/<entry> for a page made from a collection).
import { execFileSync } from 'node:child_process';
import { existsSync, readdirSync } from 'node:fs';
import { join, parse } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = fileURLToPath(new URL('.', import.meta.url));

function git(...args) {
  try {
    return execFileSync('git', args, { cwd: root, encoding: 'utf8', stdio: ['ignore', 'pipe', 'ignore'] }).trim();
  } catch {
    return '';
  }
}

// In a shallow clone every file would get the date of the last commit: no <lastmod> is better than a wrong one.
const fullHistory = git('rev-parse', '--is-shallow-repository') === 'false';
if (!fullHistory) console.warn('[sitemap-lastmod] no full git history: sitemap built without <lastmod>');

const exts = ['.astro', '.md', '.mdx', '.html'];
const simple = (s) => s.toLowerCase().replace(/[^a-z0-9]/g, '');

function sourceOf(pathname) {
  const route = decodeURIComponent(pathname).replace(/^\/+|\/+$/g, '');
  for (const base of route ? [route, `${route}/index`] : ['index']) {
    for (const ext of exts) {
      const file = join(root, 'src/pages', base + ext);
      if (existsSync(file)) return file;
    }
  }
  const parts = route.split('/');
  const dir = join(root, 'src/content', parts[0]);
  if (parts.length !== 2 || !existsSync(dir)) return undefined;
  const entry = readdirSync(dir).find((f) => exts.includes(parse(f).ext) && simple(parse(f).name) === simple(parts[1]));
  return entry && join(dir, entry);
}

export function gitLastmod(item) {
  if (!fullHistory) return item;
  const file = sourceOf(new URL(item.url).pathname);
  const date = file && git('log', '-1', '--format=%cI', '--', file);
  if (date) item.lastmod = date;
  return item;
}
