// Move a post between mttbrbr.com and notes.mttbrbr.com (the two repos must be side by side).
//   npm run move-post -- <slug> <notes|main> [--dry-run]
// Moves the .md and its /assets folders, fixes links, leaves a redirect. Does not touch git.
import { cpSync, existsSync, mkdirSync, readFileSync, readdirSync, renameSync, rmSync, writeFileSync } from 'node:fs';
import { dirname, join, parse } from 'node:path';
import { fileURLToPath } from 'node:url';

const main = fileURLToPath(new URL('..', import.meta.url));
const sites = {
  main: { root: main, section: 'projects', url: 'https://www.mttbrbr.com' },
  notes: { root: join(main, '../notes'), section: 'notes', url: 'https://notes.mttbrbr.com' },
};
const fail = (msg) => {
  console.error(msg);
  process.exit(1);
};

const args = process.argv.slice(2);
const dry = args.includes('--dry-run');
const [slug, target] = args.filter((a) => a !== '--dry-run');
if (!slug || !Object.hasOwn(sites, target ?? '')) fail('Usage: npm run move-post -- <slug> <notes|main> [--dry-run]');

const to = sites[target];
const from = target === 'notes' ? sites.main : sites.notes;
const content = (s) => join(s.root, 'src/content', s.section);
const posts = (s) => readdirSync(content(s)).filter((f) => f.endsWith('.md'));
const idOf = (f) => parse(f).name.toLowerCase().replace(/ /g, '-');
const assetsIn = (text) => new Set(text.match(/\/assets\/[\w.-]+\/[\w.-]+(?=\/)/g) ?? []);

if (!existsSync(content(to))) fail(`Not found: ${content(to)}`);
const file = posts(from).find((f) => idOf(f) === slug.toLowerCase());
if (!file) fail(`No post "${slug}" in ${content(from)}`);
const id = idOf(file);
if (posts(to).some((f) => idOf(f) === id)) fail(`"${id}" already exists in ${content(to)}`);

const source = join(content(from), file);
let text = readFileSync(source, 'utf8');
const others = posts(from).filter((f) => f !== file);
const assets = [...assetsIn(text)].filter((a) => existsSync(join(from.root, 'public', a)));
for (const a of assets) {
  if (existsSync(join(to.root, 'public', a))) fail(`Already exists: ${join(to.root, 'public', a)}`);
}

const act = (msg, fn) => {
  console.log(`${dry ? '[dry run] ' : ''}${msg}`);
  if (!dry) fn();
};
const oldPath = `/${from.section}/${id}/`;
const newPath = `/${to.section}/${id}/`;
const newUrl = to.url + newPath;

// Links in the moved post: its own, those to posts that stay, those to posts already on the other site.
text = text
  .replaceAll(to.url + `/${to.section}/`, `/${to.section}/`)
  .replaceAll(new RegExp(`(\\]\\(|href=")${oldPath}`, 'g'), `$1${newPath}`)
  .replaceAll(new RegExp(`(\\]\\(|href=")/${from.section}/`, 'g'), `$1${from.url}/${from.section}/`);
act(`${source} -> ${join(content(to), file)}`, () => {
  writeFileSync(join(content(to), file), text);
  rmSync(source);
});

// Links to the moved post from the others.
for (const [site, files, find, put] of [
  [from, others, new RegExp(`(\\]\\(|href=")${oldPath}`, 'g'), newUrl],
  [to, posts(to).filter((f) => f !== file), new RegExp(`(\\]\\(|href=")${from.url}${oldPath}`, 'g'), newPath],
]) {
  for (const f of files) {
    const path = join(content(site), f);
    const before = readFileSync(path, 'utf8');
    const after = before.replace(find, `$1${put}`);
    if (after !== before) act(`links updated in ${path}`, () => writeFileSync(path, after));
  }
}

for (const a of assets) {
  const shared = others.some((f) => assetsIn(readFileSync(join(content(from), f), 'utf8')).has(a));
  const [src, dst] = [join(from.root, 'public', a), join(to.root, 'public', a)];
  act(`${shared ? 'copy (used by other posts)' : 'move'} public${a}`, () => {
    mkdirSync(dirname(dst), { recursive: true });
    if (shared) cpSync(src, dst, { recursive: true });
    else renameSync(src, dst);
  });
}

// A redirect left here by an earlier move would hide the page.
const stale = join(to.root, 'public', newPath);
if (existsSync(stale)) act(`remove old redirect ${stale}`, () => rmSync(stale, { recursive: true }));

if (/^draft:\s*true\s*$/m.test(text.split(/^---$/m)[1] ?? '')) {
  console.log('Draft: no redirect needed.');
} else {
  const redirect = join(from.root, 'public', oldPath, 'index.html');
  act(`redirect ${oldPath} -> ${newUrl}`, () => {
    mkdirSync(dirname(redirect), { recursive: true });
    writeFileSync(
      redirect,
      `<!doctype html>\n<html lang="en">\n<meta charset="utf-8">\n<title>Moved</title>\n<meta http-equiv="refresh" content="0; url=${newUrl}">\n<link rel="canonical" href="${newUrl}">\n<p>This post has moved to <a href="${newUrl}">${newUrl}</a>.</p>\n</html>\n`,
    );
  });
}
console.log(`Done. Build both sites, then push ${target} first.`);
