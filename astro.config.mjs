import { defineConfig } from 'astro/config';
import mdx from '@astrojs/mdx';
import sitemap from '@astrojs/sitemap';
import { markdown } from './src/format/markdown.mjs';

export default defineConfig({
  site: 'https://www.mttbrbr.com',
  integrations: [mdx(), sitemap()],
  markdown,
});
