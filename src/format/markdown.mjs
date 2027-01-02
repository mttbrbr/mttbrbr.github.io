// Markdown pipeline shared by mttbrbr.com and notes.mttbrbr.com.
// src/format/ is the same in both repos: change it in both.
import { unified } from '@astrojs/markdown-remark';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';
import { remarkCallouts } from './callouts.mjs';

export const markdown = {
  // LaTeX is rendered with KaTeX at build time
  processor: unified({
    remarkPlugins: [remarkMath, remarkCallouts],
    rehypePlugins: [rehypeKatex],
  }),
  shikiConfig: { theme: 'github-dark-dimmed' },
};
