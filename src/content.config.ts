import { defineCollection } from 'astro:content';
import { glob } from 'astro/loaders';
import { z } from 'astro/zod';

const projects = defineCollection({
  loader: glob({ pattern: '**/*.{md,mdx}', base: './src/content/projects' }),
  schema: z.object({
    title: z.string(),
    date: z.coerce.date(),
    tech: z.array(z.string()).default([]),
    excerpt: z.string(),
    /** false: kept in the repo for review, not built or listed. */
    published: z.boolean().default(true),
  }),
});

const notes = defineCollection({
  loader: glob({ pattern: '**/*.{md,mdx}', base: './src/content/notes' }),
  schema: z.object({
    title: z.string(),
    date: z.coerce.date(),
    categories: z.string().optional(),
    excerpt: z.string(),
    published: z.boolean().default(true),
  }),
});

export const collections = { projects, notes };
