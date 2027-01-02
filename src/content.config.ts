import { defineCollection } from 'astro:content';
import { glob } from 'astro/loaders';
import { postSchema } from './format/schema';

const collection = (name: string) =>
  defineCollection({
    loader: glob({ pattern: '**/*.{md,mdx}', base: `./src/content/${name}` }),
    schema: postSchema,
  });

export const collections = { projects: collection('projects'), notes: collection('notes') };
