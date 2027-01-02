import { z } from 'astro/zod';

/** Frontmatter shared by mttbrbr.com and notes.mttbrbr.com, so a post can move between them. */
export const postSchema = z
  .object({
    title: z.string(),
    date: z.coerce.date(),
    /** Optional one-line summary. */
    excerpt: z.string().optional(),
    tags: z.array(z.string()).default([]),
    /** true: kept in the repo, not built or listed. */
    draft: z.boolean().default(false),
  })
  .strict();
