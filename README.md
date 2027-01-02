# mttbrbr.com

Personal site built with [Astro](https://astro.build), deployed to GitHub Pages.

```sh
npm install
npm run dev       # http://localhost:4321, live reload
npm run build     # static output in dist/
```

## Adding content

Add `src/content/projects/<slug>.md`. Images and files go in `public/` and are referenced as `/path/to/file.png`.

Posts use the same format on mttbrbr.com and notes.mttbrbr.com (schema and Markdown pipeline are in
`src/format/`, identical in the two repos):

```markdown
---
title: "The title"
date: 2027-01-02
excerpt: "Optional one-liner."
tags: ["CFD", "OpenFOAM"]
draft: false       # true = kept in the repo, not built or listed
---

Inline math $x^2$, display math $$...$$.

> [!WARNING] Optional title
> Callout text. Types: NOTE, TIP, IMPORTANT, WARNING, CAUTION.
```

## Moving a post between the two sites

With the `notes` repo cloned next to this one:

```sh
npm run move-post -- <slug> notes --dry-run   # show what would change
npm run move-post -- <slug> notes             # or "main" for the other direction
```

It moves the file and its assets, fixes the links and leaves a redirect at the old address.

## License

The code is under the [MIT](LICENSE) license. Texts, images and the CV are not: © Matteo Barbieri, all
rights reserved.
