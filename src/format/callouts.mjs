// GitHub-style callouts:
//   > [!WARNING] Optional title
//   > Text
// Types: NOTE, TIP, IMPORTANT, WARNING, CAUTION. Without a title the type is used.
const MARKER = /^\[!(NOTE|TIP|IMPORTANT|WARNING|CAUTION)\][ \t]*([^\n]*)(?:\n|$)/i;

function walk(node) {
  for (const child of node.children ?? []) {
    if (child.type === 'blockquote') convert(child);
    walk(child);
  }
}

function convert(quote) {
  const first = quote.children[0];
  const text = first?.type === 'paragraph' ? first.children[0] : undefined;
  const match = text?.type === 'text' && text.value.match(MARKER);
  if (!match) return;

  const type = match[1].toLowerCase();
  const title = match[2].trim() || type[0].toUpperCase() + type.slice(1);
  text.value = text.value.slice(match[0].length);
  if (!text.value) first.children.shift();
  if (first.children[0]?.type === 'break') first.children.shift();
  if (!first.children.length) quote.children.shift();

  quote.data = { hName: 'aside', hProperties: { className: ['callout', `callout-${type}`] } };
  quote.children.unshift({
    type: 'paragraph',
    data: { hProperties: { className: ['callout-title'] } },
    children: [{ type: 'text', value: title }],
  });
}

export const remarkCallouts = () => walk;
