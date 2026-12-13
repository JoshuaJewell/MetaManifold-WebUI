// SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
// SPDX-License-Identifier: MPL-2.0

/**
 * Turn the contents of a multi-line textarea into a list of values: one per
 * line, trimmed, with blank lines dropped. The shape every "paste a list
 * freely" field in the app expects.
 */
export function splitLines(text: string): string[] {
  return text.split('\n').map(v => v.trim()).filter(v => v.length > 0)
}

/**
 * Strip pseudo-HTML markup. Tags are removed with their angle brackets
 * balanced, so a malformed nested tag such as `<scr<script>ipt>` is removed
 * whole instead of leaving `ipt>` behind (the residue a single regex pass,
 * or repeated regex passes, produces). This is a text helper for
 * measuring/labelling, not an HTML sanitiser.
 */
function stripTags(text: string, keepBr: boolean): string {
  let out = ''
  let i = 0
  while (i < text.length) {
    if (text[i] !== '<') {
      out += text[i]
      i += 1
      continue
    }
    if (keepBr && text.startsWith('<br>', i)) {
      out += '<br>'
      i += 4
      continue
    }
    // Consume to the bracket that balances this '<'. A '<' with no closing
    // '>' is literal text, as it was under the previous regex.
    let depth = 0
    let j = i
    while (j < text.length) {
      if (text[j] === '<') depth += 1
      else if (text[j] === '>') {
        depth -= 1
        if (depth === 0) break
      }
      j += 1
    }
    if (j >= text.length) {
      out += text.slice(i)
      break
    }
    i = j + 1
  }
  return out
}

export function stripHtmlTags(text: string): string {
  return stripTags(text, false)
}

/** As stripHtmlTags, but keep `<br>` line breaks for measurement. */
export function stripHtmlTagsExceptBr(text: string): string {
  return stripTags(text, true)
}

/** Remove bold markers to a fixpoint, for measuring header text. */
export function stripBoldTags(text: string): string {
  let stripped = text
  let previous = ''
  do {
    previous = stripped
    stripped = stripped.replace(/<b>|<\/b>/g, '')
  } while (stripped !== previous)
  return stripped
}
