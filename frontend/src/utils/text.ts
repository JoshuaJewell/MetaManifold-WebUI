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
 * Strip pseudo-HTML markup to a fixpoint. A single pass is incomplete:
 * removing an inner tag can join the surrounding halves into a new tag
 * (for example `<scr<script>ipt>`), which is CodeQL
 * `js/incomplete-multi-character-sanitization`. This is a text helper for
 * measuring/labelling, not an HTML sanitiser.
 */
export function stripHtmlTags(text: string): string {
  let stripped = text
  let previous = ''
  do {
    previous = stripped
    stripped = stripped.replace(/<[^>]+>/g, '')
  } while (stripped !== previous)
  return stripped
}

/** As stripHtmlTags, but keep `<br>` line breaks for measurement. */
export function stripHtmlTagsExceptBr(text: string): string {
  let stripped = text
  let previous = ''
  do {
    previous = stripped
    stripped = stripped.replace(/<(?!br)[^>]+>/g, '')
  } while (stripped !== previous)
  return stripped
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
