// SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
// SPDX-License-Identifier: MPL-2.0

import { describe, expect, test } from 'bun:test'
import { stripBoldTags, stripHtmlTags, stripHtmlTagsExceptBr } from './text'

describe('stripHtmlTags', () => {
  test('removes nested markup to a fixpoint', () => {
    expect(stripHtmlTags('<scr<script>ipt>alert(1)</script>')).toBe('alert(1)')
    expect(stripHtmlTags('<b>Genus</b> <i>species</i>')).toBe('Genus species')
  })
})

describe('stripHtmlTagsExceptBr', () => {
  test('keeps line breaks while removing nested markup', () => {
    expect(stripHtmlTagsExceptBr('<b>A</b><br><scr<script>ipt>B')).toBe('A<br>B')
  })
})

describe('stripBoldTags', () => {
  test('removes nested bold markers to a fixpoint', () => {
    expect(stripBoldTags('<b><b>A</b></b>')).toBe('A')
  })
})
