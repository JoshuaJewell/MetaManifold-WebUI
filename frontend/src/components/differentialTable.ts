// SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
// SPDX-License-Identifier: MPL-2.0

import type { DifferentialResult, DifferentialRow } from '../api/types'

const COLUMNS = [
  'taxon', 'status', 'log2_fold_change', 'estimate', 'standard_error', 'statistic',
  'pvalue', 'padj', 'dispersion_theta', 'prevalence', 'note',
] as const
const ALDEX_COLUMNS = [...COLUMNS, 'aldex_effect', 'aldex_diff_within', 'aldex_abundance',
  'wilcoxon_pvalue', 'wilcoxon_padj'] as const

/** Quote CSV delimiters and the comment marker used by the documented R reader. */
export function csvField(value: string | number | null): string {
  if (value === null) return ''
  const s = String(value)
  return /["#,\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s
}

/**
 * The full results table as CSV, every taxon including failed and filtered
 * ones. Numbers keep full precision; a missing statistic is an empty field,
 * never 0 or 1. Leading `#` lines record the comparison and method (read.csv
 * skips them with `comment.char = "#"`).
 */
export function differentialCsv(result: DifferentialResult): string {
  const { reference, contrast } = result.groups
  const header = [
    `# Differential abundance: ${contrast} vs ${reference} (reference), rank ${result.rank}, table ${result.table}`,
    `# ${result.method}`,
    `# ${configLine(result)}`,
  ].map(l => l.replace(/[\r\n]+/g, ' '))
  const columns = result.config.method === 'aldex2' ? ALDEX_COLUMNS : COLUMNS
  const rows = result.rows.map(r => columns.map(c => csvField(r[c] ?? null)).join(','))
  return [...header, columns.join(','), ...rows].join('\r\n') + '\r\n'
}

/** Format a statistic for display: three significant figures, or a dash when absent. */
export function formatStat(value: number | null): string {
  if (value === null) return '–'
  if (value === 0) return '0'
  const a = Math.abs(value)
  return a < 1e-3 || a >= 1e4 ? value.toExponential(2) : value.toPrecision(3)
}

/**
 * The settings line of the CSV: the method and the parameters it used. The
 * offset belongs to nb_glm and the replacement delta to clr_welch, so each line
 * names only its own method's parameters.
 */
export function configLine(result: DifferentialResult): string {
  const c = result.config
  if (c.method === 'aldex2') {
    return `method aldex2, mc_samples ${c.mc_samples}, seed ${c.seed}, min_prevalence ${c.min_prevalence}; estimate is a log2 CLR difference; padj is expected BH across posterior instances`
  }
  if (c.method === 'ancombc') {
    const optIn = c.experimental_ancombc === true ? 'experimental_ancombc true' : 'experimental opt-in not recorded'
    return `method ancombc, ${optIn}, min_prevalence ${c.min_prevalence}; estimate is a natural-log abundance difference; structural zeros are separate decisions; FDR calibration is not established`
  }
  return c.method === 'clr_welch'
    ? `method clr_welch, replacement_delta ${c.replacement_delta}, min_prevalence ${c.min_prevalence}; estimate is a CLR difference, not a fold change`
    : `method nb_glm, offset ${c.offset}, min_prevalence ${c.min_prevalence}`
}

/** The effect size of one row, from the field the result names in `effect`. */
export function effectValue(result: DifferentialResult, row: DifferentialRow): number | null {
  return row[result.effect.key]
}
