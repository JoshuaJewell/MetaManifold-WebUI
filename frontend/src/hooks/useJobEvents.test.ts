// SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
// SPDX-License-Identifier: MPL-2.0

import { describe, expect, test } from 'bun:test'
import { createJobListSync, reconcileRunningJobs } from './useJobEvents'
import type { Job } from '../api/types'

const job = (id: string, status: Job['status']): Job => ({
  id, type: 'pipeline', study: 'S', run: 'A', stage: null, status,
  created_at: '2026-11-20T00:00:00Z', finished_at: null, message: null,
})

describe('reconcileRunningJobs (on SSE reconnect)', () => {
  test('drops a job the restarted server no longer lists', () => {
    const { running, settled } = reconcileRunningJobs(new Set(['job_lost']), [])
    expect([...running]).toEqual([])
    expect(settled).toEqual([])
  })

  test('replays jobs that settled while disconnected and keeps live ones', () => {
    const done = job('job_done', 'complete')
    const { running, settled } = reconcileRunningJobs(
      new Set(['job_done', 'job_live']),
      [done, job('job_live', 'running'), job('job_new', 'running'), job('job_old', 'failed')],
    )
    expect([...running].sort()).toEqual(['job_live', 'job_new'])
    expect(settled).toEqual([done])
  })
})

describe('createJobListSync', () => {
  test('ignores a list that a newer request has overtaken', () => {
    const sync = createJobListSync()
    const first = sync.begin()
    const second = sync.begin()
    expect(second(new Set(['a']), [job('a', 'complete')])?.running.size).toBe(0)
    expect(first(new Set(), [job('a', 'running')])).toBeNull()
  })

  test('an event received while a list is in flight wins over the list', () => {
    const sync = createJobListSync()
    const apply = sync.begin()
    sync.touch('done')   // finished: no longer in the running set
    sync.touch('new')    // started: in the running set
    const out = apply(new Set(['new']), [job('done', 'running'), job('other', 'running')])
    expect([...out!.running].sort()).toEqual(['new', 'other'])
    expect(out!.settled).toEqual([])
  })

  test('events before the request do not hide its answer', () => {
    const sync = createJobListSync()
    sync.touch('a')
    const out = sync.begin()(new Set(['a']), [job('a', 'complete')])
    expect(out!.running.size).toBe(0)
    expect(out!.settled.map(j => j.id)).toEqual(['a'])
  })
})
