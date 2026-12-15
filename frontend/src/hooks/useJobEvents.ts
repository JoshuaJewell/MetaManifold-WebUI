// SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
// SPDX-License-Identifier: MPL-2.0

import { createContext, useContext, useEffect, useRef } from 'react'
import type { Job } from '../api/types'

type Listener = (job: Job) => void

export interface JobEventBus {
  subscribe:   (fn: Listener) => () => void
  emit:        (job: Job) => void
}

/** Create a bus instance (call once at app root). */
export function createJobEventBus(): JobEventBus {
  const listeners = new Set<Listener>()
  return {
    subscribe(fn) {
      listeners.add(fn)
      return () => { listeners.delete(fn) }
    },
    emit(job) {
      for (const fn of listeners) fn(job)
    },
  }
}

/**
 * The running-job set after a fresh `/jobs` list, and the jobs that settled
 * while no events arrived (to replay to the bus, so views refetch). Called on
 * every (re)connect of the event stream: a job the server no longer lists, as
 * after a server restart, is dropped rather than shown running forever.
 */
export function reconcileRunningJobs(
  prev: ReadonlySet<string>, jobs: Job[],
): { running: Set<string>; settled: Job[] } {
  const running = new Set(jobs.filter(j => j.status === 'running').map(j => j.id))
  const settled = jobs.filter(j => prev.has(j.id) && !running.has(j.id))
  return { running, settled }
}

/**
 * Orders `/jobs` lists against each other and against the event stream.
 * `begin` returns the function to apply that request's answer with: null when a
 * newer request has been made since (the answer is out of date), and for a job
 * an event reported (`touch`) while the list was in flight, the event wins.
 */
export function createJobListSync() {
  let latest = 0
  let touched = new Set<string>()
  return {
    touch(id: string) { touched.add(id) },
    begin() {
      const mine = ++latest
      touched = new Set()
      return (prev: ReadonlySet<string>, jobs: Job[]) => {
        if (mine !== latest) return null
        const out = reconcileRunningJobs(prev, jobs.filter(j => !touched.has(j.id)))
        for (const id of touched) if (prev.has(id)) out.running.add(id)
        return out
      }
    },
  }
}

export const JobEventContext = createContext<JobEventBus | null>(null)
export const SSEConnectedContext = createContext<boolean>(false)

export function useSSEConnected(): boolean {
  return useContext(SSEConnectedContext)
}

/**
 * Refetch when a job matching the filter completes (or fails).
 * `filter` should be a stable object or memoised.
 */
export function useJobRefetch(
  refetch: () => void,
  filter: { study?: string; run?: string },
) {
  const bus = useContext(JobEventContext)
  const filterRef = useRef(filter)
  filterRef.current = filter
  const refetchRef = useRef(refetch)
  refetchRef.current = refetch

  useEffect(() => {
    if (!bus) return
    return bus.subscribe((job) => {
      if (job.status !== 'complete' && job.status !== 'failed' && job.status !== 'running') return
      const f = filterRef.current
      if (f.study && job.study !== f.study) return
      if (f.run && job.run && job.run !== f.run) return
      refetchRef.current()
    })
  }, [bus])
}
