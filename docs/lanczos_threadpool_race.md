# Block Lanczos: race on per-thread scratch buffers at startup

## Symptom

Multithreaded block Lanczos sometimes segfaults before the first iteration.
The log ends with:

```
commencing Lanczos iteration (14 threads)
memory use: 7.1 MB
VBITS = 64
```

A yafu user saw this about once in a few hundred SIQS runs (C85-C90,
~38K-column matrices, 14 threads, AMD Zen4/5, Windows).

## Cause

In `common/lanczos/cpu/lanczos_matmul0.c`, `matrix_extra_init()` passes
`matrix_thread_init` to the thread pool as its per-thread init callback.
That callback allocates `c->thread_data[thread_num].tmp_b`. Each worker
calls it from its own startup routine (`worker_thr_routine` in
`common/thread.c`), and `threadpool_init()` returns without waiting for
any worker to finish that init.

The pool has a single shared queue, so whichever worker is free takes the
next task. But the task bodies choose their scratch buffer by
**`task->task_num`**, not by the worker that runs them:

- `mul_packed_small_core()`: `t = c->thread_data + task->task_num; b = t->tmp_b; vv_clear(b, ...)`
- `inner_thread_run()` (used by `vv_mul_BxN_NxB`): writes `thread_data[task_num].tmp_b`

So if worker *k* hasn't been scheduled yet when the first matrix multiply
is queued, another worker can pick up the task with `task_num == k`. It
then uses `thread_data[k].tmp_b`, which is still NULL from the `xcalloc`
of `cpudata_t`, and crashes. The first multiply is the one in
`init_lanczos_state()`, right after the `VBITS = ...` log line.

For large NFS matrices, packing takes seconds, so every worker is long
started before the first multiply, and the race practically never shows
up. yafu now uses this solver for SIQS and lowered `MIN_NROWS_TO_THREAD`
to 20000. Those matrices pack in a few milliseconds, which leaves a small
enough gap for a delayed worker to lose the race now and then. The bug is
in upstream msieve as well; there it is just much harder to hit.

## Reproduction

Add a delay at the top of `worker_thr_routine()` for worker 0 (for
example, `usleep(1000000)` before `t->init(...)`). Then run any
multithreaded Lanczos job above the threading threshold. The original
code segfaults right after `VBITS = ...`. With the fix below, the same
job completes and finds its factors.

## Fix

Allocate every thread's scratch buffer on the calling thread, before the
pool is created, and free them all after the pool is shut down. The pool
no longer gets per-thread init or shutdown callbacks.

```diff
--- a/common/lanczos/cpu/lanczos_matmul0.c
+++ b/common/lanczos/cpu/lanczos_matmul0.c
@@ matrix_extra_init()
-	control.init = matrix_thread_init;
-	control.shutdown = matrix_thread_free;
+	for (i = 0; i < num_threads; i++)
+		matrix_thread_init(p, (int)i);
+
+	control.init = NULL;
+	control.shutdown = NULL;
 	control.data = p;
 
 	if (num_threads > 1) {
 		c->threadpool = threadpool_init((int)(num_threads - 1), 
 						200, &control);
 	}
-	matrix_thread_init(p, (int)(num_threads - 1));
@@ matrix_extra_free()
 		threadpool_free(c->threadpool);
 	}
-	matrix_thread_free(p, (int)(p->num_threads - 1));
+	for (i = 0; i < p->num_threads; i++)
+		matrix_thread_free(p, (int)i);
```

The only cost is that each worker's scratch memory is no longer
first-touched by that worker, which might matter for NUMA placement. The
buffers are small (`first_block_size` vectors per thread), so this should
be negligible.

Another option would be to make `threadpool_init()` wait, using a
counter and condition variable, until every worker has run `t->init`.
That would also protect any other code that keeps per-thread state in
the init callback and looks it up by task index.
