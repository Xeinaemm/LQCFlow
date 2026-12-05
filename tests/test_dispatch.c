/* Standalone end-to-end parent controller test. Uses real children. */
#include <workflow/dispatch.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static unsigned checks, failures;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      ++failures;                                                              \
      fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #x);             \
    }                                                                          \
  } while (0)
static schedule_item_t item(uint64_t id, double priority)
{
  schedule_item_t out = {0};
  out.priority = priority;
  out.task.task_id = id;
  out.task.kind = TASK_GR;
  out.task.grid_scale = 1;
  out.task.payload.gr = (gr_task_t){54.7, 1., 100., 1e-12, 1e-12};
  return out;
}
static int receive(dispatch_t *d, completion_t *out)
{
  for (unsigned i = 0; i < 200; ++i) {
    int status = dispatch_next(d, 100, out, sizeof *out);
    if (status)
      return status;
  }
  return -99;
}
int main(int argc, char **argv)
{
  if (argc != 3)
    return 2;
  const char *path = argv[1], *id = argv[2];
  CHECK(dispatch_abi() == 1);
  schedule_item_t items[4] = {item(9, 1.), item(7, 4.), item(5, 3.),
			      item(3, 2.)};
  execution_result_t direct;
  execution_t *ctx = NULL;
  dispatch_t *d = NULL;
  CHECK(execution_create(0, &ctx) == 0);
  CHECK(execution_run(ctx, &items[0].task, sizeof items[0].task, &direct,
		      sizeof direct) == 0);
  execution_destroy(&ctx);
  CHECK(dispatch_create(items, 4, sizeof *items, 1, 0, .9, path, id, &d) == 0);
  if (!d)
    return 1;
  uint64_t pid = dispatch_pid(d, 0);
  CHECK(pid != 0);
  /* Dispatch owns a copy, not a borrowed caller array. */
  memset(items, 0, sizeof items);
  size_t order[4] = {1, 2, 3, 0};
  uint64_t ids[4] = {7, 5, 3, 9};
  completion_t completion, first = {0};
  CHECK(dispatch_next(d, 100, &completion, sizeof completion - 1) == -1);
  CHECK(dispatch_next(d, 1001, &completion, sizeof completion) == -1);
  for (size_t i = 0; i < 4; ++i) {
    int status = receive(d, &completion);
    CHECK(status == 1);
    if (status != 1)
      break;
    CHECK(completion.lane == 0 && completion.index == order[i]);
    CHECK(completion.result.task_id == ids[i] &&
	  completion.result.kind == TASK_GR);
    CHECK(completion.expected_cache == (i ? CACHE_HIT : CACHE_MISS));
    CHECK(completion.result.cache_state == completion.expected_cache);
    CHECK(completion.meta.pid == pid &&
	  completion.meta.end_clock >= completion.meta.start_clock);
    CHECK(completion.result.row_count == LQC_GR_ROW_COUNT &&
	  completion.result.status == 0);
    CHECK(!memcmp(completion.result.payload.gr.rows, direct.payload.gr.rows,
		  sizeof direct.payload.gr.rows));
    if (!i)
      first = completion;
  }
  CHECK(receive(d, &completion) == 2);
  CHECK(receive(d, &completion) == 2);
  CHECK(dispatch_destroy(&d) == 0 && !d);
  CHECK(dispatch_destroy(&d) == 0);
  CHECK(first.result.task_id == 7 &&
	first.result.row_count == LQC_GR_ROW_COUNT);
  CHECK(!memcmp(first.result.payload.gr.rows, direct.payload.gr.rows,
		sizeof direct.payload.gr.rows));
  items[0] = item(1, 1.);
  items[1] = items[0];
  CHECK(dispatch_create(items, 2, sizeof *items, 2, 0, .9, path, id, &d) ==
	    -7 &&
	!d);
  CHECK(dispatch_create(items, 1, sizeof *items, 1, 0, .9, path,
			"00000000000000000000000000000000000000000000"
			"00000000000000000000",
			&d) == -3 &&
	!d);
  items[0] = item(2, 1.);
  items[0].task.payload.gr.pivot_remaining = 1000.;
  CHECK(dispatch_create(items, 1, sizeof *items, 1, 0, .9, path, id, &d) == 0);
  if (!d)
    return 1;
  CHECK(receive(d, &completion) == -8);
  CHECK(completion.result.status == GR_ROOT &&
	completion.result.row_count == 0);
  CHECK(dispatch_pid(d, 0) == 0);
  CHECK(receive(d, &completion) == -1);
  CHECK(dispatch_destroy(&d) == 0 && !d);
  items[0] = item(3, 1.);
  items[1] = item(4, 1.);
  CHECK(dispatch_create(items, 2, sizeof *items, 2, 0, .9, path, id, &d) == 0);
  if (!d)
    return 1;
  CHECK(dispatch_pid(d, 0) != 0 && dispatch_pid(d, 1) != 0);
  CHECK(dispatch_pid(d, 0) != dispatch_pid(d, 1));
  CHECK(dispatch_destroy(&d) == 0 && !d); /* cancel in flight */
  printf("Dispatch: %u checks, %u failures\n", checks, failures);
  return failures ? 1 : 0;
}
