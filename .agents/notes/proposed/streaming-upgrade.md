# Streaming TransientX upgrade plan

Status: first streaming implementation verified; Python tests, block-engine
TLA, and ownership/dedup TLA pass; beamformer growing-file transport
smoke-tested.

## Goal

Upgrade the forked TransientX to consume a continuous or growing filterbank
stream and stop only on an explicit request, without changing the existing
finite-file mode. Test the work against the previous simulated filterbanks and
run lint, TLA+, and an agent-team review for every iteration.

## Constraints and decisions

- The fork is `/home/psr/src/TransientX-fork` on branch `streaming`.
- XLibs is an unversioned local dependency in this environment. The first
  implementation keeps the streaming reader inside the TransientX fork and
  reuses the public XLibs header parser. Touching XLibs requires a separate
  decision and versioning plan.
- Streaming is enabled by a new flag. Existing finite defaults, file lists,
  overlap behavior, and candidate output columns remain unchanged.
- The first input transport is the beamformer's single growing filterbank
  file. The byte source remains replaceable so a FIFO or a rotated-chunk
  directory can be added later.
- Streaming does not support `--savetim` initially because an endless stream
  has no known total sample count.
- Candidate latency at a stop point is limited by the dispersion delay: data
  after the stop is unavailable.

## Architecture

1. Add a streaming block-engine seam with explicit `push`, `end_of_stream`, and
   `stop` operations. The seam owns the real-sample buffer and reports each
   emitted block's primary sample range and overlap context. Keep the existing
   finite path available.
2. Implement a streaming filterbank reader inside the fork. It reads only
   complete sample rows, polls until `ndump` samples are available, and never
   treats a temporarily short file as EOF. It must not reuse the finite
   reader's cached `nsamples` or `is_end`; those values are file-size snapshots.
3. Keep one long-lived `SinglePulse`, `PreprocessLite`, and
   `SubbandDedispersion` chain. Prepare it once. Keep the dedispersion cache
   alive on every block, including warm-up blocks where the boxcar does not
   search. `PreprocessLite::run` appends to the mask vector; bound or clear it
   in stream mode and audit the other per-block state.
4. Make block ownership explicit. Let `maxwn` be the largest boxcar width in
   dedispersed samples, `wl = maxwn/2 + 1`, and
   `wh = (maxwn - 1)/2`. Stream mode requires
   `wl + wh <= noverlap <= ndump`; reject invalid configurations at startup.
   For block `T`, convert the candidate-index range
   `[noverlap - wh, noverlap + ndump - wh)` to candidate timestamps using the
   existing candidate-time mapping, and publish only candidates whose timestamp
   is in that time interval, clipped to `[0, stop_sample)`. The ownership rule
   is defined on candidate timestamps; even boxcar widths can put the geometric
   window centre half a sample away from the reported candidate time.
5. Use the existing DBSCAN neighborhood metric for cross-block duplicate
   suppression: squared Euclidean distance in `(smearing_delay/2, time)` with
   the `radius_smearing` threshold, plus a boxcar extent allowance of
   `maxwn * tsamp` in time. This is a new boundary rule, not existing finite
   behavior; do not use a one-dimensional DM-index rule.
   To keep duplicate resolution and numbering well defined, stream mode holds
   block `k` candidates until block `k+1` has been processed. Compare the
   boundary candidates using the rule above, keep the higher S/N, assign
   sequence numbers at publication, and write the surviving candidates in
   timestamp order. Candidate image names and sequence numbers follow that
   publication order.
   Known limitation for this iteration: DBSCAN still runs per block, so a
   cluster that is split across a block boundary can fall below `minpts` before
   this comparison. The first implementation accepts that limitation; the
   cross-block cluster-split case is a recorded known-failing case, not a
   required pass. Carrying boundary points into the next block's clustering is
   a later iteration.
6. At explicit stop with `N` real samples, drain the pipeline with pinned
   deterministic blocks, not just one partial block. If the final raw block has
   `0 < n < ndump` samples, copy the real samples and fill the remainder with
   deterministic Gaussian noise. Then continue feeding full padded blocks until
   the last processed block's owned interval endpoint reaches `N`; this is the
   streaming analogue of the finite driver's `nleft = offset/ndump + 1` tail
   flush. Do not publish candidates with `t < 0` or `t >= N`. Stop at a block
   boundary, or at an empty block, takes the same drain path; `N = 0` publishes
   nothing. All padding uses one deterministic RNG stream seeded with
   `0x54585431` (continuing across blocks). Per-channel pad statistics are the
   mean and standard deviation of the last complete real block; if no complete
   real block exists, use all available real samples; if there are fewer than
   two samples or the deviation is zero, use mean 0 and deviation 1. The final
   block and all drain blocks use the same statistics and RNG stream. Add a
   deterministic finite-reference mode using the same pad and seed for
   equivalence tests. Keep the default finite behavior unchanged. The padded
   blocks do not add real data; a high-DM pulse missing its later dispersed
   tail at the stop point cannot be fully recovered.
7. Do not emit a final block because a growing file is temporarily short. Emit
   it only on an explicit stop. The finite tail currently uses random fill and
   remains unchanged; the deterministic reference mode is opt-in.
8. Wire the streaming mode to the growing beamformer file after the reader and
   block semantics are validated. Add stop markers, process exit handling,
   disk-growth monitoring, and candidate-output bounds at that stage.

## Test plan

The fixture directory is `/home/psr/src/transientx-fetch-pipeline/data`. The
fixtures stay outside the repository and are selected with
`TRANSIENTX_FIXTURE_DIR`.

Current tests:

- Fixture contract: SIGPROC headers, lengths, SHA-256 pins, injection times,
  and dispersion delays.
- Batch baseline: finite mode recovers one and three injected pulses with the
  known DM, width, and S/N values.
- Support helpers for candidate matching.

Next streaming tests (required with the first streaming code):

- Chunk-size invariance with regular, irregular, sub-row, and larger-than-
  `ndump` chunk sizes.
- Temporary short files do not finalize or trigger EOF behavior.
- Partial final blocks, stop at a block boundary, mid-block stop, and at an
  empty block, including the full drain block sequence, the first-partial
  statistics fallback, and publication ordering after the holding delay.
- Suppression before stream start and at or after the stop sample.
- Pulses exactly at ownership boundaries. The cross-block cluster-split case is
  recorded as a known-failing limitation for this iteration; carried-point
  clustering is a later iteration.
- Overlap sweeps at and around `wl + wh <= noverlap`, including
  `noverlap == ndump` and `CarrySize == BlockSize`.
- Warm-up blocks produce no candidates and preserve the dedispersion cache.
- Candidate comparison includes beam, frequency bounds, and sequence order
  in addition to time, DM, width, and S/N.

Run from the fork:

```bash
cd /home/psr/src/TransientX-fork

TRANSIENTX_FIXTURE_DIR=/home/psr/src/transientx-fetch-pipeline/data \
TRANSIENTX_FIL=/home/psr/software/bin/transientx_fil \
YMW16_DIR=/home/psr/src/XLibs/src/ymw16 \
python3 -m pytest -q tests/streaming

S=$HOME/.agents/skills/code-and-spec-check
"$S/scripts/check.sh" check -p . -s changed
"$S/scripts/check.sh" tla specs/streaming/StreamingBlocks.tla \
  --cfg specs/streaming/StreamingBlocks.cfg --workers 4
"$S/scripts/check.sh" tla specs/streaming/StreamingBlocks.tla \
  --cfg specs/streaming/StreamingBlocks-wide.cfg --workers 4
"$S/scripts/check.sh" tla specs/streaming/StreamingBlocks.tla \
  --cfg specs/streaming/StreamingBlocks-equal.cfg --workers 4
"$S/scripts/check.sh" tla specs/streaming/StreamingOwnership.tla \
  --cfg specs/streaming/StreamingOwnership.cfg --workers 4
"$S/scripts/check.sh" tla specs/streaming/StreamingOwnership.tla \
  --cfg specs/streaming/StreamingOwnership-even.cfg --workers 4
"$S/scripts/check.sh" tla specs/streaming/StreamingOwnership.tla \
  --cfg specs/streaming/StreamingOwnership-liveness.cfg --workers 4
```

## Formal model

`specs/streaming/StreamingBlocks.tla` models buffering, primary ranges, carry
context, final partial emission, FIFO publication, and explicit close as a
bounded state machine. TLC checks no loss or replay, exact primary partition,
exact carry context, bounded carry, FIFO order, partial-only-at-end,
close/finalization, and drain invariants. Three configurations cover different
block and carry sizes, including `CarrySize == BlockSize`. This model is
safety-only; it makes no liveness claim.

`specs/streaming/StreamingOwnership.tla` models candidate ownership, cross-block
duplicate suppression, holding until the next block is processed, release of the
final held block after the drain endpoint, publication ordering and sequence
numbers, and weak-fairness liveness after an explicit stop. Its configurations
cover odd and even boxcar widths, slack overlap, and a reduced liveness state
space. Raw-input-to-candidate time scaling, DBSCAN cluster-split behavior, and
padding noise are outside this model and are covered by the streaming tests.

## Iteration gates

Every implementation iteration must pass:

1. Changed-file lint with no unexplained suppressions.
2. TLA model checks complete with no counterexample.
3. The pytest streaming suite with the synthetic fixtures.
4. An agent-team review of the iteration diff and test results.
5. For stream-mode changes, the ownership/deduplication TLA model and its
   liveness expectation recorded in the formal model section.

## Implementation carry-overs from the planning review

- Exact cross-block suppression predicate, with all terms converted to the
  time unit used by `radius_smearing`:
  `(delta_smearing/2)^2 + max(0, |delta_time| - maxwn*tsamp)^2 <= radius_smearing^2`.
  Keep the higher S/N; break exact ties by keeping the earlier timestamp.
- Hold block `k` candidates until block `k+1` is processed. After the drain
  loop ends, release the final held block explicitly. Sequence numbers and
  image names are assigned in timestamp order at publication.
- Generate candidate images under temporary names while the dedispersion
  buffer for that block is still available; rename the images and write the
  candidate rows at publication. Do not silently disable `--saveimage` in
  streaming mode.
- Define stop sample `N` in raw input samples and convert it once to the
  candidate-time axis using the same sample clock as the candidate-time
  mapping, including `td`/`fd` scaling. Add a test that would fail on an
  off-by-`td` error.
- Mark the cross-block cluster-split test with a strict pytest xfail and a
  reason instead of skipping it.
- The ownership/deduplication TLA model must cover block ownership,
  cross-block deduplication, the drain endpoint, held-candidate release, and
  final publication; state its liveness/fairness expectation explicitly.

## Beamformer transport verification

The beamformer's single-file mode is selected with `output_chunk_seconds: 0`;
it writes one growing `beam.fil` directly, with no `.part` rotation. A smoke
test used a real 16k-channel, 8-bit beam file (10 s):

- `--stream --stream-eof-stop`, `-l 5 --overlap 0.2`, and a 121-DM plan exited
  0 and produced candidate output.
- A second run started with only the header present, appended six chunks of
  10,240 rows while the stream waited, then touched a stop marker. It exited 0
  and produced candidate output.

Host-side launch through the TUI, disk-growth monitoring, and candidate-output
limits remain follow-ups.

## Open decisions

- Keep the reader permanently inside TransientX or move it to XLibs after a
  versioned XLibs fork exists.
- Restart and checkpoint behavior for resuming at an existing file offset;
  the first release may require a clean start.
