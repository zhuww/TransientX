---------------------------- MODULE StreamingOwnership ----------------------------
(*
  Candidate ownership, cross-block duplicate suppression, and final publication
  for the streaming TransientX plan in .agents/notes/proposed/streaming-upgrade.md.

  Time units. Candidate timestamps, Radius, and MaxWn are expressed in units of
  the dedispersed sample tsamp. A candidate record's smear2 field is the
  already-halved smearing coordinate (smearing_delay / 2) in the same units.
  Thus Duplicate below is exactly the accepted predicate
    (delta_smearing / 2)^2
      + max(0, |delta_time| - maxwn * tsamp)^2
      <= radius_smearing^2
  after normalizing every time by tsamp.

  Block ownership. For candidate-producing block k (0-based, after the
  pipeline's warm-up blocks), the boxcar candidate-index window is
  [0, noverlap + ndump). Mapping candidate index i to time gives
  [k*ndump - noverlap, (k+1)*ndump). The owned subrange
  [noverlap - wh, noverlap + ndump - wh) of the plan maps to
  [k*ndump - wh, (k+1)*ndump - wh). Search and ownership definitions below use
  exactly those ranges. The constraints Wl + Wh <= Overlap <= ndump ensure the
  owned range lies inside the searched window.

  The model abstracts away padding noise and DSP arithmetic. It does model
  that processing a block generates candidate records over the searched
  window, that non-owned/out-of-range records are discarded, that the previous
  block's candidates are held until the next block is processed, and that the
  final held block is released only after the drain endpoint is reached.

  Explicit stop only: there is no EOF transition. The reader must not finalize
  on a temporarily short file.

  Conversion and scope. arrived, stopSample, block ranges, and the drain endpoint
  are on the candidate-time axis after the one raw-input-to-candidate-time
  conversion (including td/fd scaling). The model starts at candidate-producing
  blocks after warm-up and does not model DBSCAN, padding noise, or image files.

  Liveness. Spec includes weak fairness of Next. EventuallyDone is checked in
  StreamingOwnership.cfg: after an explicit stop, fair block processing,
  publication, final release, and completion must eventually reach done. The
  only liveness obligation is triggered by Stop; an input that never stops is
  not required to terminate.
*)
EXTENDS Integers, Sequences, FiniteSets

CONSTANTS BlockSize, Overlap, MaxWn, MaxSamples, MaxCandidates,
          MaxSmear, MaxSnr, Radius

Wl == MaxWn \div 2 + 1
Wh == (MaxWn - 1) \div 2
MaxBlocks == (MaxSamples + Wh) \div BlockSize + 1

ASSUME BlockSize \in Nat /\ BlockSize > 0
ASSUME MaxWn \in Nat /\ MaxWn > 0
ASSUME Overlap \in Nat /\ Overlap >= Wl + Wh /\ Overlap <= BlockSize
ASSUME MaxSamples \in Nat
ASSUME MaxCandidates \in Nat /\ MaxCandidates > 0
ASSUME MaxSmear \in Nat /\ MaxSmear > 0
ASSUME MaxSnr \in Nat /\ MaxSnr > 0
ASSUME Radius \in Nat /\ Radius > 0

Candidate == [block: Nat, time: Int, smear2: Nat, snr: Nat]
PublishedCandidate == [seq: Nat, block: Nat, time: Int, smear2: Nat, snr: Nat]

VARIABLES source, arrived, stopSample, blocksProcessed, held, toPublish,
          published, finalReleased, done

vars == <<source, arrived, stopSample, blocksProcessed, held, toPublish,
          published, finalReleased, done>>

SearchLow(k) == k * BlockSize - Overlap
SearchHigh(k) == k * BlockSize + BlockSize
OwnedLow(k) == k * BlockSize - Wh
OwnedHigh(k) == (k + 1) * BlockSize - Wh

Owned(k, c) == OwnedLow(k) <= c.time /\ c.time < OwnedHigh(k)
InSearch(k, c) == SearchLow(k) <= c.time /\ c.time < SearchHigh(k)

Admissible(c) ==
  0 <= c.time /\
  c.time < (IF source = "stopped" THEN stopSample ELSE arrived)

SearchCandidates(k) ==
  { [block |-> k, time |-> t, smear2 |-> s, snr |-> v] :
      t \in (SearchLow(k))..(SearchHigh(k) - 1),
      s \in 0..MaxSmear,
      v \in 0..MaxSnr }

(* The block owns only candidates in its timestamp interval; candidates outside
   [0, N) are dropped at the same boundary. Searching and owning are separate
   definitions so the ownership range remains reviewable. *)
EligibleCandidates(k) ==
  {c \in SearchCandidates(k) : Owned(k, c) /\ Admissible(c)}

Endpoint(k) ==
  IF k = 0 THEN 0 ELSE k * BlockSize - Wh

Abs(value) ==
  IF value < 0 THEN -value ELSE value

Duplicate(c, d) ==
  LET deltaSmear == c.smear2 - d.smear2
      deltaTime == c.time - d.time
      excess == Abs(deltaTime) - MaxWn
      timeTerm == IF excess > 0 THEN excess ELSE 0
  IN deltaSmear * deltaSmear + timeTerm * timeTerm <= Radius * Radius

(* Higher S/N wins. Exact ties keep the earlier candidate timestamp; if the
   timestamps also tie, the earlier block wins, making the choice total. *)
Outranks(c, d) ==
  \/ c.snr > d.snr
  \/ /\ c.snr = d.snr
     /\ c.time < d.time
  \/ /\ c.snr = d.snr
     /\ c.time = d.time
     /\ c.block < d.block

PublishedCandidates ==
  {published[i] : i \in 1..Len(published)}
KnownCandidates ==
  held \cup toPublish \cup PublishedCandidates

Init ==
  /\ source = "open"
  /\ arrived = 0
  /\ stopSample = 0
  /\ blocksProcessed = 0
  /\ held = {}
  /\ toPublish = {}
  /\ published = <<>>
  /\ finalReleased = FALSE
  /\ done = FALSE

Arrive ==
  /\ source = "open"
  /\ arrived < MaxSamples
  /\ arrived' = arrived + 1
  /\ UNCHANGED <<source, stopSample, blocksProcessed, held, toPublish,
                published, finalReleased, done>>

Stop ==
  /\ source = "open"
  /\ source' = "stopped"
  /\ stopSample' = arrived
  /\ UNCHANGED <<arrived, blocksProcessed, held, toPublish,
                published, finalReleased, done>>

(* Publication is serialized: the next block is processed after the previous
   block's toPublish set is empty. This only restricts scheduling; it preserves
   the plan's one-block holding delay and timestamp publication order. *)
ProcessBlock ==
  LET k == blocksProcessed IN
  /\ toPublish = {}
  /\ IF source = "open"
     THEN (k + 1) * BlockSize <= arrived
     ELSE Endpoint(k) < stopSample
  /\ \E fresh \in SUBSET EligibleCandidates(k) :
       Cardinality(fresh) <= MaxCandidates
       /\ LET heldSurvivors ==
                {h \in held : ~\E c \in fresh : Duplicate(h, c) /\ Outranks(c, h)}
              newSurvivors ==
                {c \in fresh : ~\E h \in held : Duplicate(h, c) /\ Outranks(h, c)}
          IN
            /\ toPublish' = heldSurvivors
            /\ held' = newSurvivors
            /\ blocksProcessed' = k + 1
            /\ UNCHANGED <<source, arrived, stopSample, published,
                          finalReleased, done>>

PublishNext ==
  /\ toPublish /= {}
  /\ \E c \in toPublish :
       /\ \A d \in toPublish : c.time <= d.time
       /\ toPublish' = toPublish \ {c}
       /\ published' = Append(published,
            [seq |-> Len(published) + 1,
             block |-> c.block,
             time |-> c.time,
             smear2 |-> c.smear2,
             snr |-> c.snr])
       /\ UNCHANGED <<source, arrived, stopSample, blocksProcessed,
                     held, finalReleased, done>>

ReleaseFinal ==
  /\ source = "stopped"
  /\ ~finalReleased
  /\ toPublish = {}
  /\ Endpoint(blocksProcessed) >= stopSample
  /\ toPublish' = held
  /\ held' = {}
  /\ finalReleased' = TRUE
  /\ UNCHANGED <<source, arrived, stopSample, blocksProcessed,
                published, done>>

Finish ==
  /\ source = "stopped"
  /\ finalReleased
  /\ toPublish = {}
  /\ held = {}
  /\ Endpoint(blocksProcessed) >= stopSample
  /\ ~done
  /\ done' = TRUE
  /\ UNCHANGED <<source, arrived, stopSample, blocksProcessed,
                held, toPublish, published, finalReleased>>

Idle ==
  /\ done
  /\ UNCHANGED vars

Next ==
  \/ Arrive
  \/ Stop
  \/ ProcessBlock
  \/ PublishNext
  \/ ReleaseFinal
  \/ Finish
  \/ Idle

(* Weak fairness is part of the specification so the progress claim below is
   meaningful. Before a stop the input may produce or pause arbitrarily; after
   Stop, only finitely many drain blocks and publications remain. *)
Spec == Init /\ [][Next]_vars /\ WF_vars(Next)

EventuallyDone == (source = "stopped") ~> done

TypeOK ==
  /\ source \in {"open", "stopped"}
  /\ arrived \in 0..MaxSamples
  /\ stopSample \in 0..MaxSamples
  /\ blocksProcessed \in 0..MaxBlocks
  /\ held \subseteq Candidate
  /\ toPublish \subseteq Candidate
  /\ published \in Seq(PublishedCandidate)
  /\ finalReleased \in BOOLEAN
  /\ done \in BOOLEAN

StopSampleFrozen ==
  /\ source = "open" => stopSample = 0
  /\ source = "stopped" => stopSample = arrived

OwnershipWindowInsideSearch ==
  \A k \in 0..MaxBlocks :
    /\ SearchLow(k) <= OwnedLow(k)
    /\ OwnedHigh(k) <= SearchHigh(k)

CandidateRange ==
  \A c \in (held \cup toPublish \cup PublishedCandidates) :
    0 <= c.time /\ c.time < arrived

PublishedOwned ==
  \A p \in PublishedCandidates :
    Owned(p.block, p) /\ 0 <= p.time /\ p.time < arrived

HeldIsLastBlock ==
  /\ blocksProcessed = 0 => held = {}
  /\ \A c \in held : c.block + 1 = blocksProcessed

PendingIsPreviousBlock ==
  \A c \in toPublish :
    IF finalReleased
    THEN c.block + 1 = blocksProcessed
    ELSE c.block + 2 = blocksProcessed

PublishedBlocksOrdered ==
  \A p \in PublishedCandidates :
    finalReleased \/ p.block + 1 < blocksProcessed

PublishedSequence ==
  \A i \in 1..Len(published) : published[i].seq = i

PublishedTimestampOrder ==
  \A i \in 1..(Len(published) - 1) :
    published[i].time <= published[i + 1].time

NoCrossBlockDuplicates ==
  \A c \in KnownCandidates, d \in KnownCandidates :
    c /= d /\ Abs(c.block - d.block) = 1 => ~Duplicate(c, d)

FinalReleaseAfterDrain ==
  finalReleased =>
    source = "stopped" /\ Endpoint(blocksProcessed) >= stopSample

DoneFinal ==
  done =>
    /\ source = "stopped"
    /\ finalReleased
    /\ held = {}
    /\ toPublish = {}
    /\ Endpoint(blocksProcessed) >= stopSample

EmptyStopSilent ==
  source = "stopped" /\ stopSample = 0 =>
    /\ published = <<>>
    /\ held = {}
    /\ toPublish = {}
    /\ blocksProcessed = 0

BlockBound ==
  blocksProcessed <= MaxBlocks

=============================================================================
