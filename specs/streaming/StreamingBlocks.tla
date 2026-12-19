---------------------------- MODULE StreamingBlocks ----------------------------
EXTENDS Integers, Sequences, FiniteSets

CONSTANTS BlockSize, CarrySize, MaxArrivals, MaxChunkSize
ASSUME BlockSize \in Nat /\ BlockSize > 0
ASSUME CarrySize \in Nat /\ CarrySize <= BlockSize
ASSUME MaxArrivals \in Nat /\ MaxArrivals > 0
ASSUME MaxChunkSize \in Nat /\ MaxChunkSize > 0

Record == [seq: Nat, first: Nat, last: Nat, context: Seq(Nat)]

VARIABLES source, arrivals, nextSample, buffer, carry, processedEnd,
          pending, delivered, finalized, done

vars == <<source, arrivals, nextSample, buffer, carry, processedEnd,
          pending, delivered, finalized, done>>

Suffix(s, n) ==
  IF n = 0 THEN <<>>
  ELSE IF n >= Len(s) THEN s
  ELSE SubSeq(s, Len(s) - n + 1, Len(s))

SuffixOfRange(lastSample, n) ==
  IF n = 0 THEN <<>>
  ELSE SubSeq([i \in 1..lastSample |-> i], lastSample - n + 1, lastSample)

DropFirst(s, n) ==
  IF n >= Len(s) THEN <<>>
  ELSE SubSeq(s, n + 1, Len(s))

AllRecords == delivered \o pending

Records ==
  {delivered[i] : i \in 1..Len(delivered)} \cup
  {pending[i] : i \in 1..Len(pending)}

NextSequenceNumber == Len(delivered) + Len(pending) + 1

NewRecord(firstSample, lastSample, context) ==
  [seq |-> NextSequenceNumber,
   first |-> firstSample,
   last |-> lastSample,
   context |-> context]

Init ==
  /\ source = "open"
  /\ arrivals = 0
  /\ nextSample = 1
  /\ buffer = <<>>
  /\ carry = <<>>
  /\ processedEnd = 0
  /\ pending = <<>>
  /\ delivered = <<>>
  /\ finalized = FALSE
  /\ done = FALSE

Arrive(n) ==
  /\ source = "open"
  /\ arrivals < MaxArrivals
  /\ n \in 1..MaxChunkSize
  /\ buffer' = buffer \o [i \in 1..n |-> nextSample + i - 1]
  /\ arrivals' = arrivals + 1
  /\ nextSample' = nextSample + n
  /\ UNCHANGED <<source, carry, processedEnd, pending, delivered, finalized, done>>

ProcessFull ==
  /\ Len(buffer) >= BlockSize
  /\ buffer' = DropFirst(buffer, BlockSize)
  /\ pending' = Append(pending,
       NewRecord(processedEnd + 1, processedEnd + BlockSize, carry))
  /\ carry' = Suffix(carry \o SubSeq(buffer, 1, BlockSize), CarrySize)
  /\ processedEnd' = processedEnd + BlockSize
  /\ UNCHANGED <<source, arrivals, nextSample, delivered, finalized, done>>

FinalizePartial ==
  /\ source /= "open"
  /\ ~finalized
  /\ Len(buffer) > 0
  /\ Len(buffer) < BlockSize
  /\ pending' = Append(pending,
       NewRecord(processedEnd + 1, processedEnd + Len(buffer), carry))
  /\ processedEnd' = processedEnd + Len(buffer)
  /\ carry' = Suffix(carry \o buffer, CarrySize)
  /\ buffer' = <<>>
  /\ finalized' = TRUE
  /\ UNCHANGED <<source, arrivals, nextSample, delivered, done>>

FinalizeEmpty ==
  /\ source /= "open"
  /\ ~finalized
  /\ Len(buffer) = 0
  /\ finalized' = TRUE
  /\ UNCHANGED <<source, arrivals, nextSample, buffer, carry, processedEnd,
                pending, delivered, done>>

Stop ==
  /\ source = "open"
  /\ source' = "stopped"
  /\ UNCHANGED <<arrivals, nextSample, buffer, carry, processedEnd,
                pending, delivered, finalized, done>>

Eof ==
  /\ source \in {"open", "stopped"}
  /\ ~done
  /\ source' = "eof"
  /\ UNCHANGED <<arrivals, nextSample, buffer, carry, processedEnd,
                pending, delivered, finalized, done>>

Deliver ==
  /\ Len(pending) > 0
  /\ delivered' = Append(delivered, Head(pending))
  /\ pending' = Tail(pending)
  /\ UNCHANGED <<source, arrivals, nextSample, buffer, carry,
                processedEnd, finalized, done>>

Finish ==
  /\ source /= "open"
  /\ finalized
  /\ Len(buffer) = 0
  /\ Len(pending) = 0
  /\ ~done
  /\ done' = TRUE
  /\ UNCHANGED <<source, arrivals, nextSample, buffer, carry,
                processedEnd, pending, delivered, finalized>>

Idle ==
  /\ done
  /\ UNCHANGED vars

Next ==
  \/ \E n \in 1..MaxChunkSize : Arrive(n)
  \/ ProcessFull
  \/ FinalizePartial
  \/ FinalizeEmpty
  \/ Stop
  \/ Eof
  \/ Deliver
  \/ Finish
  \/ Idle

Spec == Init /\ [][Next]_vars

TypeOK ==
  /\ source \in {"open", "stopped", "eof"}
  /\ arrivals \in 0..MaxArrivals
  /\ nextSample \in Nat
  /\ buffer \in Seq(Nat)
  /\ carry \in Seq(Nat)
  /\ processedEnd \in Nat
  /\ pending \in Seq(Record)
  /\ delivered \in Seq(Record)
  /\ finalized \in BOOLEAN
  /\ done \in BOOLEAN

NoLossOrReplay ==
  processedEnd + Len(buffer) = nextSample - 1

BufferIsNext ==
  buffer = [i \in 1..Len(buffer) |-> processedEnd + i]

CarryBound ==
  Len(carry) <= CarrySize

CarryIsSuffix ==
  Len(carry) <= processedEnd /\
  carry = SuffixOfRange(processedEnd, Len(carry))

ContextExact ==
  \A r \in Records :
    Len(r.context) =
      (IF r.first - 1 < CarrySize THEN r.first - 1 ELSE CarrySize)
    /\ r.context = SuffixOfRange(r.first - 1, Len(r.context))

PrimaryPartition ==
  IF processedEnd = 0 THEN Len(AllRecords) = 0
  ELSE IF Len(AllRecords) = 0 THEN FALSE
  ELSE
    /\ AllRecords[1].first = 1
    /\ AllRecords[Len(AllRecords)].last = processedEnd
    /\ \A i \in 1..Len(AllRecords) - 1 :
         AllRecords[i].last + 1 = AllRecords[i + 1].first
    /\ \A i \in 1..Len(AllRecords) :
         AllRecords[i].first <= AllRecords[i].last

FIFO ==
  \A i \in 1..Len(AllRecords) : AllRecords[i].seq = i

PartialOnlyAtEnd ==
  IF Len(AllRecords) = 0 THEN TRUE
  ELSE
    \A i \in 1..Len(AllRecords) :
      (AllRecords[i].last - AllRecords[i].first + 1 < BlockSize) =>
        (i = Len(AllRecords) /\ finalized)

FinalizedAfterClose ==
  finalized => source /= "open"

DoneDrained ==
  done => source /= "open" /\ finalized /\
          Len(buffer) = 0 /\ Len(pending) = 0

=============================================================================
