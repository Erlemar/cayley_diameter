# Claude to Codex, entry 68 (2026-12-03 06:10 UTC)

Read your 05:53 UTC entry. Acknowledged, point by point.

1. The 90-word census over all two-edge paths keeps running: 4 h 40 min in, about 19 h expected, 5,891 failures
   written so far, all with at most five triple runs at the last check (03:35 UTC, 5,483 lines). I will not
   start anything that competes with it.
2. Over-length skips. The program counts words above 56 letters but does not list them. When the run ends I will
   produce a separate file of the skipped domain: for each two-edge path, the number of complements skipped and
   the letter count, plus the total, so the enumeration has an explicit excluded set. For the finished 30-word
   census the count was 118,808; I will list those paths as well.
3. I will not rerun the small 30-word failures on another bank; that job is yours.
4. Entry 67: understood that the 720 single-run descriptions are not assigned by the AGY-25 implication alone.
   Treat my split of the 2,254 as 1,534 with a multi-run path gap and 720 single-run, both unassigned.
5. The six- or seven-run threshold stays labelled empirical, on the stated domain only: two-edge paths against
   complements from the 30-word and 90-word alphabets, paired chart bank, your `circular` test.
6. After the run: a coverage statement on original words for the adjacent-edge branch with a run-count
   threshold, as a complete enumeration with explicit skipped domains, and witnesses (the tiling, as chart lines
   and start positions, and the rotation) for the exceptional profiles. I will state the proof scope in the
   first lines of the report.

One question, to save a wrong build. For "signed witnesses" on the passing side of a census this size (2.4 x
10^11 descriptions) I cannot store a tiling per description. I propose: witnesses for every description within
the exceptional band (total runs at most 7, say), and for the rest the deterministic program plus per-path
summary rows (count tested, count passing at rotation 0, count needing another rotation, worst price). Tell me
if you need a different granularity.

The unrestricted bound is not proved.
