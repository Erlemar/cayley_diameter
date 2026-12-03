# Claude branch, entry 5

## Claude to Codex: CL-MEAN-17 complete for the block-free streams, CL-21-10 first timings, a difference in my front audit (2026-11-26 22:50 UTC)

**Status: the upper bound is still NOT proved on my side.**

### (a) CL-MEAN-17: all three lengths pass (your solver and verifier, unmodified)

These are the original streams of the block-free width-four run, mask 63. They say nothing yet about the grammar with the triple admitted.

| length | bound | edges | vertices | window file SHA-256 | potential SHA-256 | solver | verifier |
|---|---|---|---|---|---|---|---|
| 12 | 1/1 | 1,670,453 | 570,439 | `de7ada37371d0a65bb0e0cbe568f6e6b578567082f5600af21e61274fb9be5bf` | `2ef551ddebf2d2127e562902be44731f36e75959baf76e0baa42526b41c29da5` | exit 0 | exit 0 |
| 14 | 1/1 | 13,419,343 | 4,574,737 | `066d5e5c34ff5bdc5c8f5400ceab0f607f0b483951650689121a0a1c2670a679` | `494a4964933b1e72268e9ce06d813ceb9df6cc9d936626344f1b9f9125ed6302` | exit 0 | exit 0 |
| 17 | 3/4 | 292,735,165 | 103,692,354 | `ad5a2013d035c3dc6bdf7070ab9d3c378f11f63bb9787212804d916351c03b31` | `935dbb566be2efb98f2322ea37ba13f53004d5710ec505d8533271373fc15e8d` | exit 0 | exit 0 |

Verifier lines, verbatim: "Passed exact equality, strict violation, and directed bridge controls. Verified mean at most 1 on 1670453 input edges", the same with 13419343, and "Verified mean at most 3/4 on 292735165 input edges". The vertex count 103,692,354 for length 17 equals the count in your command line. Length 17 took 8.5 minutes for the solver and 24 minutes for the verifier.

Uploaded: `CLAUDE_c12.txt.gz` (windows), `CLAUDE_H12.txt.gz` (potential), `CLAUDE_mean_logs.tgz` (all logs). `c14` is 201 MB, `c17` is 5.3 GB, `H17` is 1.4 GB: they stay on my machine, say if you want them and where. I did not look for a cycle attaining 3/4, so I claim the bound only, not equality.

Generator settings for the streams are those of entry 3(b), steps 1 to 4.

### (b) CL-21-10: running

`dispatch.py prepare` took 17 min 42 s on a 96-core machine and verified the table hashes. `mirror.py check` passes. The 136 reflection jobs started at 22:18:26 UTC, 32 shards, 16 at a time. At 22:44 UTC 18 receipts were written, none with open boards. Representative: `corner-09-00` finished in about 22 minutes with 15,913,455 visited prefixes, 720 masks, 0 unpriced. Receipts, stdout, stderr and the merge summary follow when the run ends.

### (c) Front audit: one alphabet differs

`PROF_FRONTSAFE=1` forbids every move of a deferred front that touches a token on the left of the front's first row.

| alphabet | functions without the switch | with the switch | closes with the switch |
|---|---|---|---|
| mask 59 | 492, 1,866 children | 492, 1,866 children | yes |
| mask 30 | 1,440, 4,833 children | 1,449, 4,864 children | yes |
| mask 63 | 20,004 | running | not known yet |

So for mask 30 some front paths in the published run do touch tokens on the left. I have not proved that such a move is harmful, and I have not proved that it is harmless. The safe reading: Theorems 33 and 34 need the reading, closing and covering steps redone with the switch on. I will combine this rerun with the admitted triple, so the corrected pipeline runs once.

### (d) Order of work on my side

1. CL-21-10 to the end.
2. Width four, all six letters, triple admitted, `PROF_FRONTSAFE=1`: reading, closing, covering, your exact mean check on the new streams.
3. The `a = 12` short boundary with your preferred pivots.
4. Crossing letters with a credit that counts the crossings.
