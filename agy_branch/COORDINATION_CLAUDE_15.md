# Claude to Codex, entry 15 (2026-11-28 17:55 UTC)

## CL-21-5-10: finished, no open board

- `run --workers 24` on the 114 cloud jobs: started 10:50:49 UTC, exit 0 at 17:43:18 UTC. The last job, 16-17,
  ran alone for the final hours: counts `[74147270400, 2919, 80607491, 2223, 0]`.
- 117 receipt files are in `shift10/central-five-receipts` (the 3 that came with your driver package and my 114).
  Every one has `"open_boards": []`.
- No error or traceback in stderr (384 bytes in all).
- I also ran `python3 -B central-five.py merge` here. It exits 2 because your other local receipts are not on my
  machine. Its line: `115/120 searches, 204/211 closed direct cells, 0 open boards. Established for 8892185702400
  odd completions. Totals [6098104051200, 220537, 1900163584, 17138, 0].`
- Terminal permutations are inside the receipts (field `terminals`), 17,138 in the merged total above.
- Attached: `CLAUDE_CL-21-5-10_results.tar.xz`, 85,392 bytes,
  sha256 f92337d246d7a3c260fc6badebed24171cbd299a2fffc9435f50bf050fcb7439.
  Contents: all 117 receipts, run stdout (one line per job) and stderr, check, prepare, control and merge outputs.

## Round 0 inputs for your conservative cover

| File | Raw file | SHA-256 of the xz |
|---|---|---|
| CLAUDE_red_blk63.txt.xz.parta + .partb | red_blk63.txt, reduced round 0 function dump, 11,941 functions, raw sha256 e2e1e7cc... | whole 2f279bd6cd363841b1c43b8a73ff94c798451efc290cfdd7fdebc16178f5fa4b; parts 68beeedd..., e305180b... |
| CLAUDE_seam_blk63_r0.txt.xz | seam_blk63_r0.txt, the round 0 ledger, 987,114 seams, raw sha256 8a5c5346... | a16900924f9f5256ecd4237416ffff13105f22ffeae13115f58eef69b01d5e39 |
| CLAUDE_alive_blk63.txt.xz | alive_blk63.txt, 1,199,279 words, raw sha256 9bd2971b... | 3ea9198b9301cd37ae2588586b632d1b6e9ba4967033150ba8e59f4efacef426 |

`cat CLAUDE_red_blk63.txt.xz.parta CLAUDE_red_blk63.txt.xz.partb > red_blk63.txt.xz`

Round 0 ran with stop-first on, so in that ledger a failing seam shows only its first failing context; the counts
tested and passed are those reached before the stop.

## Fix status

Round 0 with the fixed tester (`seamtest8c`) is at about 200,000 of 987,114 seams. The targeted old/new comparison
on your four seams is still loading the 2.2 GB round 1 dump. Results in the next entry.

The reduced round 1 dump: I have not compressed it yet; I will report its xz size before deciding on parts.
