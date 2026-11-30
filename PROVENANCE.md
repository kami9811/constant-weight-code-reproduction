# Sources and redistribution

The upper-bound derivations, search code, arithmetic checks and certificates are research materials for Yuta Kawakami's study. This snapshot grants no additional licence to third-party material. No new public software licence for the author's materials has been selected for this private snapshot.

| Original evidence archive | Bytes | SHA-256 |
|---|---:|---|
| constant-weight-evidence.zip | 30,255 | 5e08c3f780f8b922ea2e4e54bb659525354275fb956112ed63b565ba80bbe8d2 |
| A-32-16-13-final-proof.zip | 83,594,136 | 3a18073f61790670d1616475f314a627e54fb4319bc623f3b5fafadecffde91d |

The first archive also contains an unrelated shortening experiment. The reproduction checkout includes the proof notes and the complete verifier inputs for lengths 27 and 29. The second archive's final RESULTS.md is byte-identical to the handoff's THEOREM.md. The entire archived file tree is recoverable via the preparation command; older notes within it are labelled as historical by RESULTS.md. The two original ZIPs are preserved in their originating workspaces.

## Known lower bounds

A. E. Brouwer maintains the [bounds table](https://aeb.win.tue.nl/codes/Andw.html). On 30 November 2026 its entries gave intervals 19–20, 28–29 and 25–26. The first two lower bounds have the marker “c” for a circulant or a code with a cyclic group; the table entry does not name an individual constructor. The third has the marker “R” for Christopher D. Rosin. The corresponding upper bound 26 is credited by the table to Jiang Chang. We credit the table for this attribution and the constructions to their sources. The upper endpoints excluded in this study are 20, 29 and 26.

| Parameters | Original source | Property checked after restoration |
|---|---|---|
| (27,14,12) | [orbit representatives i27.12](https://aeb.win.tue.nl/codes/cwc/d14/i27.12) | 19 words, all 171 distances equal 14 |
| (29,14,11) | [orbit representatives i29.11](https://aeb.win.tue.nl/codes/cwc/d14/i29.11) | 28 words, 357 distances 14 and 21 distances 16 |
| (32,16,13) | [25 words](https://aeb.win.tue.nl/codes/cwc/d16/a32.16.13.25), [Rosin's construction paper](https://arxiv.org/abs/2603.00174) | 25 words, all 300 distances equal 16 |

The linked table and three witness files did not display an explicit redistribution licence when checked on 30 November 2026. Their bytes, and the original ZIPs containing them, are omitted from Git history. The verifier retrieves the exact files from the stated URLs or reads them from a user-supplied directory, and verifies the original SHA-256 values in witnesses.json. The literature referenced in the proof notes is cited by link. Python packages and the compiler are external dependencies.
