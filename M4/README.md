# Milestone 4 - Pattern Co-occurrence (Kept Edges)

## What M4 asks
> Which patterns *travel together* on the same wafer, and which groups of
> three or more of them form **combined failure modes**?

M4 has TWO deliverables (two test cases):

- **Test case 4.1 - Kept edges**: for every pair of pattern labels, keep those
  whose co-occurrence has high lift and passes significance testing.
- **Test case 4.2 - Cliques**: from those kept edges, find every maximal
  group of >= 3 mutually-connected patterns.

## Files

| File | Meaning |
|---|---|
| `m4_extra_wafers.csv`         | 100 wafers of pre-classified patterns (same schema as M1 output) |
| `output/TestCase_4_1.csv`     | Golden kept edges (test case 4.1) |
| `output/TestCase_4_2.csv`     | Golden cliques of size >= 3 (test case 4.2) |
| `expected_m4_edges.csv`       | Same content as TestCase_4_1.csv (legacy filename) |
| `expected_m4_cliques.csv`     | Same content as TestCase_4_2.csv (legacy filename) |

## How to use
1. Run your M1 solution on the 20 T-wafers in `../M1/inputs/` -> your 20-wafer CSV.
2. Concatenate that with `m4_extra_wafers.csv` (100 wafers).
3. Run your M4 co-occurrence analysis on the combined ~120-wafer set.
4. Emit two CSVs (see Deliverable below) and compare against the expected files.

## Vocabulary
Only the four M1 pattern types appear: **Ring**, **EdgeRing**, **Scratch**, **Cluster**.
Bucketing rules are identical to M1's (Ring Inner/Mid/Outer, Scratch H/D1/V/D2,
Cluster Q1..Q4, EdgeRing single bucket).

`m4_extra_wafers.csv` uses the **exact same schema** as M1 output:
```
waferID,patternID,patternName,bucket
```
Just `pd.concat` your M1 output with this file -- no schema translation needed.

## Rules (deterministic)

For every unordered pair of distinct pattern-bucket labels (e.g. `Ring@Mid`,
`Cluster@Q3`), compute the co-occurrence in the combined 120-wafer set.

Keep an edge when **all three gates hold**:

| Gate                 | Threshold                                              |
|----------------------|--------------------------------------------------------|
| support              | co-occurrence count >= 5                               |
| lift                 | observed / expected >= 1.5                             |
| adjusted p-value     | Benjamini-Hochberg adjusted Fisher's exact p <= 0.05   |

Use **Fisher's exact test, alternative="greater"** and **Benjamini-Hochberg**
correction across all candidate pairs.

Then find all **maximal cliques of size >= 3** in the kept-edge graph
(Bron-Kerbosch is the reference algorithm).

## Deliverables

Two CSVs.

### `output/TestCase_4_1.csv` -- edges
Kept edges, one row per pair. `bucket` cells are empty for EdgeRing.
```
patternA,patternA_Bucket,patternB,patternB_Bucket
Cluster,Q3,EdgeRing,
Cluster,Q3,Ring,Inner
```
**Row order:** within each pair, sort the two labels alphabetically. Sort the
whole edge list by `(patternA, patternA_Bucket, patternB, patternB_Bucket)`.

### `output/TestCase_4_2.csv` -- cliques
Long-format, one row per clique member.
```
cliqueID,memberOrder,patternName,bucket
C1,1,Cluster,Q3
C1,2,EdgeRing,
C1,3,Ring,Inner
```

## Planted signals

| Signal                                                | Expected verdict |
|-------------------------------------------------------|------------------|
| `Ring@Mid + Scratch@D1` (each ~70% prevalent)         | **Rejected** (lift ~ 1.0 -- base-rate trap) |
| `Cluster@Q1 + Ring@Outer + Scratch@V`                  | **Accepted** clique (6 wafers) |
| `Cluster@Q2 + EdgeRing + Scratch@H`                    | **Accepted** clique (6 wafers) |
| `Cluster@Q3 + EdgeRing + Ring@Inner`                   | **Accepted** clique (8 wafers) |
| `Cluster@Q4 + Ring@Outer + Scratch@D2`                 | **Accepted** clique (6 wafers) |

`EdgeRing` and `Ring@Outer` participate in two cliques each -- exactly the
scenario Bron-Kerbosch handles correctly and naive "pick any triangle"
approaches get wrong.

WaferIDs are `W_L01_001 .. W_L04_025` so they will not collide with your
`T01 .. T20` wafers from M1.
