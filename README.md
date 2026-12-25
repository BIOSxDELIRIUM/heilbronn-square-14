# Fourteen points in a square: proof package

The optimum of Heilbronn's triangle problem for 14 points in a square. The statement and the argument are in `NOTE.md`; this package lets anyone replay the proof.

    bash replay.sh 16          # everything from nothing, about 110 core-hours on AMD EPYC 7B13; a repeated start resumes
    bash build.sh && bash check/constants.sh && (cd check && python3 caps.py) && python3 last/local_square.py work/arrangement14.json          # seconds

Needs Linux or macOS, g++ with C++20 and Python 3.9 or later, standard library only (`tests/real_configurations.py` needs numpy).

## What has to be trusted

| step | program | what it proves |
|---|---|---|
| constants | `check/constants.sh` with `check/verify_stream.cpp` | least area of a triangle with 2 to 7 points inside; 12 points in convex position (it also proves the bounds for 11 and 13, not needed here) |
| bounds | `check/caps.py` | every numerical bound handed to the search, in fractions |
| the arrangement | `last/local_square.py`, `last/intervals.py` | the known arrangement, its value, and that it is alone in a cube; the widths used for equality |
| enumeration | `check/verify_stream.cpp`, `check/run_enumeration.py` | the lists of sign tables of peeled subsets (NOTE, section 2) of 11, 12, 13 and 14 points are complete |
| gluing | `check/glue_again.cpp` | every table of n points with all its hull deletions in the list for n-1 is found |
| the square | `check/verify_placements.cpp`, `check/windows.py`, `check/run_placements.py` | none of the tables left can be placed in the square, except in the neighbourhoods of the arrangement |

Besides these programs there are the compiler and the machine; nothing else has to be trusted. The search (`search/`) only proposes; the checkers share no code with it. If the search skips a case, the checker stops: it generates the starting cases itself and follows every split.

## Data

`data/list14.txt.gz`: the 11,278 tables that survive the enumeration (hull size, signs of the 364 triples in lexicographic order). `data/arrangement14.json`: the arrangement, rebuilt by `local_square.py`.

## Tests of the checkers

`tests/corrupt_stream.py`, `corrupt_words.py` and `corrupt_placements.py` spoil a proof in many ways and expect a refusal every time. `tests/real_configurations.py` takes real configurations (the arrangement, its peeled subsets, random walks) and makes sure that none of them was thrown out. The logs of our runs are in `tests/logs`; all 1,488 spoiled proofs were refused.

## Credits and licence

The arrangement was found by Mark Beyleveld (2006), its exact coordinates by Rhys Chappell. The method and the search programs are Rhys Chappell's: *Optimal Heilbronn configurations*, December 2026, https://doi.org/10.5281/zenodo.25134829, MIT licence (`search/LICENSE.chappell`). We added the bounds for this case, the inequalities of the square at every level, and the proof streams. The checkers and the gluing program are ours. BIOSxDELIRIUM lab, with Claude Opus 5.6, December 2026. MIT licence.
