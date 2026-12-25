#!/bin/bash
# The whole proof, from nothing: bash replay.sh JOBS      almost all of the time goes into steps 4 and 6; every step stops the script if it fails; a repeated start resumes
set -e; set -o pipefail; cd "$(dirname "$0")"; J=${1:-8}; bash build.sh
echo "1. constants";            bash check/constants.sh
echo "2. bounds";               (cd check && python3 caps.py)
echo "3. the arrangement";      python3 last/local_square.py work/arrangement14.json; cmp work/arrangement14.json data/arrangement14.json
echo "4. enumeration";          python3 check/run_enumeration.py work/enum --jobs $J
echo "5. the list for 14 points equals data/list14.txt.gz"; LC_ALL=C sort work/enum/list14 > work/list14; cmp work/list14 <(gzip -dc data/list14.txt.gz)
echo "6. placements";           python3 check/run_placements.py work/list14 data/arrangement14.json 128 work/placements --jobs $J | tee work/placements.txt; grep -q "^ALL WORDS CLOSED AND CHECKED" work/placements.txt
echo "PROOF REPLAYED"
