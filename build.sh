#!/bin/bash
# needs g++ (C++20); nothing else
set -e; cd "$(dirname "$0")"; mkdir -p build work; CXX="${CXX:-g++} -O3 -march=native -std=c++20"
$CXX -Isearch search/search_stream.cpp -o build/search_stream; $CXX -Isearch search/search_words.cpp -o build/search_words; $CXX -Isearch search/search_placements.cpp -o build/search_placements
$CXX -pthread check/verify_stream.cpp -o build/verify_stream; $CXX -Wno-stringop-overflow -pthread check/glue_again.cpp -o build/glue_again; $CXX check/verify_placements.cpp -o build/verify_placements
ls build
