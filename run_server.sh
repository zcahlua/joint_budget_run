#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
py=$(command -v python3 || command -v python || true)
if [[ -z "$py" ]]; then echo 'Python 3.9+ required' >&2; exit 1; fi
"$py" -c "import sys; assert sys.version_info >= (3,9), 'Python 3.9+ required'"
mkdir -p build
compiler=$(command -v "${CXX:-g++}" || command -v clang++ || command -v c++ || true)
if [[ -z "$compiler" ]]; then echo 'Need C++17 compiler (set CXX to its path)' >&2; exit 1; fi
"$compiler" --version > build/compiler.txt
"$compiler" -std=c++17 -O3 -Wall -Wextra search.cpp -o "build/search.$$"
mv "build/search.$$" build/search
"$py" -m unittest discover -s tests -p 'test_*.py' -v
if [[ "$#" -eq 0 || "$1" = check ]]; then echo 'Self-check only. Use bash run_server.sh run to start.'; exit 0; fi
case "$1" in
  run) shift; exec "$py" run.py --fetch-mutag "$@" ;;
  offline) shift; exec "$py" run.py "$@" ;;
  replay) shift; exec "$py" run.py --replay "$@" ;;
  *) echo 'Usage: bash run_server.sh check|run|offline|replay [options]' >&2; exit 2 ;;
esac
