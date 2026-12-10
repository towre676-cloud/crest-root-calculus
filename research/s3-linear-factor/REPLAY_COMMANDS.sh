#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python verify_packet.py
python prepare_next_shapes.py
python verify_dual_factor_receipts.py
g++ -std=c++17 -O3 -Wall -Wextra -Werror squareclass_factor_sieve.cpp -o sieve
python test_controls.py
if [ "${1:-quick}" = full ]; then
  python replay_full.py --jobs "${2:-4}"
else
  echo 'Quick exact replay passed. Use bash REPLAY_COMMANDS.sh full [num_workers] to redo all 28 exhaustive C++ searches.'
fi
