#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python -u twist.py
python -u twist_contents.py
python -u twist_models.py
python -u twist_mw.py
python -u twist_rational.py
python -u twist_transfer.py
