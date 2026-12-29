#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B submission/verify.py
python3 -B submission/independent.py
