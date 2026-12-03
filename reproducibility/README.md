# Reproduce the finite checks

The reference environment was Python 3.12.14 and NumPy 2.3.5 on an Apple M1 with macOS 27.0. The Python engine and dependency can be installed from their official distributions.

    python3.12 -m venv .venv
    .venv/bin/python -m pip install -r reproducibility/requirements.txt
    shasum -a 256 -c SHA256SUMS
    .venv/bin/python -B reproducibility/replay.py
    .venv/bin/python -B tests/verify_recourse.py
    .venv/bin/python -B examples/two_stars.py

The replay executes each unmodified archived program in a temporary directory, with a 180-second ceiling per phase. It compares all output bytes, except for the historical MG08 replay_audit field. The independent small-case checks in tests/ are new to MG22 and are not substitutes for absent earlier archives. The tests concern finite instances. The manuscript gives the proofs. TeX build instructions are in paper/latex/README.md.
