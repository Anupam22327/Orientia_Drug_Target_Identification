# Test report (at time of reconstruction)

Environment: Linux, Python 3.13.18, pytest 9.1.1, openpyxl 3.1.5.

| Check | Outcome |
|---|---|
| `python -m pytest` (56 tests: synthetic unit tests and real-data integration) | 56 passed, 0 failed |
| Complete pipeline, Python 3.13, with Excel export | completed |
| Complete pipeline, Python 3.11 and 3.12, `--skip-excel` | completed |
| Pipeline with `--tie-break historical` | completed |
| Unzip of the delivered archive, then pipeline and tests | completed, 56 passed |

Not tested: `run_blastp.py` against real BLAST+; `pip install` from
`requirements.txt` (no network); `environment.yml`; VS Code configuration inside
VS Code (JSON validity only); Ubuntu/WSL on your machine.

"Passed" means the code behaves as tested. Differences between recreated and
historical results are expected in places and are described in `RESULTS.md`.
