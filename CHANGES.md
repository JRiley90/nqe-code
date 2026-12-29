# CHANGES — nqe-code

29 Dec 2026. Path edits only; no logic changed. Each file needed `os` for the new line, so `import os` was added.

| File | Line | Before | After |
|---|---|---|---|
| `pair_exact_all.py` | 14 (before edit) | `sys.path.insert(0, '/home/hatch/workspace/drive-cleanup/nqe/finish-work/hex')` | `sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))` |
| `pair_exact_all.py` | 13 (inserted) | (no line) | `import os` |
| `lemma23_checks.py` | 18 (before edit) | `sys.path.insert(0, '/home/hatch/workspace/drive-cleanup/nqe/finish-work/hex')` | `sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))` |
| `lemma23_checks.py` | 17 (inserted) | (no line) | `import os` |
| `containment_genuine.py` | 20 (before edit) | `sys.path.insert(0, '/home/hatch/workspace/drive-cleanup/nqe/finish-work/hex')` | `sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))` |
| `containment_genuine.py` | 19 (inserted) | (no line) | `import os` |

The old path pointed at a folder named `hex`. The imports that need it are `from hexlib import M_hex` (in `lemma23_checks.py` and `containment_genuine.py`). `hexlib.py` is in `nqe-code/`, the scripts' own folder, so the relative path points there. `pair_exact_all.py` does not import `hexlib` itself.

- Added `LICENSE` (MIT).
