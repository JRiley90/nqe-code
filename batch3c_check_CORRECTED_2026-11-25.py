#!/usr/bin/env python3
"""Batch 3C check, standalone entry point.

Actually performs the check v4.59.0 §6.3 run_batch3_psd_sos_and_convexity_audit
only claimed: it built free_vals and never used it, printed PASS
unconditionally, and never called exact_principal_minor_audit (defined
twice, called never). This script imports batch3c_check() from the
corrected verifier and runs it on the recorded k_feas.
"""
import importlib.util
import sys

_spec = importlib.util.spec_from_file_location(
    "track_b_verifier_corrected",
    __file__.rsplit("/", 1)[0] + "/track_b_verifier_CORRECTED_2026-11-25.py")
_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_mod)
batch3c_check = _mod.batch3c_check

if __name__ == "__main__":
    ok, _res = batch3c_check()
    sys.exit(0 if ok else 1)
