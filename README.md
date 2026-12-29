# nqe-code

NQE Python scripts from Google Drive: the standalone scripts, the newest audit-scripts zip (v4.61.10, in `audit_scripts_v4.61.10/`), and one script found only in the Sections 44–47 master archive zip.

Language: Python.

**Status: UNVERIFIED.** None of these scripts was run in this job. `py_compile` was run as a syntax check only, which is not verification.

Note: `pair_exact_all.py`, `lemma23_checks.py` and `containment_genuine.py` used to add a hard-coded local path to `sys.path`. On 29 Dec 2026 this was changed to the script's own folder, where `hexlib.py` is (see CHANGES.md). `lemma23_checks.py` and `containment_genuine.py` also read `corners_exact.json` from the working directory, and that file is not in this folder.

## Files

| File | Language | Purpose | Dependencies (imports) |
|---|---|---|---|
| Frontier4-followup-2026-11-25-check1_scalar.py | Python | Frontier 4 follow-up — numerical checks (25 Nov 2026). | numpy, scipy |
| Frontier4-followup-2026-11-25-check2_sharpness.py | Python | Refine the best random scalar candidate on Delta_2 and search Delta_3. | numpy, scipy |
| Frontier4-followup-2026-11-25-check3_operator.py | Python | Frontier 4 follow-up — D_3 scalar functions of rho, and diagonal operator-valued maps (evidence only, not proofs). | numpy, scipy |
| Frontier4-followup-2026-11-25-check4_witness.py | Python | Frontier 4 follow-up — verification of the new analytic claims (25 Nov 2026). | numpy, scipy |
| batch3c_check_CORRECTED_2026-11-25.py | Python | Batch 3C check, standalone entry point. | standard library only |
| batch4_check_CORRECTED_2026-11-25.py | Python | Batch 4 (hexagonal supremum) audit — §6.3 function with the 4D assert FIXED. | sympy |
| build_candidates_and_canonical_check.py | Python | (1) Maps vec.json (flat 82-vectors, variable order of stage3a7) into the Sec.14 checker's candidate-JSON schema, values unchanged. | standard library only |
| caseA_enum.py | Python | EXACT enumeration for Case A of the scalar-gap proof (separable phi). | sympy |
| caseB2_enum.py | Python | Re-run of enum_b2 with PL self-check: for each family, D(lam) at the midpoint of each consecutive kink pair must lie exactly on the chord. | numpy, sympy |
| check_canonical_recession_direction.py | Python | Exact check of a candidate recession direction in the canonical 30x82 system. | standard library only |
| check_fixture_optimum_exact.py | Python | Exact rational proof that the canonical fixture optimum is 5/2. | sympy |
| check_strict_positive_lower_bound.py | Python | Exact symbolic verification of the Track B-C strict-positive lower bound. | sympy |
| check_zero_objective_obstruction.py | Python | Exact symbolic obstruction to objective-zero feasibility in canonical Track B-C. | sympy |
| construct_canonical_feasible_point.py | Python | Exact rational feasible-point construction for canonical NQE stationarity + PSD. | sympy |
| containment_genuine.py | Python | Lemma 3, corrected: classify corners by GENUINE activity only. | numpy; local: hexlib |
| corners_groebner.py | Python | Lemma 2: exact (Groebner) enumeration of 3-active corners of B_hex. | sympy |
| embed_test_reconstructed.py | Python | Exact-rational Track B certificate checker, reconstructed from available specification. | sympy |
| general_coefficient_bounds_exact.py | Python | Exact rational comparison of generalized Track B-C bounds. | sympy; local: construct_canonical_feasible_point |
| hex_localizer_exact.py | Python | Order-2 localizer certificate for T+ = L+ - f (f=p^2-q^2) over Q(sqrt2): T+ = v^T G0 v + p v^T G1 v + q v^T G2 v + (1-p-q) v^T G3 v, v=(1,p,q). | numpy, scipy; local: q2 |
| hexlib.py | Python | Hex supremum: M_hex, M_cube, and W_max via LP over finite support on Delta2. | numpy, scipy |
| lemma23_checks.py | Python | Lemma 2/3 final checks: (a) orbit partition of the 24 non-base/HII/Hstar corners: each orbit contains one of the 4 range-verified representatives. | numpy, sympy; local: hexlib |
| nqe_anchor_V_exact.py | Python | Exact certificate: W(1,0,-1) = C/2, C = 12-8*sqrt2, for f(p,q)=p^2+2pq on the 2-simplex. | standard library only |
| nqe_canonical_constructors.py | Python | NQE Canonical Rank-One Constructors and Affine Circuits Exact rational arithmetic over Q (SymPy). | sympy |
| nqe_face_x1_check.py | Python | NQE Claim B, face x=1 -- exact certificate CHECKER (stand-alone; python3 stdlib only, Fractions, no floats). | standard library only |
| nqe_s51_closure_verify.py | Python | NQE Section 51 -- exact verification that inf J = 25/64 for the sign-variant targets, under the Section 51 canonical specification. | standard library only |
| nqe_section53_exact_geometry_reconstruction.py | Python | Clean-room exact geometry primitives for NQE Section 53 reconstruction. | dataclasses, typing |
| pair_exact_all.py | Python | Lemma 3, exact pair minima (all pairs). | numpy, sympy |
| q2.py | Python | Defines class Q2 for exact arithmetic in Q(sqrt 2) using fractions (from the code; no docstring). | standard library only |
| r2_reference_integrity_audit.py | Python | Fail-closed Stage 3A.7 R2 reference-integrity audit. | sympy |
| ridge_range_verify2.py | Python | Lemma 1: rigorous sign verification of the remaining unfactored numerators via exact real-root isolation (sympy Poly.real_roots), plus E2 denominator. | sympy |
| rref_compare_stage3a7.py | Python | Exact-rational RREF comparison at H*=(-1,-1,1), kappa=1. | sympy |
| run_batch55c.py | Python | Builds a monomial basis of total degree <= 3 in four variables with SymPy and loads further modules by path (from the code; no docstring). | sympy |
| track_b_descent.py | Python | Track B Quadratic-Prefilter Coordinate Descent (v0.1) NQE Stage 3A — 32-dimensional reduced chart Strategy: - Start from a feasible seed (default: origin). | sympy, track_b_verifier |
| track_b_search.py | Python | Track B Controlled Search Driver (v0.1) NQE Stage 3A — 32-dimensional reduced chart Staged low-denominator lattice search that feeds candidates into track_b_verifier.verify_candidate. | sympy, track_b_verifier |
| track_b_verifier_CORRECTED_2026-11-25.py | Python | Track B Exact-Arithmetic Verification Harness — CORRECTED NQE Stage 3A — 32-dimensional reduced affine chart File: track_b_verifier_CORRECTED_2026-11-25.py Date: 25 November 2026 BASE: track_b_verifier.py v1.1 (Drive id  | sympy, typing |
| verify_circuit_cut_exact.py | Python | Exact-rational checks for the Section 51 circuit and its affine adjustment. | standard library only |
| verify_duality.py | Python | Verification V1 (25 Nov 2026): duality counterexample, independent checks. | numpy, scipy, sympy |
| verify_edge_family.py | Python | Edge family H_z=(x,y,z)=(1,-1,z), f_z = p^2 - z pq - q^2. | standard library only; local: q2 |
| verify_hex_witness.py | Python | Claim A (W(p^2-q^2)=6-4sqrt2): exact verification in Q(sqrt2). | standard library only; local: q2 |
| verify_nqe_core.py | Python | NQE Canonical Core Verification (one-command target) Exact-rational audit of Section 51.5 circuits + rank-one bases. | sympy |
| verify_nqe_section51_5_exact.py | Python | Independent exact-rational audit of explicit Section 51.5 identities only. | docx, pypdf, sympy, zipfile |
| verify_stationarity_exact.py | Python | Exact-rational canonical stationarity checker for NQE witnesses. | standard library only |
| verify_theorem_8_6.py | Python | Independent SymPy verification of NQE Theorem 8.6 (Standalone Paper §8.6) and Dossier §N18 — the exact analytic SIC-POVM simplex proof claiming C_2 <= 4 and C_3 <= 9, narrowing the d = 3 operator gap C_3^{op,1} from 16.7 | heapq, sympy |
| audit_scripts_v4.61.10/ansatz_solve.py | Python | Ansatz: T = (s0+s1 p+s2 q)^2 + p(a0+l)^2 + q(b0+l)^2 + r(c0+l)^2, l=alpha p+beta q, r=1-p-q. | numpy, scipy |
| audit_scripts_v4.61.10/check_arrays.py | Python | Exact check of externally supplied 82-element rational vectors against stage3a7 RREF, Z20+cascade zeros, 168 minors, objective. | standard library only |
| audit_scripts_v4.61.10/cube_audit.py | Python | Independent audit of the cube-normalized theorem. | numpy, scipy |
| audit_scripts_v4.61.10/dual_cert_check.py | Python | Exact check of the elementary dual certificate for f = -p^2 - pq + q^2 (master §7.5.4): W(H*) <= 25/64. | standard library only |
| audit_scripts_v4.61.10/embed_certII.py | Python | Runs embed_test.py's exact verification with the P-side blocks replaced by Certificate II (rank-2 S1P,S2P,S3P; S0P rank 1 = (1/8)(2p+q-1)^2). | standard library only |
| audit_scripts_v4.61.10/embed_test.py | Python | Exact-rational check of P-side and Q-side certificate blocks (from code comments; no docstring). | numpy |
| audit_scripts_v4.61.10/hex_probe.py | Python | Brute-force check of M_hex against dense sampling of the hexagon, using numpy and scipy (from code comment; no docstring). | numpy, scipy |
| audit_scripts_v4.61.10/kfeas_check.py | Python | Exact-rational check that reads a file given on the command line (from the code; no docstring). | standard library only |
| audit_scripts_v4.61.10/rref_audit.py | Python | Exact-rational check of an RREF (reduced row echelon form) read from a file given on the command line (from code comments; no docstring). | standard library only |
| audit_scripts_v4.61.10/verify_P_exact.py | Python | Exact check that all principal minors of the P-side matrices are >= 0, for f = -p^2 - pq + q^2 (from the code; no docstring). | standard library only |
| audit_scripts_v4.61.10/verify_Q_exact.py | Python | Exact-rational check involving f = -p^2 - pq + q^2 and a linear function Lm (from the code; no docstring). | standard library only |

Third-party Python packages imported: numpy, scipy, sympy, python-docx (docx), pypdf.

See SOURCES.md for the Drive file ID of each file.
