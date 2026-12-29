#!/usr/bin/env python3
"""Negative-control tests for the fail-closed R0/R1 harness.
These tests exercise rejection only; they do not claim a reviewed model assembled.
"""
import json, subprocess, sys, tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
HARNESS=Path('/mnt/data/nqe_r0r1_harness/nqe_cleanroom_reconstruct.py')
TEMPLATE=Path('/mnt/data/nqe_r0r1_harness/model_spec_template.json')
base=json.loads(TEMPLATE.read_text())
results=[]

def run_case(name, payload=None, raw=None, expected_reason=None):
    with tempfile.TemporaryDirectory() as td:
        td=Path(td); spec=td/'spec.json'; out=td/'out'
        if raw is not None: spec.write_text(raw)
        else: spec.write_text(json.dumps(payload))
        proc=subprocess.run([sys.executable,str(HARNESS),'assemble','--spec',str(spec),'--out-dir',str(out)],capture_output=True,text=True)
        combined=proc.stdout+'\n'+proc.stderr
        ok=proc.returncode==3 and (expected_reason is None or expected_reason in combined)
        results.append({'test':name,'expected_exit_code':3,'actual_exit_code':proc.returncode,'expected_reason':expected_reason,'pass':ok,'output':combined.strip()})

run_case('incomplete_template_blocks',payload=base,expected_reason='BLOCKED_SPEC_NOT_REVIEWED')
rev=dict(base); rev['spec_status']='COMPLETE_REVIEWED'
run_case('unreviewed_or_empty_equations_block',payload=rev,expected_reason='BLOCKED_VARIABLE_DIMENSION')
rref=dict(base); rref['spec_status']='COMPLETE_REVIEWED'; rref['rref_used_for_assembly']=True
run_case('rref_assembly_dependency_blocks',payload=rref,expected_reason='BLOCKED_CIRCULAR_RREF_DEPENDENCY')
run_case('malformed_json_blocks',raw='{"spec_status": ',expected_reason='INPUT_JSON_INVALID')
# Reviewed marker with dimensions still incomplete must not be treated as a valid spec.
partial=dict(base); partial['spec_status']='COMPLETE_REVIEWED'; partial['variables']=['x0']
run_case('wrong_variable_dimension_blocks',payload=partial,expected_reason='BLOCKED_VARIABLE_DIMENSION')
report={'artifact':'NQE R1 canonical negative-control report','status':'PASS' if all(x['pass'] for x in results) else 'FAIL','tests':results,
        'scope':'Fail-closed input rejection only; no valid model assembly, historical provenance, R0 or R2 claim.'}
(ROOT/'results'/'negative_control_report.json').write_text(json.dumps(report,indent=2)+'\n')
with (ROOT/'results'/'negative_control_report.md').open('w') as f:
    f.write('# Negative-control report\n\n**Status: '+report['status']+'**\n\n')
    f.write('Each malformed, incomplete, unreviewed, or prohibited-RREF input was required to exit with code 3.\n\n')
    for x in results: f.write(f"- {'PASS' if x['pass'] else 'FAIL'}: {x['test']} (exit {x['actual_exit_code']}; {x['expected_reason']})\n")
    f.write('\nThis verifies rejection behavior only. It does not verify successful assembly of a reviewed 30x82 model.\n')
print(json.dumps({'status':report['status'],'tests':[{'test':x['test'],'exit':x['actual_exit_code'],'pass':x['pass']} for x in results]},indent=2))
sys.exit(0 if report['status']=='PASS' else 1)
