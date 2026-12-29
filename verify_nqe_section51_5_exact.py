#!/usr/bin/env python3
"""Independent exact-rational audit of explicit Section 51.5 identities only.
This is not an end-to-end verification of the historical NQE archive or its gates.
"""
import json, hashlib, zipfile
from pathlib import Path
import sympy as s
from docx import Document
from pypdf import PdfReader

p, q = s.symbols('p q')
R = s.Rational

def outer(a):
    a = s.Matrix(a)
    return a * a.T

def quad(v, M):
    v = s.Matrix(v)
    return s.expand((v.T * M * v)[0])

results = {}
# Circuit moment cancellation and exact objective cuts.
circuits = [
    ('alpha', [(0,0),(R(1,2),0),(1,0)], [1,-2,1], p**2, R(1,4)),
    ('gamma', [(0,0),(0,R(1,2)),(0,1)], [1,-2,1], q**2, R(1,4)),
    ('alpha_minus_beta_plus_gamma', [(1,0),(R(1,2),R(1,2)),(0,1)], [1,-2,1], p**2-p*q+q**2, R(3,4)),
    ('beta', [(0,0),(R(1,2),0),(0,R(1,2)),(R(1,2),R(1,2))], [1,-1,-1,1], p*q, R(1,8)),
    ('minus_plus_plus', [(0,R(1,2)),(R(3,8),0),(R(3,8),R(5,8)),(1,0)], [5,-4,-4,3], -p**2+p*q+q**2, R(25,64)),
    ('plus_plus_minus', [(0,R(3,8)),(0,1),(R(1,2),0),(R(5,8),R(3,8))], [4,-3,-5,4], p**2+p*q-q**2, R(25,64)),
]
for name, pts, ws, f, expected in circuits:
    moments = [sum(ws), sum(w*x for (x,y),w in zip(pts,ws)), sum(w*y for (x,y),w in zip(pts,ws))]
    assert moments == [0,0,0], (name, moments)
    assert all(x >= 0 and y >= 0 and x+y <= 1 for x,y in pts), name
    weighted = s.expand(sum(w*f.subs({p:x,q:y}) for (x,y),w in zip(pts,ws)))
    cut = 2*abs(weighted)/sum(abs(w) for w in ws)
    assert cut == expected, (name, weighted, cut, expected)
    results[name] = {'moments': [str(x) for x in moments], 'weighted_sum': str(weighted), 'sum_abs_weights': sum(abs(w) for w in ws), 'cut': str(cut), 'pass': True}

v = s.Matrix([1,p,q]); v0 = s.Matrix([1,p,q,p**2,p*q,q**2])
# p^2 basis certificate
PhiP = s.expand(p*quad(v,outer([-1,1,0])) + q*quad(v,outer([0,1,0])) + (1-p-q)*quad(v,outer([0,1,0])))
PhiQ = quad(v0, outer([-R(1,2),1,0,0,0,0]))
assert s.expand(PhiP-(p-p**2)) == 0 and s.expand(PhiQ-(p-R(1,2))**2) == 0
assert s.expand(PhiP + 0 - p - (-p**2)) == 0
assert s.expand(PhiQ - R(1,4) + p - p**2) == 0
assert s.expand(PhiP + PhiQ) == R(1,4)
results['basis_p2'] = {'PhiP':str(PhiP),'PhiQ':str(PhiQ),'stationarity_residuals':['0','0'],'J':'1/4','pass':True}
# q^2 basis certificate
PhiP = s.expand(p*quad(v,outer([0,0,1])) + q*quad(v,outer([-1,0,1])) + (1-p-q)*quad(v,outer([0,0,1])))
PhiQ = quad(v0, outer([-R(1,2),0,1,0,0,0]))
assert s.expand(PhiP-(q-q**2)) == 0 and s.expand(PhiQ-(q-R(1,2))**2) == 0
assert s.expand(PhiP - q - (-q**2)) == 0
assert s.expand(PhiQ - R(1,4) + q - q**2) == 0
assert s.expand(PhiP + PhiQ) == R(1,4)
results['basis_q2'] = {'PhiP':str(PhiP),'PhiQ':str(PhiQ),'stationarity_residuals':['0','0'],'J':'1/4','pass':True}
# pq basis certificate
A=outer([-R(1,2),1,0]); B=outer([0,1,0]); C=outer([-1,1,0])
PhiP=s.expand(p*quad(v,A)+q*quad(v,A)+(1-p-q)*quad(v,B))
PhiQ=s.expand(p*quad(v,C)+q*quad(v,B)+(1-p-q)*quad(v,A))
assert s.expand(PhiP-(-p*q+(p+q)/4)) == 0
assert s.expand(PhiQ-(p*q-(p+q)/4+R(1,4))) == 0
assert s.expand(PhiP - p/4 - q/4 - (-p*q)) == 0
assert s.expand(PhiQ - R(1,4) + p/4 + q/4 - p*q) == 0
assert s.expand(PhiP + PhiQ) == R(1,4)
results['basis_pq'] = {'PhiP':str(PhiP),'PhiQ':str(PhiQ),'stationarity_residuals':['0','0'],'J':'1/4','pass':True}

# Confirm both target archive files contain Section 51.5 and the declared bracket.
base=Path('/mnt/data/files')
docx_path=Path('/mnt/data/NQE_MASTER_ARCHIVE_PROFESSIONAL_CONSOLIDATED_v4.61.8_CANDIDATE_SECTION51_INTEGRATED_REVIEWED_2026-10-20.docx')
pdf_path=Path('/mnt/data/NQE_MASTER_ARCHIVE_PROFESSIONAL_CONSOLIDATED_v4.61.8_CANDIDATE_SECTION51_INTEGRATED_REVIEWED_2026-10-20.pdf')
doc=Document(docx_path)
doc_text='\n'.join(x.text for x in doc.paragraphs)+'\n'+'\n'.join(c.text for t in doc.tables for row in t.rows for c in row.cells)
for term in ['Section 51.5. Explicit Basis-Certificate and Bound Integration Addendum','25/64≤inf J≤3/4','R0 BLOCKED','R1 PARTIAL','R2 NOT PASSED','R3 OPEN / UNVERIFIED','Section 51.6. Release audit and publication boundary']:
    assert term in doc_text, f'missing required archive control/content: {term}'
# Container-level integrity and pairwise PDF content checks.
with zipfile.ZipFile(docx_path) as zf:
    bad_member=zf.testzip()
    assert bad_member is None, f'DOCX ZIP member failed integrity: {bad_member}'
pdf_reader=PdfReader(str(pdf_path))
pdf_text='\n'.join(page.extract_text() or '' for page in pdf_reader.pages)
assert len(pdf_reader.pages) == 172, f'unexpected PDF page count: {len(pdf_reader.pages)}'
for term in ['Section 51.5. Explicit Basis-Certificate and Bound Integration Addendum','Section 51.6. Release audit and publication boundary','25/64','23/64','R0 BLOCKED','R1 PARTIAL','R2 NOT PASSED','R3 OPEN / UNVERIFIED','polynomial sum','Checker SHA-256','controlled research-archive release']:
    assert term in pdf_text, f'missing PDF content: {term}'
assert 'Section 51.5. Explicit Basis-Certificate and Bound Integration Addendum' in doc_text
results['scope']={'archive_docx_section51_5_present':True,'bracket_present':True,'governance_statuses_present':True,'docx_zip_integrity':'PASS','pdf_open_and_text_extraction':'PASS','pdf_pages':len(pdf_reader.pages),'pdf_section51_5_and_51_6_present':True,'important_limitation':'Only explicit Section 51.5 circuit arithmetic and three rank-one basis identities are independently checked here; file integrity and presence of selected release controls are checked, but this is not an end-to-end mathematical audit of the archive or historical provenance.','pass':True}
# Hash final artifacts and this checker after all checks pass.
script=Path(__file__)
results['hashes']={'reviewed_docx_sha256':hashlib.sha256(docx_path.read_bytes()).hexdigest(),'reviewed_pdf_sha256':hashlib.sha256(pdf_path.read_bytes()).hexdigest(),'checker_sha256':hashlib.sha256(script.read_bytes()).hexdigest()}
report={'audit_name':'NQE Section 51.5 exact-rational and release-artifact audit','result':'PASS','checks':results}
out=Path('/mnt/data/NQE_SECTION51_5_EXACT_AUDIT_REPORT.json')
out.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(report,indent=2,ensure_ascii=False))
