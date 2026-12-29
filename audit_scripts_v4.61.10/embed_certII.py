"""Runs embed_test.py's exact verification with the P-side blocks replaced by Certificate II
(rank-2 S1P,S2P,S3P; S0P rank 1 = (1/8)(2p+q-1)^2).  Usage: python3 -I embed_certII.py <embed_test.py> <stage3a7_rational_reduction.txt>"""
import sys
from fractions import Fraction as F
src=open(sys.argv[1]).read()
patch="""x=build()
def put3(start,M):
    k=0
    for i in range(3):
        for j in range(i,3): x[start+k]=F(M[i][j]); k+=1
h=F
S0=[[h(1,8),h(-1,4),h(-1,8)],[h(-1,4),h(1,2),h(1,4)],[h(-1,8),h(1,4),h(1,8)]]
x[0],x[1],x[2],x[6],x[7],x[11]=S0[0][0],S0[0][1],S0[0][2],S0[1][1],S0[1][2],S0[2][2]
S1=[[h(1,8),h(-1,4),h(1,4)],[h(-1,4),h(1,2),h(-1,2)],[h(1,4),h(-1,2),h(5,8)]]
S2=[[h(5,8),h(1,2),h(-5,8)],[h(1,2),h(1,2),h(-1,2)],[h(-5,8),h(-1,2),h(5,8)]]
put3(21,S1);put3(27,S2);put3(33,S1)
"""
assert "x=build()" in src
sys.argv=[sys.argv[0],sys.argv[2]]
exec(compile(src.replace("x=build()",patch,1),"embed_test+certII","exec"))
