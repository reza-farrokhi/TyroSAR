from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
root=Path(__file__).resolve().parent
d=pd.read_csv(root.parent/'Validation/observations.csv')
rows=[]
def add(doi,pmid,s,code,v,group):
 m=Chem.MolFromSmiles(s)
 assert m
 rows.append([group+'_'+code,doi,pmid,s,2,code,v,CalcMolFormula(m),group])
for i,(pos,v) in enumerate(zip(['','6','7','8','67','78'],[4,14,5,5.7,6,4.1]),1):
 s='NC(=S)N/N=C(C)/c1cc2'+''.join('c(O)' if str(j) in pos else 'c' for j in range(5,9))+'c2oc1=O'
 add('10.3390/ijms24021678',36675192,s,'T'+str(i),v,'coumarin_pending')
# Phenoxy carbon is 1. Each tuple gives carbonyl position and additional substituent.
vals=[2.474,4.604,4.546,9.908,1.737,5.961,2.101,4.676,6.895,2.817,1.517,None,4.571,6.818,1.831,4.231,3.029,3.325,2.582,1.363]
extra={'e':(2,'C'),'f':(5,'F'),'h':(4,'C'),'i':(5,'C'),'j':(5,'OC'),'m':(5,'Cl'),'n':(5,'C'),'o':(4,'C'),'p':(5,'Br'),'q':(5,'Cl'),'r':(5,'Br'),'s':(5,'F'),'t':(5,'OC')}
for c,v in zip('abcdefghijklmnopqrst',vals):
 if v is None:continue
 pos=3 if c in 'ab' else 4 if c in 'cde' else 2
 sub={pos:'C(=O)C' if c in 'bdeknoqrst' else 'C=O'}
 if c in extra:
  j,x=extra[c]
  sub[j]=x
 ring='c3'+''.join('c('+sub[j]+')' if j in sub else 'c' for j in range(2,6))+'c3'
 add('10.1038/s41598-025-97075-3',40301405,'O=c1cc(Cn2cc(CO'+ring+')nn2)occ1O','13'+c,v,'triazole13_pending')
d=pd.concat([d,pd.DataFrame(rows,columns=d.columns)],ignore_index=True)
assert len(d)==76
d.to_csv(root/'observations.csv',index=False)
d.iloc[:,:4].to_csv(root/'structures.csv',index=False)
