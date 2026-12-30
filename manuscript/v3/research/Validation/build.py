from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
import pandas as pd
from pathlib import Path
base=Path(__file__).resolve().parent
papers=pd.read_csv(base/'screening_log.csv').set_index('pmc')
rows=[]
def add(p,t,code,s,v,group):
 r=papers.loc['PMC'+str(p)]
 m=Chem.MolFromSmiles(s)
 assert m
 rows.append([group+'_'+str(code),r.doi,r.pmid,s,t,code,v,CalcMolFormula(m),group])
for seq,v in zip(['CVL','CSF','CSN'],[261.79,136.04,177.74]):
 add(11677486,3,seq,Chem.MolToSmiles(Chem.MolFromSequence(seq)),v,'strict')
values=[28.9,73.2,128.3,15.2,22.6,21.7,2.6,9,8.9,1.5,4.5,16.4,39.6,29.9,31.7,34.4,4.6,5.5,35.1,18.2,3.5,9.8,14.9,16.7,17.5,9.5,33.7,7.4,21.8,23.2,7.6,66.4,35.7,43.9,82.4]
def phen(pos,x):
 return 'c1'+''.join('c'+('('+x+')' if str(i) in pos else '') for i in range(2,7))+'1'
rings={2:'c1ccccc1',3:'c1ccc(-c2ccccc2)cc1'}
for x,idx in zip(['F','Cl','Br','C','C(F)(F)F','OC','[N+](=O)[O-]','N'],[[4,5,6,25],[7,8,9,10],[11,12,13,26],[14,15,16,27],[17,18,19,20],[21,22,23,24],[28,29,30,31],[32,33,34,35]]):
 for i,pos in zip(idx,['2','3','4','24']): rings[i]=phen(pos,x)
for i,v in enumerate(values,1):
 add(9828493,1,i,'Oc1ccc(N2CCNCC2)cc1' if i==1 else 'Oc1ccc(N2CCN(C(=O)'+rings[i]+')CC2)cc1',v,'substrate_pending')
for code,pos,x,v in zip('aefghijklmnop','0444442344444',['','Cl','Br','F','OC','N','C','C','C','Cl','Br','F','OC'],[20.59,6.073,6.701,8.240,5.559,16.310,17.260,13.810,3.289,10.170,12.360,11.980,3.832]):
 add(12041489,1,'6'+code,'O=c1cc(Cn2cc(CSc3nnc(NC(=O)'+('C' if code>='j' else '')+phen(pos,x)+')s3)nn2)occ1O',v,'species_pending')
df=pd.DataFrame(rows,columns='blind_id doi pmid smiles table compound IC50_uM formula group'.split())
assert len(df)==51
df.to_csv(base/'observations.csv',index=False)
df.iloc[:,:4].to_csv(base/'structures.csv',index=False)
