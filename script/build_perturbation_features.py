"""Build auditable, outcome-independent chemical representations from local maps."""
from pathlib import Path
import json
import re
import sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.append(str(ROOT/'tmp/rna24_deps'))
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

BASE=ROOT/'data/perturbation-baselines-2026-11-20'

def key(s):
    return re.sub(r'[^a-z0-9+]', '',str(s).lower())

def label_aliases(s):
    # Only aliases literally declared in the experimental label, no fuzzy matching.
    values=[s.strip()]
    if '(' in s and not s.startswith('('):values.append(s.split('(')[0].strip())
    for group in re.findall(r'\(([^()]*)\)',s):
        values.extend(a.strip() for a in group.split(',') if len(a.strip())>2)
    return list(dict.fromkeys(key(v) for v in values if v))

def structure_lookup():
    tahoe=pd.read_csv(ROOT/'reports/2026-10-22_tahoe-ptds-alignment/results/tahoe_drug_structure_map.csv')
    cmap=pd.read_csv(ROOT/'results/unipert-g2cp_ptds/results/cmap_compound_structure_map.csv')
    names=pd.read_csv(ROOT/'results/unipert-g2cp_ptds/results/rna_obs_inventory.csv',usecols=['cmap_name','pert_id']).drop_duplicates()
    cmap=names.merge(cmap,on='pert_id',how='inner')
    rows=[]
    for d,namecol,source in [(tahoe,'drug','Tahoe_local_structure_map'),(cmap,'cmap_name','LINCS_local_name_structure_join')]:
        for _,r in d.dropna(subset=['canonical_smiles']).iterrows():
            rows.append(dict(name=str(r[namecol]),smiles=r.canonical_smiles,source=source))
    lookup={}
    for row in rows:lookup.setdefault(key(row['name']),[]).append(row)
    return lookup

def build(cohort):
    path=BASE/cohort
    samples=pd.read_csv(path/'samples.csv')
    lookup=structure_lookup()
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=1024)
    records=[];fps=[]
    for drug in sorted(samples.drug.unique()):
        hits=[]
        for alias in label_aliases(drug):hits.extend(lookup.get(alias,[]))
        if cohort=='task1':
            own=[h for h in hits if h['source']=='Tahoe_local_structure_map' and key(h['name'])==key(drug)]
            if own:hits=own
        molecules={}
        for hit in hits:
            mol=Chem.MolFromSmiles(hit['smiles'])
            if mol is None:continue
            # Parent-like largest molecular fragment; record this explicitly.
            fragments=Chem.GetMolFrags(mol,asMols=True,sanitizeFrags=True)
            mol=max(fragments,key=lambda m:m.GetNumHeavyAtoms())
            smiles=Chem.MolToSmiles(mol,isomericSmiles=True)
            molecules.setdefault(smiles,(mol,hit))
        # Prefer exact full experimental name over declared aliases if unique.
        exact={s:v for s,v in molecules.items() if key(v[1]['name'])==key(drug)}
        if len(exact)==1:molecules=exact
        if len(molecules)!=1:
            records.append(dict(drug=drug,status='unresolved' if not molecules else 'ambiguous',n_candidate_structures=len(molecules)))
            continue
        smiles,(mol,hit)=next(iter(molecules.items()))
        fp=np.zeros(1024,dtype=np.float32)
        DataStructs.ConvertToNumpyArray(gen.GetFingerprint(mol),fp)
        # Full chemical InChIKey groups equivalent labels across the split.
        chemical_id=Chem.MolToInchiKey(mol)
        records.append(dict(drug=drug,status='resolved',n_candidate_structures=1,
            source_name=hit['name'],source=hit['source'],smiles=smiles,chemical_id=chemical_id,feature_row=len(fps)))
        fps.append(fp)
    audit=pd.DataFrame(records)
    audit.to_csv(path/'chemical_features_audit.csv',index=False)
    good=audit[audit.status.eq('resolved')]
    np.savez_compressed(path/'drug_features.npz',drug_names=good.drug.to_numpy(dtype=str),
        chemical_ids=good.chemical_id.to_numpy(dtype=str),features=np.asarray(fps,dtype=np.float32))
    print(cohort,len(good),'/',len(audit),'drug structures resolved',flush=True)
    print(audit.loc[~audit.status.eq('resolved'),['drug','status']].to_string(index=False),flush=True)

if __name__=='__main__':
    for cohort in sys.argv[1:]:build(cohort)
