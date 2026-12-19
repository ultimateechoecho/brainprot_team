"""Download canonical AlphaFold models, verify sequences, crop domain PDBs, report per-residue pLDDT.
No residue-level deletion within selected constructs. Python standard library only."""
import csv, json, urllib.request, concurrent.futures, pathlib, hashlib, statistics, time
ROOT=pathlib.Path(__file__).resolve().parent
AA=dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),"ARNDCQEGHILKMFPSTWYV"))
def fetch(url):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url,timeout=45) as f:return f.read()
        except Exception:
            if attempt==2:raise
            time.sleep(2**attempt)
def load_model(uid):
    uni=json.loads(fetch(f'https://rest.uniprot.org/uniprotkb/{uid}.json'))
    entries=json.loads(fetch(f'https://alphafold.ebi.ac.uk/api/prediction/{uid}'))
    entry=next(x for x in entries if x.get('uniprotAccession')==uid)
    pdb=fetch(entry['pdbUrl'])
    lines=pdb.decode().splitlines()
    atoms=[l for l in lines if l.startswith('ATOM  ')]
    ca={int(l[22:26]):l for l in atoms if l[12:16].strip()=='CA'}
    seq=''.join(AA[l[17:20]] for _,l in sorted(ca.items()))
    assert seq==uni['sequence']['value'],(uid,'sequence mismatch')
    assert sorted(ca)==list(range(1,len(seq)+1)),(uid,'numbering mismatch')
    assert len({l[21] for l in atoms})==1,(uid,'multiple chains')
    return entry,pdb,atoms,ca,seq
def main():
    with (ROOT/'domain_plan.csv').open() as f: rows=list(csv.DictReader(f))
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        ids=sorted({r['uniprot'] for r in rows})
        models=dict(zip(ids,pool.map(load_model,ids)))
    out=ROOT/'domains';out.mkdir(exist_ok=True)
    result=[];per=[]
    for r in rows:
        uid=r['uniprot'];a,b=int(r['start']),int(r['end'])
        entry,pdb,atoms,ca,seq=models[uid]
        assert 1<=a<=b<=len(seq)
        selected=[l for l in atoms if a<=int(l[22:26])<=b]
        scores=[float(ca[i][60:66]) for i in range(a,b+1)]
        name=f"{r['protein']}_{r['domain']}_{a}-{b}.pdb"
        output=out/name
        output.write_text(f"REMARK   1 ALPHAFOLD {uid} RESIDUES {a}-{b}; ORIGINAL NUMBERING\n"+'\n'.join(selected)+'\nTER\nEND\n')
        assert len([l for l in output.read_text().splitlines() if l.startswith('ATOM  ') and l[12:16].strip()=='CA'])==b-a+1
        result.append(dict(r,full_length=len(seq),n_residues=len(scores),mean_plddt=round(statistics.mean(scores),2),min_plddt=min(scores),pct_ge70=round(100*sum(x>=70 for x in scores)/len(scores),1),low_count=sum(x<70 for x in scores),source_pdb=entry['pdbUrl'],source_sha256=hashlib.sha256(pdb).hexdigest(),file=name))
        for i,p in enumerate(scores,a):per.append(dict(protein=r['protein'],domain=r['domain'],uniprot=uid,residue=i,aa=seq[i-1],plddt=p))
    for name,data in [('domain_confidence.csv',result),('per_residue_confidence.csv',per)]:
        with (ROOT/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    for r in result:print(r['protein'],r['domain'],r['start'],r['end'],r['mean_plddt'],r['pct_ge70'])
if __name__=='__main__':main()
