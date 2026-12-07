#!/usr/bin/env python3
"""Recover SF3B1 protein IDs by exact matching aligned sequences to OG FASTA."""
from pathlib import Path
import argparse, csv

def fasta(path):
    records = {}
    header = None
    seq = []
    for line in Path(path).read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not line: continue
        if line.startswith(">"):
            if header is not None: records[header] = "".join(seq)
            header = line[1:].split()[0]
            seq = []
        else: seq.append(line)
    if header is not None: records[header] = "".join(seq)
    return records

def norm(s):
    return s.replace("-", "").replace(".", "").replace("*", "").upper()

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--orthogroup-fasta", type=Path, required=True)
    p.add_argument("--aligned-fasta", type=Path, default=Path(__file__).resolve().parent/"figure6_inputs"/"SF3B1_species_aligned_full.faa")
    p.add_argument("--context", type=Path, default=Path(__file__).resolve().parent/"figure6_inputs"/"SF3B1_L1066I_species_local_context.tsv")
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent/"Figure6_species_protein_id_map.tsv")
    a=p.parse_args()
    raw=fasta(a.orthogroup_fasta)
    aligned=fasta(a.aligned_fasta)
    with a.context.open(encoding="utf-8-sig", newline="") as f:
        context={r["Species"]:r for r in csv.DictReader(f,delimiter="\t")}
    # These prefixes distinguish identical protein sequences carried by distinct species.
    disambiguating_prefix={"EgG1":"G1_", "EgG3":"G3_", "Scur":"SCUR", "Sgui":"SGUI", "Smat":"SMTH"}
    raw_norm={h:norm(s) for h,s in raw.items()}
    out=[]; errors=[]
    for species, row in context.items():
        if species not in aligned:
            errors.append(f"{species}: absent from alignment")
            continue
        seq=norm(aligned[species])
        candidates=[h for h,s in raw_norm.items() if s==seq]
        if len(candidates)>1:
            prefix=disambiguating_prefix.get(species, species+"_")
            narrowed=[h for h in candidates if h.startswith(prefix)]
            if len(narrowed)==1: candidates=narrowed
        if len(candidates)!=1:
            errors.append(f"{species}: expected one exact match, found {len(candidates)} ({','.join(candidates)})")
            protein=""
            status="NO_UNIQUE_EXACT_MATCH"
        else:
            protein=candidates[0]
            status="EXACT_SEQUENCE_MATCH"
        out.append({"Species":species,"Protein_ID":protein,"Match_status":status,"Sequence_length_aa":len(seq),"Residue_1066":row["Residue"],"Site_callable":row["Site_callable"]})
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["Species","Protein_ID","Match_status","Sequence_length_aa","Residue_1066","Site_callable"],delimiter="\t")
        w.writeheader(); w.writerows(out)
    print(f"Orthogroup sequences: {len(raw)}; aligned species records: {len(aligned)}; mapped species: {sum(r['Match_status']=='EXACT_SEQUENCE_MATCH' for r in out)}/{len(out)}")
    print(f"Map: {a.out}")
    if errors:
        for e in errors: print("ERROR:",e)
        raise SystemExit(2)

if __name__=="__main__": main()
