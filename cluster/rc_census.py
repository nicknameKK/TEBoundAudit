"""Independent census of original gene IDs, before TE proximity or projection."""
from collections import Counter
import gzip
from pathlib import Path
import sys
from urllib.parse import unquote
from teboundaudit.common import table, dump, digest, readtsv


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def main(gff,targets):
    out=Path("census")
    out.mkdir()
    source="39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903"
    require(digest(gff)==source,"GFF lock")
    counts,identity=Counter(),{}
    with gzip.open(gff,"rt") as f:
        for lineno,line in enumerate(f,1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line[0]=="#":
                continue
            cols=line.rstrip("\n").split("\t")
            if "gene" not in cols[2].lower():
                continue
            attrs={k:unquote(v) for k,v in (item.split("=",1) for item in cols[8].split(";") if "=" in item)}
            name=attrs.get("ID","")
            kind=attrs.get("biotype",attrs.get("gene_biotype","."))
            seq=cols[0]
            counts[seq,cols[2],kind]+=1
            if cols[2]=="gene":
                require(name and name not in identity,"unidentified or duplicate gene")
                identity[name]=(seq,kind,lineno)
    table(out/"biotypes.tsv",[dict(seqid=k[0],feature=k[1],biotype=k[2],records=v)
                               for k,v in sorted(counts.items())])
    records=[]
    for n,run in enumerate(targets,1):
        seq=str(n)
        work=run/"work/scan"
        manifest={k:v for v,k in (s.split("  ",1) for s in (work/"SHA256SUMS.txt").read_text().splitlines())}
        for file in ("events.tsv","excluded.tsv"):
            require(digest(work/file)==manifest[file],"changed scan "+seq)
        import json
        ids=[g for row in readtsv(work/"events.tsv") for g in json.loads(row["gene_ids"])]
        excluded=[r["gene_id"] for r in readtsv(work/"excluded.tsv")]
        roster={gene for gene,meta in identity.items() if meta[0]==seq}
        require(roster==set(ids+excluded) and len(roster)==len(ids+excluded),"gene mismatch "+seq)
        records.append(dict(seqid=seq,genes=len(roster),protein_coding=counts[seq,"gene","protein_coding"],
                            other_gene_types=len(roster)-counts[seq,"gene","protein_coding"],
                            parent_genes=len(ids),scan_exclusions=len(excluded),
                            parent_events=sum(1 for r in readtsv(work/"events.tsv")),scan_sha256=manifest["scan.json"]))
    table(out/"initial_gene_accounting.tsv",records)
    nuclear=sum(x["protein_coding"] for x in records)
    all_coding=sum(n for (seq,feature,bio),n in counts.items() if feature=="gene" and bio=="protein_coding")
    result=dict(status="PASS",original_gff=str(gff),input_sha256=source,coding_nuclear=nuclear,
                all_nuclear_gene_features=sum(x["genes"] for x in records),coding_all_sequences=all_coding,
                non_nuclear_coding=all_coding-nuclear,user_estimate=27655,difference=27655-nuclear,
                nuclear_parents=sum(r["parent_events"] for r in records))
    dump(out/"summary.json",result)
    print(result)
    (out/"SHA256SUMS.txt").write_text("".join(digest(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())))


if __name__=="__main__":
    main(Path(sys.argv[1]),[Path(s) for s in sys.argv[2:]])
