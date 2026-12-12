"""Independent Chr1 membership and transition audit for the a3 comparison."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
from urllib.parse import unquote


def _check(ok, message):
    if not ok:
        raise ValueError("Chr1 membership: "+message)


def _digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def _rows(path):
    # A repeat-rich parent can have many serialized query anchors in one field.
    previous = csv.field_size_limit()
    try:
        csv.field_size_limit(max(previous,64 << 20))
        with path.open(encoding="utf8",newline="") as f:
            yield from csv.DictReader(f,delimiter="\t")
    finally:
        csv.field_size_limit(previous)


def _table(path,rows):
    with path.open("x",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _reference(scan):
    opts = json.loads((scan/"PARAMETERS.json").read_text(encoding="utf8"))["options"]
    _check(opts["seqid"] == "Chr1","unexpected reference chromosome")
    manifest = {row["path"]:row for row in _rows(scan/"INPUT_MANIFEST.tsv")}
    source = Path(opts["genes"])
    gff_sha = _digest(source)
    _check(gff_sha == manifest[str(source)]["sha256"],"source GFF3 checksum mismatch")
    genes = {}
    with source.open(encoding="utf8") as f:
        for line in f:
            if not line.startswith("Chr1\t"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if fields[2] != "gene":
                continue
            attrs = dict(item.split("=",1) for item in fields[8].split(";") if "=" in item)
            gene = unquote(attrs["ID"])
            _check(gene and gene not in genes,"duplicate or empty GFF3 gene "+gene)
            genes[gene] = (int(fields[3])-1,int(fields[4]),fields[6])
    return genes,manifest[opts["fasta"]]["sha256"],gff_sha


def _canonical(ref,genes,ids):
    members = [[gid,*genes[gid][:2]] for gid in ids]
    strand = genes[ids[0]][2]
    payload = json.dumps([ref,"Chr1",strand,members],separators=(",",":")).encode()
    return "E"+hashlib.sha256(payload).hexdigest()[:24]


def _owners(path,genes,ref):
    rows,owner = {},{}
    for row in _rows(path):
        eid = row["event_id"]
        members = json.loads(row["gene_ids"])
        _check(isinstance(members,list) and members and eid not in rows,f"invalid row {path} {eid}")
        _check(row["seqid"] == "Chr1" and row["strand"] in "+-",f"invalid chromosome or strand {eid}")
        for gid in members:
            _check(gid in genes and gid not in owner,f"{path}: missing or multiply assigned {gid}")
            _check(genes[gid][2] == row["strand"],f"strand mismatch {eid}/{gid}")
            owner[gid] = eid
        _check(members == sorted(members,key=genes.get,reverse=row["strand"]=="-"),
               f"incorrect transcription order at {eid}")
        _check(min(genes[g][0] for g in members) == int(row["start0"])
               and max(genes[g][1] for g in members) == int(row["end0"]),f"span mismatch {eid}")
        _check(_canonical(ref,genes,members) == eid,f"event identity mismatch {eid}")
        rows[eid] = dict(row,members=members)
    return rows,owner


def _models(path,owner):
    seen = set()
    for row in _rows(path):
        gid,tid = row["gene_id"],row["transcript_id"]
        _check(owner.get(gid) == row["event_id"] and (gid,tid) not in seen,
               f"inconsistent model assignment {gid}/{tid}")
        seen.add((gid,tid))
    _check({g for g,t in seen} == set(owner),"missing model records")
    return seen


def _transitions(records,left,right):
    counts = defaultdict(Counter)
    for r in records:
        counts[r[left]][r[right]] += 1
    return {old:dict(sorted(new.items())) for old,new in sorted(counts.items())}


def ownership(pilot: Path, out: Path) -> dict:
    """Check both event partitions against the original GFF3 before reporting."""
    pilot,out = Path(pilot),Path(out)
    scan,refined = pilot/"scan",Path("refined")
    genes,ref,gff_sha = _reference(scan)
    original,prev = _owners(scan/"events.tsv",genes,ref)
    final,curr = _owners(refined/"events.tsv",genes,ref)
    original_audit,o = _owners(pilot/"result/audit.tsv",genes,ref)
    A,a = _owners(Path("A/result/audit.tsv"),genes,ref)
    B,b = _owners(Path("B/result/audit.tsv"),genes,ref)
    lineage,l = _owners(refined/"lineage.tsv",genes,ref)
    _check(prev == o,"original scan and original audit differ")
    _check(curr == a == b == l,"refined scan, lineage, A and B differ")
    _check(set(prev) == set(curr),"candidate genes lost or added")
    _check(_models(scan/"models.tsv",prev) == _models(refined/"models.tsv",curr),
           "transcript roster changed")
    for name in ("excluded.tsv","rejected_models.tsv"):
        _check(_digest(scan/name) == _digest(refined/name),name+" changed")
    _check(not list(_rows(scan/"rejected_models.tsv")),"nonempty rejected model table requires review")
    outside = set()
    for row in _rows(scan/"excluded.tsv"):
        gid = row["gene_id"]
        _check(row["reason"] == "outside_te_window" and gid not in outside and gid not in curr,
               f"unexpected exclusion or duplicate scope {gid}")
        outside.add(gid)
    _check(set(genes) == set(curr) | outside,"candidate and excluded genes do not cover the chromosome")

    expected = {(eid,x,y) for eid,row in original.items()
                for x,y in zip(row["members"],row["members"][1:])}
    retained = {(eid,x,y) for eid,row in final.items()
                for x,y in zip(row["members"],row["members"][1:])}
    edge_counts,reasons = Counter(),Counter()
    for edge in _rows(refined/"edges.tsv"):
        pid,x,y = edge["parent_event_id"],edge["left_gene_id"],edge["right_gene_id"]
        _check((pid,x,y) in expected,f"extra or duplicate edge {x}/{y}")
        expected.remove((pid,x,y))
        keep = json.loads(edge["keep"])
        _check(type(keep) is bool and keep == (curr[x] == curr[y]),f"bad cut {x}/{y}")
        _check(keep == bool(json.loads(edge["shared_refs"]) or json.loads(edge["bridge_hit_ids"])),
               f"edge evidence mismatch {x}/{y}")
        _check(edge["left_event_id"] == curr[x] and edge["right_event_id"] == curr[y],
               f"edge ownership mismatch {x}/{y}")
        if keep:
            _check((curr[x],x,y) in retained,f"nonadjacent retained edge {x}/{y}")
            retained.remove((curr[x],x,y))
        edge_counts[keep] += 1
        reasons[edge["reason"]] += 1
    _check(not expected and not retained,"unreconciled original or refined edges")
    _check(len(original)+edge_counts[False] == len(final) and
           len(final)+edge_counts[True] == len(prev),"component count identity failed")

    child_counts = Counter(r["parent_event_id"] for r in lineage.values())
    _check(set(child_counts) == set(original),"incomplete lineage roots")
    event_rows = []
    for eid,r in final.items():
        p = lineage[eid]["parent_event_id"]
        _check({prev[g] for g in r["members"]} == {p} and
               json.loads(lineage[eid]["parent_gene_ids"]) == original[p]["members"],
               f"invalid root for {eid}")
        event_rows.append(dict(event_id=eid,orig_event_id=p,seqid=r["seqid"],strand=r["strand"],
                               start0=r["start0"],end0=r["end0"],gene_ids=r["gene_ids"],
                               orig_size=len(original[p]["members"]),size=len(r["members"]),
                               children=child_counts[p],local_repeat_state=lineage[eid]["local_repeat_state"],
                               orig_label=original_audit[p]["label"],orig_reason=original_audit[p]["reason_code"],
                               A_label=A[eid]["label"],A_reason=A[eid]["reason_code"],
                               B_label=B[eid]["label"],B_reason=B[eid]["reason_code"]))
    records = []
    for gid in sorted(genes,key=genes.get):
        start,end,strand = genes[gid]
        candidate = gid in curr
        pid,eid = prev.get(gid,"."),curr.get(gid,".")
        oid = eid if candidate else _canonical(ref,genes,[gid])
        before = len(original[pid]["members"]) if candidate else 0
        after = len(final[eid]["members"]) if candidate else 0
        transition = ("outside_te_window" if not candidate else "single_to_single" if before == 1
                      else "multi_to_single" if after == 1 else "multi_unchanged" if pid == eid
                      else "multi_to_smaller_multi")
        records.append(dict(gene_id=gid,scope="candidate" if candidate else "outside_te_window",
                            seqid="Chr1",start0=start,end0=end,strand=strand,event_id=oid,
                            orig_event_id=pid,A_event_id=a.get(gid,"."),B_event_id=b.get(gid,"."),
                            orig_size=before if candidate else ".",refined_size=after if candidate else ".",
                            transition=transition,orig_label=original_audit[pid]["label"] if candidate else ".",
                            A_label=A[eid]["label"] if candidate else ".",B_label=B[eid]["label"] if candidate else "."))
    candidates = [r for r in records if r["scope"] == "candidate"]
    _check(len({r["event_id"] for r in records}) == len(final)+len(outside),"nonunique outside-scope IDs")
    kinds = Counter(r["transition"] for r in candidates)
    old_sizes = Counter(len(r["members"]) for r in original.values())
    new_sizes = Counter(len(r["members"]) for r in final.values())
    _check(old_sizes[1]+kinds["multi_to_single"] == new_sizes[1],"inconsistent singleton release count")
    summary = dict(total_genes=len(genes),candidate_genes=len(curr),outside_genes=len(outside),
                   original_events=len(original),refined_events=len(final),
                   original_singletons=old_sizes[1],refined_singletons=new_sizes[1],
                   original_multi=len(original)-old_sizes[1],refined_multi=len(final)-new_sizes[1],
                   original_multi_genes=len(prev)-old_sizes[1],refined_multi_genes=len(curr)-new_sizes[1],
                   released_singletons=kinds["multi_to_single"],split_parents=sum(n>1 for n in child_counts.values()),
                   kept_edges=edge_counts[True],cut_edges=edge_counts[False],edge_reasons=dict(reasons),
                   original_size_counts={str(n):v for n,v in sorted(old_sizes.items())},
                   refined_size_counts={str(n):v for n,v in sorted(new_sizes.items())},
                   membership_transitions=dict(kinds),
                   gene_transitions={x+"_to_"+y:_transitions(candidates,x+"_label",y+"_label")
                                     for x,y in (("orig","A"),("orig","B"),("A","B"))},
                   genome_sha256=ref,gff_sha256=gff_sha,
                   checks=dict(chromosome_partition=True,unique_per_gene=True,models_unchanged=True,
                               canonical_event_ids=True,complete_lineage=True,edges_reconciled=True,
                               A_B_same_membership=True,outside_excluded_from_AB=True))
    out.mkdir(exist_ok=True,parents=True)
    _table(out/"gene_ownership.tsv",records)
    _table(out/"events.tsv",event_rows)
    with (out/"ownership.json").open("x",encoding="utf8") as f:
        json.dump(summary,f,sort_keys=True,indent=2)
        f.write("\n")
    return summary
