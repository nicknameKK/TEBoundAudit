"""Exercise the reporting code in an isolated single-chromosome preflight."""
from pathlib import Path
import sys
import tempfile
import csv
import json
import a5_merge as m
import a5_themes as t
import a5_recount as rc

root = Path(sys.argv[1]).resolve()
source = Path(sys.argv[2]).resolve()
with tempfile.TemporaryDirectory(dir=root,prefix=".smoke-") as temp:
    w = Path(temp)
    (w/"Chr1").symlink_to(root/"Chr1",target_is_directory=True)
    (w/"strand").symlink_to(root/"strand",target_is_directory=True)
    census = m.gene_census(source)
    assert set(census)==set(m.CHROMS)
    with (root/("gene_census."+sys.argv[3]+".tsv")).open("x") as f:
        print("seqid","gene_count",sep="\t",file=f)
        for c in (*m.CHROMS,"ALL"):
            n=len(census[c]) if c!="ALL" else sum(map(len,census.values()))
            print(c,n,sep="\t",file=f)
            print("CENSUS",c,n)
    gff = w/"one.gff3"
    with gff.open("w") as f, source.open() as original:
        for line in original:
            if line.startswith("Chr1\t"):
                f.write(line)
    t.CHROMS = m.CHROMS = rc.CHROMS = ("Chr1",)
    a=m.merge(w,gff)
    assert a["observed_genes"]==3879
    b=t.run(w)
    assert b["genuine"]["all"]["events"]==20
    print("Chr1 single-chromosome preflight only",b["baseline"],b["genuine"]["all"])
    sys.argv=[rc.__file__,str(w)]
    rc.main()
    stats=json.loads((w/"genome/recount/summary.json").read_text())
    assert not stats["discrepancies"]
    print("Chr1 post-processing integration checks passed")
