"""Command-line entry point."""
import argparse
import sys
from . import __version__
from .common import DATA, Stage


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["score"]:
        from .score import main as score
        if "--config" not in argv:
            argv += ["--config",str(DATA/"config/defaults.toml")]
        return score(argv[1:])
    p = argparse.ArgumentParser(prog="teboundaudit", description="Read-only TE boundary audit")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subs = p.add_subparsers(required=True,dest="command")
    subs.add_parser("score",help="Independent benchmark scoring")
    for name,arguments in [("scan-loci",("fasta","genes","te","species","assembly","sample")),
                           ("project",("scan","proteins","provenance")),
                           ("refine",("scan","project")),
                           ("audit-evidence",("scan","project")),("triage",("evidence",))]:
        sub = subs.add_parser(name)
        sub.add_argument("--out",required=True)
        sub.add_argument("--config",default=str(DATA/"config/defaults.toml"))
        for k in arguments:
            sub.add_argument("--"+k,required=True)
        if name=="scan-loci":
            sub.add_argument("--seqid", help="Restrict scanning to this exact reference sequence")
        if name=="refine":
            sub.add_argument("--reproject",action="store_true",
                             help="Reproject isolated child windows with off-locus competition")
            sub.add_argument("--proteins")
            sub.add_argument("--provenance")
            sub.add_argument("--miniprot",default="miniprot")
            sub.add_argument("--threads",type=int,default=12)
        if name=="project":
            sub.add_argument("--shard-count", type=int, default=1)
            sub.add_argument("--shard-index", type=int, default=0, help="Zero-based round-robin partition")
            sub.add_argument("--recheck-empty", action="store_true",
                             help="Check single-gene no-hit calls against an isolated core if neighbors compete")
            sub.add_argument("--miniprot",default="miniprot")
            sub.add_argument("--threads",type=int)
        if name in ("audit-evidence","triage"):
            sub.add_argument("--libraries", help="TSV sample, bam, library_strand. Use each library once.")
        if name=="audit-evidence":
            sub.add_argument("--workers", type=int,default=1)
            sub.add_argument("--library-strand",choices=["unstranded","fr-firststrand","fr-secondstrand"])
            for opt in ("sj","bam","full","domains"):
                sub.add_argument("--"+opt,action="append",default=[],metavar="[SAMPLE=]FILE")
    args = p.parse_args(argv)
    from .loci import scan
    from .projection import project
    from .features import evidence
    from .triage import triage
    from .refine import refine
    st = Stage(args)
    try:
        {"scan-loci":scan,"project":project,"refine":refine,"audit-evidence":evidence,"triage":triage}[args.command](args,st)
        st.params["status"] = "SUCCESS"
        st.finish()
    except Exception as exc:
        st.params.update(status="FAILED",error=repr(exc))
        st.log("failed")
        raise
    return 0


if __name__ == "__main__":
    sys.exit(main())
