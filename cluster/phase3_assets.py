"""Small, non-destructive Phase 3 inventory. No web requests, indexing or alignments."""
import argparse
from collections import Counter, defaultdict, deque
import csv
import datetime
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import socket
import shutil
import sys
import time


H = Path.home().resolve()
WORK,REF,BT = H/"workstation", H/"reference_genome", H/"BrassiTrace"
RUNS = WORK/"TEBoundAudit/runs"
P0,P1,P2 = RUNS/"review.Wb7hJeeE",RUNS/"p1.mdARXBWJ/prep",RUNS/"p2.Xh5vAWXU"
AT,BR = "Col-0_TAIR10","Chiifu_v3.1"
EXPECTED = {"CRR589120","CRR589121","CRR589126","CRR589127"}
MOVIES = {"SRR17023434":"m54168_233151_035444","SRR17023435":"m54217_180801_081331"}
LIMITS = dict(directory_entries=6500,per_directory=600,depth=3,walk_seconds=12,
              candidate_paths=160,content_probes=32,probe_bytes=65536,
              metadata_bytes=4<<20,small_input_bytes=16<<20,total_hash_bytes=36<<20)
PINS = {
    P0/"INPUT_MANIFEST.tsv":"76636f3834a8329441bc2743356936787e4b2e9f012f0dfc1103a18bb051933e",
    P0/"RNA_REP1.json":"d2da461a1000597086294eefe27f207bcfb592aa513ccd4a9e14a46da134ea0d",
    P0/"RNA_REP2.json":"334ca82b5252fd678a640a197dcbbe3386b73fbfca1bcbe2e21dcbc4f2080f63",
    P0/"PACBIO_STATUS.json":"e97333fc19ba88418fe9c3d387517d272b291de9e1062016b858d7d0674a689a",
    P0/"SUBREAD_SOURCE.json":"42f3552c66681620983a9984edf53ef5f405061b76157a8455fea69096c41831",
    P2/"assets/REFERENCE_LENGTHS.tsv":"69455f78951e4ea95a0c2895d1fe6ec2f263ad457321afd590e134a530533f25",
    P2/"qualification/gene_gff_checks.tsv":"304f557cc1c2a8942ec214755db027108f7ceb143173a39cfcbb9711d4079588",
    P1/"provenance.json":"8db2422b2e5c3d13ef0a9e695e06599ac104444aad1a6cf6544e0d3df23edeab",
}
TAG = re.compile(r"tair|arabidopsis|thaliana|araport|col[-_]?0|拟南芥|chiifu|brara|brapa|brassica.?rapa|白菜|"
                 r"srr1702343[45]|prjna783071|cra008542|isoseq|iso.seq|flnc|m54(?:168|217)|"
                 r"(?:^|[./_-])(?:at|ath|bra|rna.?seq|clean_host|host_proteins?)(?:$|[./_-])",re.I)
GENERA = {
    "Arabidopsis":r"arabidopsis|thaliana|tair|拟南芥|/at/|col[-_]?0",
    "Brassica":r"brassica|brara|brapa|chiifu|白菜|甘蓝|油菜|(?:^|[./_-])bra(?:$|[./_-])",
    "Raphanus":r"raphanus|radish|萝卜|rg_t2t_reference|(?:^|[./_-])lb(?:$|[./_-])",
    "Capsella":r"capsella|荠菜","Eutrema":r"eutrema","Cardamine":r"cardamine",
}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def write(path,rows,fields):
    with path.open("x",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=fields.split(),delimiter="\t",lineterminator="\n",restval=".")
        w.writeheader()
        w.writerows(rows)


def genera(path):
    return sorted(g for g,pattern in GENERA.items() if re.search(pattern,str(path),re.I))


def classify(path):
    key = str(path).lower()
    name = re.sub(r"\.(?:gz|bgz)$","",path.name.lower())
    marked = bool(TAG.search(key))
    if name.endswith((".faa",".pep",".pep.fa",".protein.fa")) or (
            name.endswith((".fa",".fasta",".fas")) and re.search(r"pep|prot|clean.host|polypeptide",name)):
        return "protein"
    if not marked:
        return None
    if name.endswith((".gff",".gff3",".out",".bed",".gtf",".tsv",".txt")) and re.search(
            r"edta|repeat|transpos|teanno|[./_-]tes?[./_-]|\.fa(?:sta)?\.out|\.out\.gff",key):
        return "TE"
    if re.search(r"flnc|is[o0][._-]?seq|full[._-]?length|subread|srr1702343[45]|m54168|m54217|prjna783071",key):
        if name.endswith((".fastq",".fq",".sra",".bam",".fa",".fasta",".bed",".bed12",".gff3",".gtf")):
            return "long_read"
    if name.endswith("sj.out.tab"):
        return "SJ"
    if name.endswith((".bam",".cram",".fastq",".fq",".sra")):
        return "short_read_or_unspecified"
    return None


class Check:
    def __init__(self):
        self.files,self.scope,self.errors = {},[],[]
        self.hashed = self.probes = 0
        self.ref = defaultdict(dict)
        self.prior = {}
        self.sj,self.hosts,self.finds,self.molecules,self.gaps,self.sources = [],[],[],[],[],[]

    def record(self,p,role,limit=0,expected=None):
        if p in self.files:
            return self.files[p]
        row = self.files[p] = dict(path=p,role=role,status="MISSING",sha256=".",expected_sha256=expected or ".")
        try:
            real = p.resolve(strict=True)
            if not real.is_relative_to(H) or not real.is_file() or (real.is_relative_to(BT) and not p.is_relative_to(BT)):
                raise ValueError("outside permitted scope")
            stat = real.stat()
            row.update(bytes=stat.st_size,mtime_ns=stat.st_mtime_ns,resolved=real,status="STAT_ONLY" if stat.st_size else "EMPTY")
            if 0<stat.st_size<=limit and self.hashed+stat.st_size<=LIMITS["total_hash_bytes"]:
                row["sha256"] = digest(real)
                self.hashed += stat.st_size
                row["status"] = ("HASHED" if not expected else "MATCH" if row["sha256"]==expected else "CHANGED")
                after = real.stat()
                if (stat.st_size,stat.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):
                    row["status"] = "CHANGED"
        except (OSError,ValueError) as exc:
            self.errors.append(dict(path=p,detail=str(exc)))
        return row

    def text(self,p,role="prior_snapshot",expected=None):
        expected = expected or PINS.get(p)
        r = self.record(p,role,LIMITS["metadata_bytes"],expected)
        if r["status"] not in ("MATCH","HASHED"):
            raise ValueError(f"{p} {r['status']}")
        return p.read_text(encoding="utf8",errors="replace")

    def old(self,p):
        return csv.DictReader(io.StringIO(self.text(p)),delimiter="\t")

    def history(self):
        self.prior = {Path(r["path"]):r for r in self.old(P0/"INPUT_MANIFEST.tsv")}
        for r in self.old(P2/"assets/REFERENCE_LENGTHS.tsv"):
            if r["assembly"] in (AT,BR):
                self.ref[r["assembly"]][r["seqid"]] = int(r["length"])
        gff = {Path(r["path"]):r for r in self.old(P2/"qualification/gene_gff_checks.tsv")}
        for p,r in self.prior.items():
            if r["assembly_hint"] not in ("Chiifu_v3.1","Col-0_62","Col-0_63") or r["role"] not in (
                    "genome","genes","protein_unfiltered"):
                continue
            now = self.record(p,r["role"],expected=r["sha256"])
            same = now.get("bytes")==int(r["bytes"]) and now.get("mtime_ns")==int(r["mtime_ns"])
            self.sources.append(dict(assembly=r["assembly_hint"],role=r["role"],path=p,
                unchanged_size_mtime=same,historical_sha256=r["sha256"],
                prior_repeat_source_type=gff.get(p,{}).get("repeat_source_type","."),
                prior_attribute_hints=gff.get(p,{}).get("attribute_hints",".")))

    def check_sj(self):
        libraries = {r["run"]:r for name in ("RNA_REP1.json","RNA_REP2.json")
                     for r in json.loads(self.text(P0/name))["libraries"]}
        index = BT/"work/transcript_validation/chiifu_v3_star_2_7_10b/index"
        dictionary = {}
        try:
            for line in self.text(index/"chrNameLength.txt","STAR_dictionary").splitlines():
                seq,n = line.split()
                if seq in dictionary:
                    raise ValueError("duplicate STAR contig")
                dictionary[seq] = int(n)
        except (ValueError,OSError) as exc:
            dictionary.clear()
            self.errors.append(dict(path=index,detail=str(exc)))
        match = bool(dictionary) and dictionary==self.ref[BR]
        seen = set()
        for p,old in self.prior.items():
            if old["role"]!="star_sj":
                continue
            name,log = p.parent.name,p.with_name("Log.out")
            lib = libraries[name]
            row = dict(sample=name,tissue=lib["tissue"],subset=lib["definition"],pairs=lib["read_pairs"],
                       path=p,index=index,star_dictionary_match=match,status="WITHHOLD")
            self.sj.append(row)
            try:
                text = self.text(log,"STAR_log",self.prior[log]["sha256"])
                row["sample_and_index_in_log"] = str(index) in text and all(f["name"] in text for f in lib["files"])
                r = self.record(p,"SJ",LIMITS["metadata_bytes"],old["sha256"])
                row["checksum"] = r["status"]
                if r["status"]!="MATCH":
                    continue
                count,bad = 0,0
                with p.open(encoding="ascii") as f:
                    for line in f:
                        count += 1
                        x = line.split()
                        if (len(x)!=9 or not all(v.isdigit() for v in x[1:]) or
                                not 1<=int(x[1])<=int(x[2])<=self.ref[BR].get(x[0],0) or
                                x[3] not in ("0","1","2") or int(x[4])>6 or int(x[5])>1):
                            bad += 1
                row.update(rows=count,invalid_vs_chiifu_v31=bad,sha256=r["sha256"],
                           prior_review_copies=sum(v["role"]=="star_sj_review_copy" and v["sha256"]==r["sha256"]
                                                   for v in self.prior.values()))
                if (match and row["sample_and_index_in_log"] and count and not bad and r["sha256"] not in seen
                        and name in EXPECTED and lib["read_pairs"]==750000):
                    seen.add(r["sha256"])
                    row["status"] = "PREFIX_SJ_ONLY"
            except (ValueError,OSError,KeyError) as exc:
                self.errors.append(dict(path=p,detail=str(exc)))
        self.gaps.append(dict(target=BR,asset="STAR_SJ",candidates=len(self.sj),supported=len(seen),
            status="FOUR_PREFIXES" if len(seen)==4 else "INCOMPLETE",
            basis="Distinct SJ hashes, STAR log and contig lengths, full SJ row bounds, 750000 paired-read prefixes. "
                  "No duplicate 5prime copies. Dictionary equality cannot verify reference bases."))

    def pacbio(self):
        state = json.loads(self.text(P0/"PACBIO_STATUS.json"))
        src = json.loads(self.text(P0/"SUBREAD_SOURCE.json"))
        for p,old in self.prior.items():
            if old["role"]!="raw_subread_prefix":
                continue
            name = p.name.split("_")[0]
            record = next(a for a in src["archives"] if a["accession"]==name)
            now = self.record(p,"raw_subread_prefix",expected=old["sha256"])
            self.molecules.append(dict(run=name,path=p,source=state["runs"][name]["submitted_filename"],
                prior_subreads=record["complete_raw_subreads"],prior_flnc_status=state["flnc_status"],
                current_bytes=now.get("bytes","."),status="RAW_PREFIX_NOT_FLNC"))
        for p,old in self.prior.items():
            if p.name=="pacbio_archive_status.json":
                self.record(p,"archive_status",LIMITS["metadata_bytes"],old["sha256"])

    def host(self):
        meta = json.loads(self.text(P1/"provenance.json"))
        p = P1/"clean_host.faa"
        state = self.record(p,"screened_host",LIMITS["small_input_bytes"],meta["clean_sha256"])
        ok = (meta["species"]=="Arabidopsis thaliana" and meta["te_screened"] and state["status"]=="MATCH"
              and meta["source_records"]==meta["kept"]+meta["excluded"])
        evidence = (f"{meta['species']}, {meta['release']}, {meta['method']}, kept={meta['kept']}, "
                    f"excluded={meta['excluded']}, review={meta['domestication_review_records']}, current={state['status']}")
        for target,status in [(AT,"EXCLUDE_SAME_GENUS"),(BR,"CROSS_GENUS_SCREENED" if ok else "WITHHOLD")]:
            self.hosts.append(dict(target=target,path=p,source_genus="Arabidopsis",status=status,basis=evidence))

    def discover(self):
        """Shallow species-specific leads only. No traversal of BrassiTrace, project runs or other large trees."""
        roots = [REF/"At",REF/"白菜",WORK/"changeT2Tgenome/RG_T2T_reference",REF,H,WORK]
        q = deque((p,0) for p in roots)
        seen,found = set(),{}
        budget = LIMITS["directory_entries"]
        end = time.monotonic()+LIMITS["walk_seconds"]
        for p,old in self.prior.items():
            if old["role"]=="protein_unfiltered":
                found[p] = "protein"
        while q:
            folder,depth = q.popleft()
            if folder in seen:
                continue
            seen.add(folder)
            n,skip,before,status = 0,0,len(found),"BOUNDED"
            children = []
            try:
                real = folder.resolve(strict=True)
                if (folder.is_symlink() or real.is_relative_to(BT) or not real.is_relative_to(H)
                        or real.is_relative_to(WORK/"TEBoundAudit")):
                    status = "SKIP"
                elif budget<=0 or time.monotonic()>=end or len(found)>=LIMITS["candidate_paths"]:
                    status = "LIMIT"
                else:
                    with os.scandir(folder) as entries:
                        for ent in entries:
                            if (n>=LIMITS["per_directory"] or budget<=0 or time.monotonic()>=end
                                    or len(found)>=LIMITS["candidate_paths"]):
                                status = "LIMIT"
                                break
                            budget -= 1
                            n += 1
                            path = Path(ent.path)
                            if ent.name.startswith(".") or ent.is_symlink() or path in (BT,WORK/"TEBoundAudit"):
                                skip += 1
                                continue
                            if ent.is_dir(follow_symlinks=False):
                                if depth<LIMITS["depth"] and (folder.is_relative_to(REF) or
                                    (TAG.search(ent.name) if folder in (H,WORK) else TAG.search(str(folder)))):
                                    children.append(path)
                                else:
                                    skip += 1
                            elif ent.is_file(follow_symlinks=False) and (folder not in (H,WORK) or TAG.search(ent.name)):
                                role = classify(path)
                                if role:
                                    found[path] = role
            except OSError as e:
                self.errors.append(dict(path=folder,detail=str(e)))
                status = "ERROR"
            q.extend((child,depth+1) for child in sorted(children))
            self.scope.append(dict(directory=folder,depth=depth,entries=n,skipped=skip,hits=len(found)-before,status=status))
        for p,role in sorted(found.items(),key=lambda x:(x[1]=="protein",x[0])):
            try:
                self.inspect(p,role)
            except (OSError,ValueError,IndexError,KeyError,EOFError) as exc:
                self.errors.append(dict(path=p,detail=str(exc)))

    def annotation(self,path):
        opener = gzip.open if path.suffix in (".gz",".bgz") else open
        with opener(path,"rb") as f:
            lines = f.read(LIMITS["probe_bytes"]).decode("utf8","replace").splitlines()[:150]
        valid = {AT,BR}
        n,bad,features = 0,0,0
        for line in lines:
            if not line or line.startswith(("#","track ")):
                continue
            x = line.split()
            try:
                if re.search(r"\.out(?:\.gz)?$",path.name,re.I):
                    if not x[0].isdigit():
                        continue
                    seq,a,b = x[4],int(x[5]),int(x[6])
                elif ".bed" in path.name.lower():
                    seq,a,b = x[0],int(x[1])+1,int(x[2])
                else:
                    seq,a,b = x[0],int(x[3]),int(x[4])
            except (ValueError,IndexError):
                bad += 1
                continue
            n += 1
            valid = {t for t in valid if 1<=a<=b<=self.ref[t].get(seq,0)}
            features += int(bool(re.search(r"transposable_element|repeatmasker|edta|retrotransposon|"
                                           r"dispersed_repeat|(?:LTR|SINE|LINE|DNA|RC)/",line,re.I)))
        return dict(sampled=n,signals=features,malformed=bad,dictionary_fit=",".join(sorted(valid)) if n and valid else ".")

    def inspect(self,p,role):
        r = self.record(p,role)
        if not r.get("bytes"):
            return
        gen = genera(p)
        if role=="protein":
            for t,g in ((AT,"Arabidopsis"),(BR,"Brassica")):
                if g in gen:
                    state = "EXCLUDE_SAME_GENUS"
                elif len(gen)==1:
                    state = "RAW_REQUIRES_SCREEN"
                else:
                    state = "UNKNOWN_SOURCE"
                self.hosts.append(dict(target=t,path=p,source_genus=",".join(gen) or ".",status=state,
                    basis="Path hint only. Require verified species and release, linked annotation, "
                          "TE keyword and catalytic domain exclusions, representative policy, removal ledger and hash."))
            return
        hint = AT if gen==["Arabidopsis"] else BR if gen==["Brassica"] else "."
        key = str(p).lower()
        run = next((k for k,movie in MOVIES.items() if k.lower() in key or movie in key),".")
        if run!=".":
            hint = BR
        item = dict(path=p,role=role,species_hint=hint,run_hint=run,status="NAME_ONLY",
                    version_hint="TAIR10" if "tair10" in key else "v4.1" if re.search(r"v4[._]?1",key)
                    else "v3.1" if re.search(r"v3[._]?1",key) else ".")
        self.finds.append(item)
        if re.search(r"prefix|partial|subset|sampled|\.part\b",key):
            item["status"] = "PARTIAL"
        elif "subread" in key:
            item["status"] = "RAW_SUBREAD"
        elif "flnc" in key:
            item["status"] = "FLNC_NAME_ONLY"
        if self.probes>=LIMITS["content_probes"]:
            return
        if role=="TE":
            self.probes += 1
            item.update(self.annotation(p))
            item["status"] = "PROVENANCE_NEEDED" if item["signals"] and item["dictionary_fit"]!="." else "UNRESOLVED"
        elif p.suffix.lower()==".bam":
            import pysam
            self.probes += 1
            with pysam.AlignmentFile(str(p),"rb",check_sq=False,require_index=False) as f:
                obs = dict(zip(f.references,f.lengths))
                item.update(dictionary_fit=",".join(t for t in (AT,BR) if obs and obs==self.ref[t]) or ".",
                            bam_index=f.has_index(),programs=",".join(v.get("PN",".") for v in f.header.to_dict().get("PG",[])))

    def save(self,out):
        for target,asset,roles in ((AT,"RNAseq",("short_read_or_unspecified","SJ")),(AT,"IsoSeq",("long_read",)),
                                   (AT,"TE_annotation",("TE",)),(BR,"TE_annotation",("TE",))):
            selected = [r for r in self.finds if r["species_hint"]==target and r["role"] in roles]
            self.gaps.append(dict(target=target,asset=asset,candidates=len(selected),supported=0,
                status="VERIFY_SOURCE" if selected else "NOT_CONFIRMED",
                basis="No release or sample inferred from filenames. Verify Col-0 sample, TAIR10 vs Chiifu v3.1, "
                      "TE classification and generation source. Gene feature descriptions alone are insufficient."))
        for name in MOVIES:
            selected = [x for x in self.finds if x["run_hint"]==name and x["role"]=="long_read"
                        and x["status"] not in ("PARTIAL","RAW_SUBREAD")]
            self.gaps.append(dict(target=name,asset="complete_FLNC",candidates=len(selected),supported=0,
                status="VERIFY_MOLECULES" if selected else "NOT_CONFIRMED",
                basis="A subread prefix is not FLNC. Require full file, processing history, run and molecule IDs."))
        for t in (AT,BR):
            rows = [r for r in self.hosts if r["target"]==t]
            n = sum(r["status"]=="CROSS_GENUS_SCREENED" for r in rows)
            self.gaps.append(dict(target=t,asset="cross_genus_host",supported=n,
                candidates=n+sum(r["status"]=="RAW_REQUIRES_SCREEN" for r in rows),
                status="SCREENED_CANDIDATE" if n else "NO_VERIFIED_LIBRARY",
                basis="Exclude the target genus. Unfiltered proteomes are leads only. See hosts.tsv."))
        for filename,rows,fields in [
            ("GAPS",self.gaps,"target asset candidates supported status basis"),
            ("sources",self.sources,"assembly role path unchanged_size_mtime historical_sha256 prior_repeat_source_type prior_attribute_hints"),
            ("chiifu_sj",self.sj,"sample tissue subset pairs path index star_dictionary_match sample_and_index_in_log checksum rows invalid_vs_chiifu_v31 sha256 prior_review_copies status"),
            ("subreads",self.molecules,"run path source prior_subreads prior_flnc_status current_bytes status"),
            ("hosts",self.hosts,"target path source_genus status basis"),
            ("candidates",self.finds,"path role species_hint version_hint run_hint status dictionary_fit sampled malformed signals programs bam_index"),
            ("SEARCH_SCOPE",self.scope,"directory depth entries skipped hits status"),
            ("SEARCH_ERRORS",self.errors,"path detail"),
            ("INPUT_MANIFEST",self.files.values(),"path role status resolved bytes mtime_ns sha256 expected_sha256")]:
            write(out/(filename+".tsv"),rows,fields)
        summary = dict(gaps=self.gaps,errors=len(self.errors),entries=sum(r["entries"] for r in self.scope),
                       limits_hit=sum(r["status"]=="LIMIT" for r in self.scope),hash_bytes=self.hashed,
                       unidentified_or_other=Counter(x["role"] for x in self.finds if x["species_hint"]=="."),
                       scope="Local cluster only. No recursive BrassiTrace listing. Fixed historical files read by path. "
                             "Stat-only records retain prior digests as historical. Absence within bounds is inconclusive. "
                             "No fetching or verification of remote public repositories.")
        (out/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
        print(json.dumps(summary,ensure_ascii=False),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    out = parser.parse_args().out
    if not os.environ.get("LSB_JOBID") or Path(os.getenv("CONDA_PREFIX","")).name!="liftoff_lb":
        raise SystemExit("Run via LSF in liftoff_lb")
    out.mkdir(parents=True,exist_ok=False)
    chk = Check()
    def now():
        return datetime.datetime.now().astimezone().isoformat()
    params = dict(argv=sys.argv,cwd=Path.cwd(),python=sys.version,host=socket.gethostname(),job=os.getenv("LSB_JOBID"),
                  slots=os.getenv("LSB_DJOB_NUMPROC"),limits=LIMITS,started=now(),status="FAILED")
    try:
        shutil.copyfile(__file__,out/"phase3_assets.py")
        chk.history()
        chk.check_sj()
        chk.pacbio()
        chk.host()
        chk.discover()
        chk.save(out)
        params["status"] = "COMPLETE"
    except Exception as exc:
        params["error"] = str(exc)
        raise
    finally:
        params["ended"] = now()
        (out/"PARAMETERS.json").write_text(json.dumps(params,default=str,indent=2)+"\n",encoding="utf8")
        (out/"SHA256SUMS.txt").write_text("".join(digest(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())),encoding="utf8")


if __name__=="__main__":
    main()
