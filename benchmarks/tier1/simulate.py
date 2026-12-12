"""Deterministic Tier 1 constructs. No projection, feature or prediction inputs."""
import argparse
from itertools import product
from pathlib import Path
import random
import shutil

from teboundaudit.common import Stage, digest, event_id, key, load, orient, table


CODE = dict(zip(("".join(x) for x in product("TCAG", repeat=3)),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                strict=True))
SENSE = [c for c, aa in CODE.items() if aa != "*"]
REASONS = {9: "te_exon_lacks_transcript_evidence", 10: "assembly_n_gap_in_locus",
           11: "homology_transcript_conflict", 12: "te_domestication_conflict"}
EXPECTED = [None, "TE_SWALLOWED_EXON", "TE_SWALLOWED_EXON", "TE_SPLIT_GENE",
            "MASKING_TRUNCATED_GENE", "PURE_TE_MISANNOTATED_AS_GENE", "GENUINE_TE_EXONIZATION",
            "CLEAN_INTACT_BOUNDARY", "CLEAN_INTACT_BOUNDARY"] + ["AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"]*4


def shift(blocks, delta):
    return [[a+delta, b+delta] for a, b in blocks]


def canonical(dna, blocks):
    return all(0 <= a < b <= len(dna) for a, b in blocks) and all(
        j-i >= 4 and dna[i:i+2] == "GT" and dna[j-2:j] == "AG"
        for (_, i), (j, _) in zip(blocks, blocks[1:]))


def protein(dna, blocks):
    seq = "".join(dna[i:j] for i, j in blocks)
    if len(seq) % 3 or not seq.startswith("ATG") or set(seq) - set("ACGT"):
        return None
    aa = "".join(CODE[seq[i:i+3]] for i in range(0, len(seq), 3))
    return aa[:-1] if aa.endswith("*") and "*" not in aa[:-1] else None


def place(pair, n, strand):
    a, b = pair
    return [a, b] if strand == "+" else [n-b, n-a]


def insert_intron(dna, cds, cut, pos, extra):
    if not cds[cut][1]+2 <= pos <= cds[cut+1][0]-2:
        raise ValueError("insertion overwrites a splice motif")
    result = dna[:pos] + extra + dna[pos:]
    blocks = cds[:cut+1] + shift(cds[cut+1:], len(extra))
    return result, blocks


def build(t, scenario, strand, cfg):
    """All edits are done in transcript direction. Reflect the final contig once."""
    s = scenario
    # Paired challenge with identical sequence and models but isolated molecule namespaces.
    seed = key("construct", cfg["seed"], t["id"], 6 if s == 9 else s)
    rng = random.Random(seed)
    def bases(n):
        if n < 0:
            raise ValueError("TE shorter than embedded feature")
        return "".join(rng.choices("ACGT", k=n))

    def mock_codons(n):
        return "".join(rng.choices(SENSE, k=n))

    dna = t["dna"].upper()
    cds = [list(x) for x in t["cds"]]
    if (set(dna)-set("ATGC") or len(cds) < cfg["min_template_exons"] or
            not canonical(dna, cds) or protein(dna, cds) != t["protein"] or
            t.get("repeat_overlap_bp", 0) or t["protein"] == t["host_protein"]):
        raise ValueError("ineligible or changed source template " + t["id"])
    cut = t["split_after"]
    host = cds
    extras = {}
    full, sj, domain = [], None, None
    if s == 1:
        family = "DNA/MULE"
        n = rng.randint(*cfg["tir_mule_bp"])
        pos = cds[-1][1]
        # Original host stop retained inside the annotated extension.
        extension = mock_codons(49) + "TAA"
        dna = dna[:pos] + extension + bases(n-len(extension)) + dna[pos:]
        models = [cds[:-1] + [[cds[-1][0], pos+len(extension)]]]
        full = [cds]*5
        extras["extension_bp"] = len(extension)
    elif s in (2, 6, 9, 11):
        family = "DNA/MITE"
        n = rng.randint(*cfg["mite_bp"])
        pos = (cds[cut][1]+cds[cut+1][0])//2
        # Test the entire joined reading frame, including both partial codons.
        # A second AG ending 10 bp inside the exon defines the competing acceptor.
        start = (n-150)//2
        exon = [pos+start, pos+start+150]
        for _ in range(500):
            candidate = "CC" + bases(6) + "AG" + bases(138) + "CC"
            new = bases(start-2) + "AG" + candidate + "GT" + bases(n-start-152)
            edited, host = insert_intron(dna, cds, cut, pos, new)
            chain = host[:cut+1] + [exon] + host[cut+1:]
            if protein(edited, chain) is not None:
                break
        else:
            raise ValueError("unable to construct in-frame pseudo-exon")
        dna, models = edited, [chain]
        extras.update(cut_after=cut, exon=exon)
        if s == 2:
            full = [host]*5
        if s == 6:
            full = [chain]*3
        if s == 11:
            sj = [host[cut][1], exon[0]+10]
            if dna[sj[0]:sj[0]+2] != "GT" or dna[sj[1]-2:sj[1]] != "AG":
                raise ValueError("invalid competing splice")
    elif s in (3, 7, 10):
        family = "LTR/Gypsy"
        n = rng.randint(*cfg["control_ltr_bp" if s == 7 else "split_ltr_bp"])
        pos = (cds[cut][1]+cds[cut+1][0])//2
        new = bases(n)
        if s == 10:
            new = new[:n//2] + "N"*45 + new[n//2+45:]
        dna, host = insert_intron(dna, cds, cut, pos, new)
        models = [host] if s == 7 else [host[:cut+1], host[cut+1:]]
        extras["cut_after"] = cut
    elif s == 4:
        family = "DNA/MULE"
        n = rng.randint(*cfg["tir_mule_bp"])
        drop = t["recovery_exon"]
        cut = max(0, drop-1)
        left, right = cds[cut][1], cds[cut+1][0]
        proximity = min(80, (right-left)//2)
        pos = right-proximity if drop else left+proximity
        dna, host = insert_intron(dna, cds, cut, pos, bases(n))
        models = [host[:drop]+host[drop+1:]]
        extras.update(drop_index=drop, dropped=host[drop], cut_after=cut)
    elif s == 5:
        # No transposase sequence is supplied. The domain and E-value are mock observations.
        family = "DNA/MULE"
        n = rng.randint(*cfg["tir_mule_bp"])
        pos = 0
        coding = "ATG" + mock_codons(279) + "TAA"
        start = (n-len(coding))//2
        dna = bases(start) + coding + bases(n-start-len(coding))
        models, host = [[[start, start+len(coding)]]], []
        domain = (21, 220)
        extras["host_replaced"] = True
    elif s == 8:
        family = "LTR/Gypsy"
        n = rng.randint(*cfg["control_ltr_bp"])
        pos = len(dna)+100
        dna = dna + bases(n+200) + dna
        models = [cds, shift(cds, pos+n+100)]
        extras["copy_shift"] = pos+n+100
    elif s == 12:
        # Overlay the repeat on a conserved host model, with mock domain evidence.
        family = "LTR/Gypsy"
        n = rng.randint(max(len(dna)+100, cfg["ltr_bp"][0]), cfg["ltr_bp"][1])
        pos = 0
        pad = (n-len(dna))//2
        dna = bases(pad) + dna + bases(n-len(dna)-pad)
        host = shift(cds, pad)
        models, full = [host], [host]*3
        domain = (1, min(len(t["protein"]), 160))
        extras["overlay_shift"] = pad
    else:
        raise ValueError("unknown scenario")
    if host and (not canonical(dna, host) or protein(dna, host) != t["protein"]):
        raise ValueError("host translation/splicing changed")
    if not all(canonical(dna, m) for m in models):
        raise ValueError("noncanonical construct")
    complete = [protein(dna, m) is not None for m in models]
    if (s in (2, 5, 6, 7, 8, 9, 11, 12) and not all(complete)) or (s == 1 and any(complete)):
        raise ValueError("construct ORF self-check failed")
    flank = 300
    dna = bases(flank) + dna + bases(flank)
    def project(blocks):
        return [place(x, len(dna), strand) for x in shift(blocks, flank)]
    genomic = orient(dna, strand)
    transformed = [project(m) for m in models]
    for m, locations in zip(models, transformed, strict=True):
        if "".join(orient(genomic[i:j], strand) for i, j in locations) != "".join(
                dna[i+flank:j+flank] for i, j in m):
            raise ValueError("strand reflection failed")
    return dict(dna=genomic, strand=strand, models=transformed, family=family,
                te=project([[pos, pos+n]])[0], full=[sorted(project(chain)) for chain in full],
                sj=project([sj])[0] if sj else None, domain=domain, host=project(host),
                edit=dict(seed=seed, flank=flank, te_start=pos, te_length=n, **extras),
                complete=complete)


def bed(seq, strand, name, blocks):
    start, end = blocks[0][0], blocks[-1][1]
    return [seq, start, end, name, 1000, strand, start, end, 0, len(blocks),
            ",".join(str(b-a) for a, b in blocks), ",".join(str(a-start) for a, _ in blocks)]


def write_dataset(out, templates, cfg):
    count = cfg["events_per_scenario"]
    chosen = templates[:count]
    if len({t["id"] for t in chosen}) != count or cfg["scenarios"] != 12:
        raise ValueError("incorrect frozen cohort")
    rng = random.Random(cfg["seed"])
    jobs = [(t, s, "+" if i % 2 == 0 else "-") for i, t in enumerate(chosen) for s in range(1, 13)]
    rng.shuffle(jobs)
    def opaque(prefix):
        return prefix + f"{rng.getrandbits(80):020x}"
    genes, repeats = ["##gff-version 3"], ["##gff-version 3"]
    molecules, junctions, domains, records = [], [], [], []
    def line(*values):
        return "\t".join(map(str, values))
    with (out/"events.fa").open("x") as fa:
        for t, s, strand in jobs:
            r = build(t, s, strand, cfg)
            seq = opaque("C")
            print(">"+seq, r["dna"], sep="\n", file=fa)
            def gff(kind, a, b, attributes, phase="."):
                return line(seq, "SYNTHETIC_BENCHMARK", kind, a+1, b, ".", strand, phase, attributes)
            repeats.append(gff("transposable_element", *r["te"],
                               "ID="+opaque("R")+";Classification="+r["family"]))
            members, transcript_ids = [], []
            for blocks in r["models"]:
                gid, tid = opaque("G"), opaque("T")
                start = min(a for a, _ in blocks)
                end = max(b for _, b in blocks)
                members.append([gid, start, end])
                transcript_ids.append(tid)
                genes.append(gff("gene", start, end, "ID="+gid))
                genes.append(gff("mRNA", start, end, "ID="+tid+";Parent="+gid))
                total = 0
                for a, b in blocks:
                    genes.append(gff("exon", a, b, "Parent="+tid))
                    genes.append(gff("CDS", a, b, "Parent="+tid, (-total)%3))
                    total += b-a
                if r["domain"]:
                    a, b = r["domain"]
                    domains.append(dict(transcript_id=tid, domain="Transposase",
                                        start_aa=a, end_aa=b, i_evalue=1e-20))
            for blocks in r["full"]:
                molecules.append(line(*bed(seq, strand, opaque("M"), blocks)))
            if r["sj"]:
                a, b = r["sj"]
                code = 1 if strand == "+" else 2
                junctions.append(line(seq, a+1, b, code, code, 0, 8, 0, 20))
            records.append((t, s, seq, members, transcript_ids, r))
    for name, rows in (("genes.gff3", genes), ("repeats.gff3", repeats), ("full.bed12", molecules),
                       ("sj.tab", junctions)):
        (out/name).write_text("".join(x+"\n" for x in rows))
    table(out/"domains.tsv", domains)
    refhash = digest(out/"events.fa")
    truth, transforms, checks = [], [], []
    for t, s, seq, members, tids, r in records:
        eid = event_id(refhash, seq, r["strand"], members)
        truth.append(dict(event_id=eid, scenario=f"{s:02d}", template_id=t["id"],
                          expected_label=EXPECTED[s], expected_reason_code=REASONS.get(s),
                          gene_ids=[x[0] for x in members], seqid=seq))
        transforms.append(dict(event_id=eid, template_id=t["id"], source_gene=t["gene_id"],
                               source_seqid=t["seqid"], source_start0=t["start0"], source_end0=t["end0"],
                               source_strand=t["strand"], source_cds_transcript0=t["cds"],
                               pair_id=key(t["id"], "pair") if s in (6, 9) else None,
                               scenario=f"{s:02d}", seqid=seq, strand=r["strand"], length_bp=len(r["dna"]),
                               members=members, transcript_ids=tids, edit_transcript0=r["edit"],
                               te_genomic0=r["te"], family=r["family"], host_genomic0=r["host"],
                               models_genomic0=r["models"], competing_intron0=r["sj"],
                               n_full=len(r["full"]), synthetic_domain_1based=r["domain"]))
        checks.append(dict(event_id=eid, scenario=f"{s:02d}", strand=r["strand"],
                           template_translation_match=True, template_canonical=True,
                           retained_host_match=True if r["host"] else None,
                           model_complete=r["complete"], model_canonical=True,
                           n_gap_bp=r["dna"].count("N"), strand_roundtrip=True))
    if len(set(x["event_id"] for x in truth)) != 12*count:
        raise ValueError("event key collision")
    table(out/"truth.tsv", truth)
    table(out/"transformations.tsv", transforms)
    table(out/"self_checks.tsv", checks)
    return refhash


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    for option in ("templates", "config", "out"):
        ap.add_argument("--"+option, type=Path, required=True)
    args = ap.parse_args(argv)
    stage = Stage(args)
    stage.record(args.templates, __file__)
    try:
        cfg = stage.cfg["benchmark"]
        stage.params.update(kind=cfg["kind"], seed=cfg["seed"], status="RUNNING",
                            simulated="All TE annotations, domain calls, E-values and transcripts. "
                            "Scenario 05 uses random sense codons. Scenario 12 overlays a conserved host. "
                            "Neither validates biochemical activity. Coordinates in edit_transcript0 "
                            "are before flanking and strand reflection. Contigs isolate paired samples.")
        shutil.copyfile(__file__, stage.out/"simulate.py")
        stage.params["genome_sha256"] = write_dataset(stage.out, load(args.templates), cfg)
        stage.params["status"] = "SUCCESS"
        stage.finish()
    except Exception as exc:
        stage.params.update(status="FAILED", error=repr(exc))
        stage.log("failed")
        raise


if __name__ == "__main__":
    main()
