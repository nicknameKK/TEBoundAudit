"""Build eight SYNTHETIC_DEMO loci using only invented sequences and evidence."""
import csv
import hashlib
import json
from random import Random


KIND = "SYNTHETIC_DEMO"
ABSTAIN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
# One CDS codon per amino acid. No external sequence or annotation is used.
CODONS = dict(zip("ACDEFGHIKLMNPQRSTVWY",
                  "GCT TGC GAT GAG TTC GGT CAT ATT AAG CTG ATG AAC CCT CAG CGT TCC ACC GTT TGG TAC".split(),
                  strict=True))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fasta(path, records):
    path.write_text("".join(f">{k} {KIND}\n{v}\n" for k, v in records.items()), encoding="ascii")


def table(path, columns, records):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, columns.split(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def generate(out):
    data = out/"inputs"
    data.mkdir()
    rng = Random(314159)
    dna, source, truth = {}, {}, []
    genes, repeats = ["##gff-version 3", "# "+KIND], ["##gff-version 3", "# "+KIND]
    molecules, domains = [], []

    def peptide(n):
        return "".join(rng.choice(tuple(CODONS)) for _ in range(n))

    def bases(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    def encode(aa):
        return "".join(CODONS[c] for c in aa)

    def intron(n):
        return "GTAAGT"+bases(n-15)+"TTTTTTCAG"

    def reference(aa):
        # A few substitutions distinguish the synthetic query and target.
        residues = list(aa)
        for i in range(19, len(aa)-10, 29):
            residues[i] = "A" if residues[i] != "A" else "S"
        source[f"P{len(source)+1:02}"] = "".join(residues)

    def molecule(seq, blocks):
        a, b = blocks[0][0], blocks[-1][1]
        for _ in range(2):
            molecules.append("\t".join(map(str, (seq, a, b, f"mol{len(molecules)+1}", 60, "+", a, b, 0,
                len(blocks), ",".join(str(y-x) for x,y in blocks), ",".join(str(x-a) for x,y in blocks)))))

    def locus(seq, sequence, chains, repeat, family, scenario, label, reason=".", template=None):
        dna[seq] = sequence
        members = []

        def feature(kind, a, b, attributes, phase="."):
            return "\t".join((seq, KIND, kind, str(a+1), str(b), ".", "+", phase, attributes))

        for j, blocks in enumerate(chains, 1):
            g = f"{seq}.g{j}"
            t = g+".t"
            a, b = blocks[0][0], blocks[-1][1]
            members.append([g, a, b])
            genes.append(feature("gene", a, b, "ID="+g))
            genes.append(feature("mRNA", a, b, f"ID={t};Parent={g}"))
            for x, y in blocks:
                genes.append(feature("exon", x, y, "Parent="+t))
                genes.append(feature("CDS", x, y, "Parent="+t, "0"))
        repeats.append(feature("repeat_region", *repeat, f"ID={seq}.rep;Classification={family}"))
        truth.append(dict(kind=KIND, seqid=seq, scenario=scenario, template_id=template or seq,
                          expected_label=label, expected_reason_code=reason, members=members))

    def host():
        return "M"+peptide(98)+"Q", "A"+peptide(99)

    # Three pseudo-exon examples. The positive and no-evidence controls use identical DNA.
    for labels in (("D01",), ("D05", "D08")):
        left, right = host()
        reference(left+right)
        first, middle, last = encode(left), encode("A"+peptide(28)+"Q"), encode(right)+"TAA"
        sequence = bases(180)+first+intron(213)+middle+intron(213)+last+bases(180)
        x = 180, 180+len(first)
        z = x[1]+213, x[1]+213+len(middle)
        y = z[1]+213, z[1]+213+len(last)
        for seq in labels:
            if seq == "D01":
                molecule(seq, [x,y])
                expected = ("02", "TE_SWALLOWED_EXON")
            elif seq == "D05":
                molecule(seq, [x,z,y])
                expected = ("06", "GENUINE_TE_EXONIZATION")
            else:
                expected = ("09", ABSTAIN, "te_exon_lacks_transcript_evidence")
            locus(seq, sequence, [[x,z,y]], (z[0]-48, z[1]+48), "MITE/Demo",
                  *expected, template=labels[0])

    # The split and chimera have one spanning query each. Only the chimera also
    # has two non-bridging references, each restricted to its own gene.
    for seq in ("D02", "D03", "D06", "D07"):
        left, right = host()
        reference(left+right)
        sequence = bases(180)+encode(left)+intron(483)+encode(right)+"TAA"+bases(180)
        x = 180, 180+3*len(left)
        y = x[1]+483, x[1]+483+3*len(right)+3
        te = x[1]+80, y[0]-80
        if seq == "D02":
            chains, expected = [[x], [y]], ("03", "TE_SPLIT_GENE")
        elif seq == "D03":
            chains, expected = [[x]], ("04", "MASKING_TRUNCATED_GENE")
        elif seq == "D06":
            chains, expected = [[x,y]], ("07", "CLEAN_INTACT_BOUNDARY")
        else:
            reference(left)
            reference(right)
            chains = [[x], [y]]
            expected = ("guard", ABSTAIN, "reference_chimera_or_split_conflict")
        locus(seq, sequence, chains, te, "DNA/Demo", *expected)

    # A toy TE-only locus with one explicitly fabricated, positioned domain.
    coding = encode("M"+peptide(159))+"TAA"
    block = 180, 180+len(coding)
    locus("D04", bases(180)+coding+bases(180), [[block]], block, "LTR/Demo",
          "05", "PURE_TE_MISANNOTATED_AS_GENE")
    domains.append(dict(transcript_id="D04.g1.t", domain="SYNTHETIC_DEMO:transposase",
                        start_aa=10, end_aa=130, i_evalue="1e-20"))
    fasta(data/"genome.fa", dict(sorted(dna.items())))
    (data/"genes.gff3").write_text("\n".join(genes)+"\n", encoding="ascii")
    (data/"repeats.gff3").write_text("\n".join(repeats)+"\n", encoding="ascii")
    (data/"molecules.bed").write_text("# "+KIND+"\n"+"\n".join(molecules)+"\n", encoding="ascii")
    table(data/"domains.tsv", "transcript_id domain start_aa end_aa i_evalue", domains)

    # The query manifest documents a toy design filter, not a real TE screen.
    source["decoy_TE"] = "M"+peptide(159)
    clean = {k: v for k, v in source.items() if not k.startswith("decoy_")}
    fasta(data/"toy_source.faa", source)
    fasta(data/"host.faa", clean)
    digests = {}
    for mode in ("kept", "excluded"):
        path = data/(mode+"_proteins.tsv")
        table(path, "protein_id sequence_sha256 design_class",
              [dict(protein_id=k, sequence_sha256=sha(v.encode()), design_class="host" if k in clean else "decoy_TE")
               for k, v in source.items() if (k in clean) == (mode == "kept")])
        digests[path.name] = sha(path.read_bytes())
    prov = dict(kind=KIND, species="Synthetic reference", assembly="toy-reference", release=KIND,
                source_records=len(source), source_sha256=sha((data/"toy_source.faa").read_bytes()),
                clean_sha256=sha((data/"host.faa").read_bytes()), tables=digests, te_screened=True,
                method="SYNTHETIC_DEMO only. Exclude all designed TE decoys by construction.")
    (data/"provenance.json").write_text(json.dumps(prov, indent=2)+"\n", encoding="ascii")

    # Fix the expected membership and IDs from the design before invoking any CLI.
    genome = sha((data/"genome.fa").read_bytes())
    for row in truth:
        members = row.pop("members")
        key = json.dumps([genome, row["seqid"], "+", members], separators=(",", ":"))
        row["event_id"] = "E"+sha(key.encode())[:24]
        row["gene_ids"] = json.dumps([m[0] for m in members], separators=(",", ":"))
    columns = "kind seqid event_id gene_ids template_id scenario expected_label expected_reason_code"
    truth.sort(key=lambda x: x["seqid"])
    table(out/"expected.tsv", columns, truth)
    table(out/"score_truth.tsv", columns, [r for r in truth if r["scenario"] != "guard"])
    return truth
