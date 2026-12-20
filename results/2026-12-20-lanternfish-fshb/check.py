"""Check the published FSHB extracts with Python 3 and Biopython, offline."""

import csv
import math
import re
from pathlib import Path

from Bio import Phylo, SeqIO
from Bio.Seq import Seq

DATA = Path(__file__).resolve().parent / "data"


def rows(name):
    with (DATA / (name + ".tsv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check():
    if not __debug__:
        raise SystemExit("Run without -O so that the checks are enabled.")
    outgroups = rows("outgroups")
    assert len({r["species"] for r in outgroups}) == 8
    for r in outgroups:
        left, right = sorted(int(r[g + "_start"]) for g in ("KCNA4", "ARL14EP"))
        assert left < int(r["FSHB_start"]) < right, r["species"]

    loci = {r["id"]: r for r in rows("loci")}
    seqs = SeqIO.to_dict(SeqIO.parse(DATA / "segments.fna", "fasta"))
    assert len(loci) == 11 and len(seqs) == 22
    early, other = [], []
    for key, r in loci.items():
        a = seqs[key + "_A"].seq
        b = seqs[key + "_B"].seq
        assert len(a) == 171 and a.startswith("ATGCAG"), key
        anchor = int(r["MQ_first"])
        left, right = sorted(tuple(map(int, r[g + "_span"].split("-")))
                             for g in ("KCNA4", "ARL14EP"))
        assert left[1] < anchor < right[0] and r["A_N_to_ARL14EP"] == "0", key
        stop = a.translate().find("*")
        if stop >= 0:
            early.append(key)
            step = 1 if r["A_strand"] == "+" else -1
            assert stop + 1 == int(r["stop_index"]), key
            assert a[stop * 3:stop * 3 + 3] == r["stop_codon"], key
            assert anchor + step * 3 * stop == int(r["stop_first"]), key
        else:
            other.append(key)
            assert r["stop_index"] == r["stop_codon"] == r["stop_first"] == "-", key
        span = sum(abs(int(r[e + "_first"]) - int(r[e + "_last"])) + 1
                   for e in ("exon1", "exon2"))
        assert len(b) == span == 3 * int(r["B_aa"]) and "*" not in b.translate(), key
    assert len(early) == 5
    for group, bounds in [(early, (24.3, 26.6)), (other, (89, 160))]:
        scores = [float(loci[k]["A_tail_bits"]) for k in group]
        assert (min(scores), max(scores)) == bounds

    markers = rows("markers")
    start = 1
    for marker in markers:
        assert int(marker["start"]) == start
        start = int(marker["end"]) + 1
    assert len(markers) == 17 and start == 6183
    tree = Phylo.read(DATA / "species.nwk", "newick")
    assert len(tree.get_terminals()) == 21
    names = {loci[k]["species"].replace(" ", "_") for k in early}
    clade = tree.common_ancestor(*names)
    assert {leaf.name for leaf in clade.get_terminals()} == names
    assert clade.confidence == 100
    print("8 outgroups | 11 B projections | 5 A stops in one clade (100% UFBoot)")

    # The alignment strings are in forward reference orientation, including on minus-strand B.
    junctions, pair = {}, {}
    for read in rows("reads"):
        key = read["id"]
        r = loci[key]
        assert read["contig"] == r[read["locus"] + "_contig"] and read["MAPQ"] == "60"
        seq = Seq(read["sequence_in_reference_orientation"])
        if read["locus"] == "A":
            assert read["spot"] == "SRR28596181.9002576" and "N" not in read["CIGAR"]
            pair[read["mate"]] = seq.reverse_complement()
            continue
        left, gap, right = map(int, re.fullmatch(r"(\d+)M(\d+)N(\d+)M", read["CIGAR"]).groups())
        assert read["NM"] == "0" and left + right == len(seq)
        lo, hi = sorted([int(r["exon1_last"]), int(r["exon2_first"])])
        assert int(read["left"]) + left - 1 == lo and hi - lo - 1 == gap
        b = seqs[key + "_B"].seq
        if r["B_strand"] == "-":
            b = b.reverse_complement()
        boundary = lo - min(int(r["exon1_first"]), int(r["exon2_last"])) + 1
        assert b[boundary - left:boundary + right] == seq, key
        assert key not in junctions
        junctions[key] = gap
    assert junctions == {"Bpte": 1821, "Gmic": 2559}
    assert pair["2"][-80:] == pair["1"][:80]
    assert pair["2"][6:12] == "ATGCAG" and pair["2"][45:48] == pair["1"][25:28] == "TGA"
    print("B junctions match both projected exons | A pair shares 80 bases including TGA")

    for model in rows("models"):
        lr = max(0, 2 * (float(model["lnL1"]) - float(model["lnL0"])))
        p = math.erfc(math.sqrt(lr / 2))
        assert abs(p - float(model["p_chi2_1_conservative"])) < 1e-5
    print("Likelihood-ratio P values match the conservative one-df reference.")


if __name__ == "__main__":
    check()
