"""CRISPR-Cas9 guide design: find NGG protospacers in a target window, score them, and scan the genome for off-targets.
"""
from __future__ import annotations

import numpy as np

from ..core_crispr import find_guides, heuristic_score, mit_score, off_targets, specificity
from ..core_seq import gc_fraction
from ..core_util import split_truth
from ..registry import Param, Tool, register
from ..results import Result
from ..synth_genome import demo_genome

AREA = "Editing, populations & phylogeny"
TARGET = ("chr1", 4000, 4600)


def plant_off_targets(ref: dict[str, str], guide: str, n_one: int = 2, n_two: int = 3, seed: int = 7):
    """Write copies of the guide (plus an NGG PAM) into the reference with 1 or 2 mismatches, so an off-target scan has
    a known answer. Mismatches are placed in the PAM-distal half, where Cas9 tolerates them. Returns (new reference,
    planted sites)."""
    rng = np.random.default_rng(seed)
    ref = dict(ref)
    planted = []
    contigs = [c for c in ref if len(ref[c]) > 2000]
    if not contigs:
        return ref, planted
    plan = [1] * n_one + [2] * n_two
    for i, n_mm in enumerate(plan):
        chrom = contigs[i % len(contigs)]
        s = ref[chrom]
        at = int(len(s) * (0.55 + 0.4 * ((i // len(contigs) + 1) / (len(plan) + 1))))
        g = list(guide)
        pos = rng.choice(np.arange(0, 12), size=n_mm, replace=False)  # PAM-distal half: tolerated mismatches
        for pm in pos:
            g[pm] = "ACGT"[("ACGT".index(g[pm]) + 1 + int(rng.integers(3))) % 4]
        site = "".join(g) + "AGG"  # protospacer + NGG PAM, written on the forward strand
        ref[chrom] = s[:at] + site + s[at + len(site):]
        planted.append({"chrom": chrom, "pos": at, "strand": "+", "n_mm": n_mm,
                        "mm_positions": sorted(int(pm) + 1 for pm in pos), "seq": "".join(g)})
    return ref, planted


def _demo():
    g = demo_genome()
    chrom, start, end = TARGET
    cands = find_guides(g.ref[chrom], start, end)
    pick = max(cands, key=lambda c: heuristic_score(c["guide"])[0])
    ref, planted = plant_off_targets(g.ref, pick["guide"])
    return {"fasta": ref, "truth": {"planted": planted, "guide": pick["guide"]}}


def _run(data, contig, start, end, max_mm, allow_nag, min_gc, max_gc, top_n):
    ref, truth = split_truth(data, "fasta")
    if not isinstance(ref, dict) or not ref:
        raise ValueError("input: a FASTA file with at least one contig is needed")
    if truth is None and contig == "auto":
        contig = next(iter(ref))
    chrom = TARGET[0] if contig == "auto" else contig
    if chrom not in ref:
        raise ValueError(f"contig {chrom!r} is not in the FASTA (have: {', '.join(list(ref)[:6])})")
    if end <= start:
        raise ValueError("the target window end must be greater than its start")
    seq = ref[chrom]
    if start >= len(seq):
        raise ValueError(f"the target window starts past the end of {chrom} ({len(seq)} bp)")
    cands = find_guides(seq, start, min(end, len(seq)))
    res = Result(title="CRISPR-Cas9 guide design")
    if not cands:
        res.metric("Guides found", 0, help="20-nt protospacers with an NGG PAM in the target window.")
        res.note("No NGG PAM in this window: try a wider window or another region.")
        return res
    rows, best = [], []
    for c in cands:
        sc, flags = heuristic_score(c["guide"])
        gc = gc_fraction(c["guide"])
        c.update({"on_score": sc, "gc": gc, "flags": flags, "ok_gc": min_gc <= gc <= max_gc})
    ranked = sorted([c for c in cands if c["ok_gc"]] or cands, key=lambda c: -c["on_score"])[:top_n]
    for c in ranked:
        hits = off_targets(c["guide"], ref, max_mm, allow_nag)
        on = [h for h in hits if h["n_mm"] == 0]
        off = [h for h in hits if h["n_mm"] > 0]
        c["n_off"] = len(off)
        c["n_off_1"] = sum(h["n_mm"] == 1 for h in off)
        c["spec"] = specificity([h["score"] for h in off])
        c["n_exact"] = len(on)
        c["off"] = off
        best.append(c)
        rows.append([f"{chrom}:{c['pos'] + 1}", c["strand"], c["guide"], c["pam"], round(c["gc"], 3),
                     round(c["on_score"], 1), c["n_exact"], c["n_off_1"], len(off), round(c["spec"], 1),
                     "; ".join(c["flags"]) or "-"])
    best.sort(key=lambda c: (-c["spec"], -c["on_score"]))
    top = best[0]
    res.metric("Guides found", len(cands),
               help="20-nt protospacers with an NGG PAM in the target window (both strands).")
    res.metric("Guides scanned", len(best),
               help="Top guides by the on-target heuristic that were checked for off-targets.")
    res.metric("Best specificity", top["spec"], unit="%",
               help="MIT aggregate specificity of the best guide: 100/(100 + sum of off-target scores). "
                    "100 % = no off-target site found in the reference.")
    res.metric("Off-targets (best guide)", top["n_off"],
               help=f"Sites elsewhere in the reference matching the best guide with 1-{max_mm} mismatches and an "
                    "NGG/NAG PAM.")
    if truth:
        planted = truth["planted"]
        found = {(h["chrom"], h["pos"]) for c in best if c["guide"] == truth["guide"] for h in c["off"]}
        hit = sum((p["chrom"], p["pos"]) in found for p in planted)
        res.metric("Planted off-targets found", hit / len(planted),
                   help=f"Recall of the {len(planted)} off-target copies (1 or 2 mismatches) planted in the reference "
                        "by the simulator, for the guide they were planted for.")
    res.table("Candidate guides", ["position", "strand", "protospacer (5'->3')", "PAM", "GC", "on-target heuristic",
              "exact matches", "1-mm off-targets", f"off-targets (<={max_mm} mm)", "specificity %", "flags"], rows)
    risky = max(best, key=lambda c: (c["n_off"], -c["spec"]))
    off = risky["off"][:60]
    res.metric("Worst specificity", risky["spec"], unit="%",
               help="Aggregate specificity of the least specific guide scanned: the reason to check off-targets "
                    "before choosing a guide, not only the on-target score.")
    res.table(f"Off-target sites of the least specific guide ({risky['guide']}, {risky['n_off']} sites)",
              ["contig", "position", "strand", "site", "PAM", "mismatches", "mismatch positions (1 = PAM-distal)",
               "MIT score %"],
              [[h["chrom"], h["pos"] + 1, h["strand"], h["seq"], h["pam"], h["n_mm"],
                ", ".join(map(str, h["mm_positions"])), round(h["score"], 2)] for h in off])
    res.plot("On-target heuristic vs specificity", [{"name": "guides", "kind": "scatter",
             "x": [c["on_score"] for c in best], "y": [c["spec"] for c in best]}],
             "on-target heuristic (0-100, rules only)", "MIT specificity %",
             "Top right is what you want: a plausible guide with no close matches elsewhere.")
    res.plot("MIT penalty by mismatch position", [{"name": "single-mismatch score", "kind": "bar",
             "x": list(range(1, 21)), "y": [mit_score([p]) for p in range(20)]}],
             "mismatch position (1 = PAM-distal, 20 = next to the PAM)", "MIT score of that off-target %",
             "A single mismatch far from the PAM barely reduces cutting; near the PAM it does.")
    res.attach("guides.fa", "".join(f">{chrom}_{c['pos'] + 1}_{c['strand']}_spec{c['spec']:.0f}\n{c['guide']}\n"
                                    for c in best))
    res.note(f"Best guide: {top['guide']} + {top['pam']} at {chrom}:{top['pos'] + 1} ({top['strand']} strand), "
             f"cut site about {chrom}:{top['cut'] + 1}, specificity {top['spec']:.1f} %. The on-target column is a "
             "rule-based heuristic (GC, poly-T, homopolymers, PAM-proximal G), not a trained efficiency model: use it "
             "to rank, not to predict a cutting rate, and always check the off-target table before ordering a guide. "
             f"Note the 'exact matches' column: a guide with more than one exact match sits in repeated sequence "
             "(the synthetic reference contains a segmental duplication) and should be avoided. The second table shows "
             f"the least specific guide scanned ({risky['guide']}, specificity {risky['spec']:.1f} %) so you can see "
             "what a risky guide looks like.")
    return res


register(Tool(
    id="crispr_guides", title="CRISPR-Cas9 guide design", area=AREA, level="routine",
    summary="Find SpCas9 guides in a target window, score them by simple rules, and scan the genome for off-targets.",
    help="""**What it does.** Lists every 20-nt SpCas9 protospacer with an NGG PAM in a target window, flags awkward
sequence features, and searches the whole reference for similar sites where the guide could also cut.

**When to use it.** Designing a knock-out, knock-in or tagging experiment: choose a guide that cuts where you want and
nowhere else. (For a real genome use a tool with a trained efficiency model and a full off-target index, e.g. CRISPOR;
this tool shows how the parts work on a small genome.)

**How it works.** *Finding guides*: SpCas9 needs the PAM 5'-NGG-3' immediately 3' of the 20-nt protospacer; the reverse
strand is covered by looking for CCN on the forward strand. The blunt double-strand break falls 3 bp from the PAM.
*On-target heuristic*: a transparent rule score (GC 40-60 % good, outside 30-80 % bad, TTTT can terminate U6
transcription, long homopolymers, a G next to the PAM) - not a trained model, so treat it as a ranking only.
*Off-targets*: every NGG (optionally NAG) site in the reference is compared with the guide in one vectorised pass and
kept if it differs in at most `max_mm` positions. Each is scored with the MIT formula (Hsu et al. 2013, as implemented
in CRISPOR), which weights mismatches by position - mismatches near the PAM hurt most - and the guide's aggregate
specificity is 100/(100 + sum of off-target scores).

**Pitfalls.** Mismatch counting alone misses bulges (insertions/deletions in the pairing) and chromatin effects; the MIT
score is a rough guide, validated only for SpCas9. A guide with several exact matches sits in a repeat and should be
rejected. Scanning a 3 Gb genome this way is far too slow: real tools use an index (BWA, CRISPOR).

**On the demo data.** The target is chr1:4000-4600 of the synthetic genome. Five extra copies of the best-scoring
guide (two with 1 mismatch, three with 2, all PAM-distal) were planted elsewhere in the reference; the recall metric
shows whether the scan finds them all.""",
    input_kind="fasta", run=_run, demo=_demo,
    input_help="A reference FASTA (.fa/.fasta, optionally .gz) with one or more contigs. The target window is given by "
               "the contig/start/end parameters; off-targets are searched in the whole file.",
    params=[
        Param("contig", "Target contig", "str", "auto", "Name of the contig holding the target region; 'auto' uses the "
              "demo target (chr1) or the first contig of your file."),
        Param("start", "Window start", "int", TARGET[1], "First base of the target window (0-based).", 0, 10 ** 9, 1,
              unit="bp"),
        Param("end", "Window end", "int", TARGET[2], "Last base of the target window (0-based, exclusive). Keep the "
              "window to a few hundred bp: every guide in it is scanned against the whole genome.", 1, 10 ** 9, 1,
              unit="bp"),
        Param("max_mm", "Max mismatches", "int", 3, "How different an off-target site may be from the guide and still "
              "be reported (3-4 is usual; more is slower and mostly noise).", 0, 5, 1),
        Param("allow_nag", "Include NAG PAMs", "bool", True, "Also report off-targets with the weaker NAG PAM, which "
              "SpCas9 uses inefficiently but measurably."),
        Param("min_gc", "Min GC", "float", 0.3, "Guides with a GC fraction below this are set aside (poor duplex "
              "stability).", 0.0, 1.0, 0.05),
        Param("max_gc", "Max GC", "float", 0.8, "Guides with a GC fraction above this are set aside (off-target prone, "
              "hard to synthesise).", 0.0, 1.0, 0.05),
        Param("top_n", "Guides to scan", "int", 8, "How many of the best-heuristic guides get a full genome-wide "
              "off-target scan.", 1, 40, 1),
    ],
    references=[
        "Hsu PD et al. (2013) DNA targeting specificity of RNA-guided Cas9 nucleases. Nat Biotechnol 31:827-832.",
        "Haeussler M et al. (2016) Evaluation of off-target and on-target scoring algorithms and integration into the "
        "guide RNA selection tool CRISPOR. Genome Biol 17:148.",
        "Jinek M, Chylinski K, Fonfara I, Hauer M, Doudna JA, Charpentier E (2012) A programmable dual-RNA-guided DNA "
        "endonuclease in adaptive bacterial immunity. Science 337:816-821.",
    ],
    tags=["CRISPR", "Cas9", "guide RNA", "off-target", "editing"],
))

