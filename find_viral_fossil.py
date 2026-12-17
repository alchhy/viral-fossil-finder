"""
Viral fossil finder
===================
Searches a stretch of human DNA for a "fossil" of an ancient virus, then
asks whether the match could have happened by chance.

The fossil: about 40 million years ago a bornavirus copied its nucleoprotein
(N) gene into the genome of our primate ancestors. The copy is still there,
on human chromosome 10, as the gene EBLN1 (Horie et al., Nature 2010).

Steps
  1. Download the viral protein and two pieces of human chromosome 10 from
     NCBI: the EBLN1 region, and a control region that should contain nothing.
  2. Translate each piece of DNA in all six reading frames (three on each
     strand), because we don't know which strand or frame the fossil is in.
  3. Run a local alignment (Smith-Waterman, BLOSUM62) of the viral protein
     against every frame and keep the best score.
  4. Shuffle the viral protein many times and repeat the search. Shuffling
     keeps the amino-acid composition but destroys any real similarity, so
     these scores show what "chance" looks like. An extreme-value (Gumbel)
     distribution fitted to them gives a p-value for the real score.

Run:  python find_viral_fossil.py
"""

import json
import math
import os
import random
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from Bio import Align, Entrez, SeqIO
from Bio.Align import substitution_matrices
from Bio.Seq import Seq

# NCBI asks every script to identify itself with an email address.
# Set NCBI_EMAIL in your terminal to use your own.
Entrez.email = os.environ.get("NCBI_EMAIL", "viral-fossil-finder@example.com")

HERE = Path(__file__).parent
DATA = HERE / "data"
RESULTS = HERE / "results"
DATA.mkdir(exist_ok=True)
RESULTS.mkdir(exist_ok=True)

VIRUS_PROTEIN = "NP_042020.1"  # Borna disease virus 1 nucleoprotein (370 aa)
CHROMOSOME = "NC_000010.11"    # human chromosome 10, GRCh38
FLANK = 10_000                 # extra DNA on each side of EBLN1

# EBLN1 sits at chr10:22,208,474-22,218,014 (NCBI Gene 340900).
REGIONS = {
    "EBLN1 region": (22_208_474 - FLANK, 22_218_014 + FLANK),
    "Control region": (60_000_000, 60_000_000 + (22_218_014 - 22_208_474) + 2 * FLANK),
}

N_SHUFFLES = 200
random.seed(1)


# ---------------------------------------------------------------- download
def fetch(db, acc, filename, **kwargs):
    """Download a FASTA record from NCBI once, then reuse the local copy."""
    path = DATA / filename
    if not path.exists():
        print(f"  downloading {filename} from NCBI ...")
        handle = Entrez.efetch(db=db, id=acc, rettype="fasta", retmode="text", **kwargs)
        path.write_text(handle.read())
    return SeqIO.read(path, "fasta")


# ---------------------------------------------------------------- translate
def six_frames(dna):
    """Return the six translations of a DNA sequence.

    Each entry: (label, strand, offset, protein string). Stop codons become '*'.
    """
    frames = []
    for strand, seq in ((+1, dna), (-1, dna.reverse_complement())):
        for offset in range(3):
            piece = seq[offset:]
            piece = piece[: len(piece) // 3 * 3]  # whole codons only
            label = f"{'+' if strand == 1 else '-'}{offset + 1}"
            frames.append((label, strand, offset, str(piece.translate())))
    return frames


# ---------------------------------------------------------------- align
def make_aligner():
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"                     # best matching stretch, not end-to-end
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11               # same gap costs as BLAST's defaults
    aligner.extend_gap_score = -1
    return aligner


def best_hit(aligner, query, frames):
    """Align the query to every frame and return the best-scoring frame."""
    best = None
    for label, strand, offset, protein in frames:
        target = protein.replace("*", "X")     # BLOSUM62 has no '*'; X scores poorly
        score = aligner.score(query, target)
        if best is None or score > best["score"]:
            best = {"frame": label, "strand": strand, "offset": offset,
                    "score": score, "target": target}
    return best


def null_scores(aligner, query, frames, n):
    """Best scores for n shuffled versions of the query (what chance looks like)."""
    scores = []
    letters = list(query)
    for _ in range(n):
        random.shuffle(letters)
        scores.append(best_hit(aligner, "".join(letters), frames)["score"])
    return np.array(scores)


# ---------------------------------------------------------------- statistics
def gumbel_fit(scores):
    """Fit an extreme-value (Gumbel) distribution by the method of moments.

    Best-of-many alignment scores follow this distribution, which is the
    basis of BLAST E-values (Karlin & Altschul, 1990).
    """
    beta = scores.std(ddof=1) * math.sqrt(6) / math.pi
    mu = scores.mean() - 0.5772156649 * beta
    return mu, beta


def gumbel_p(score, mu, beta):
    """Probability that chance alone gives a score at least this high."""
    # -expm1(-x) equals 1 - exp(-x) but stays accurate for tiny p-values
    return -math.expm1(-math.exp(-(score - mu) / beta))


# ---------------------------------------------------------------- describe
def describe_alignment(aligner, query, hit, region_start, region_len):
    """Identity, coverage and chromosome coordinates of the best alignment."""
    aln = aligner.align(query, hit["target"])[0]
    q_blocks, t_blocks = aln.aligned
    identical = sum(
        sum(1 for a, b in zip(query[qs:qe], hit["target"][ts:te]) if a == b)
        for (qs, qe), (ts, te) in zip(q_blocks, t_blocks)
    )
    aligned_len = sum(qe - qs for qs, qe in q_blocks)
    q_start, q_end = q_blocks[0][0], q_blocks[-1][1]
    t_start, t_end = t_blocks[0][0], t_blocks[-1][1]

    # protein position in the frame -> DNA position in the region -> chromosome
    nt_a = hit["offset"] + 3 * t_start
    nt_b = hit["offset"] + 3 * t_end
    if hit["strand"] == -1:  # positions were counted on the reverse strand
        nt_a, nt_b = region_len - nt_b, region_len - nt_a
    return {
        "alignment": aln,
        "identity_pct": 100 * identical / aligned_len,
        "aligned_residues": aligned_len,
        "query_span": (int(q_start) + 1, int(q_end)),
        "query_coverage_pct": 100 * (q_end - q_start) / len(query),
        "chrom_start": int(region_start + nt_a),
        "chrom_end": int(region_start + nt_b - 1),
    }


# ---------------------------------------------------------------- main
def main():
    print("1. Downloading sequences")
    virus = fetch("protein", VIRUS_PROTEIN, "bornavirus_N.fasta")
    query = str(virus.seq)
    print(f"  {virus.description} ({len(query)} aa)")

    regions = {}
    for name, (start, end) in REGIONS.items():
        fname = name.split()[0].lower() + "_chr10.fasta"
        rec = fetch("nuccore", CHROMOSOME, fname, seq_start=start, seq_stop=end)
        regions[name] = (start, rec.seq)
        print(f"  {name}: chr10:{start:,}-{end:,} ({len(rec.seq):,} bp)")

    aligner = make_aligner()
    summary = {}
    nulls = {}
    for name, (start, dna) in regions.items():
        print(f"\n2-3. Searching the {name} (six frames)")
        frames = six_frames(dna)
        hit = best_hit(aligner, query, frames)
        print(f"  best frame {hit['frame']}, score {hit['score']:.0f}")

        print(f"4. Scoring {N_SHUFFLES} shuffled proteins against the same DNA")
        null = null_scores(aligner, query, frames, N_SHUFFLES)
        mu, beta = gumbel_fit(null)
        p = gumbel_p(hit["score"], mu, beta)
        print(f"  chance scores: mean {null.mean():.1f}, max {null.max():.0f};  p = {p:.2g}")
        nulls[name] = null

        info = describe_alignment(aligner, query, hit, start, len(dna))
        summary[name] = {
            "best_frame": hit["frame"], "score": float(hit["score"]),
            "null_mean": round(float(null.mean()), 1), "null_max": float(null.max()),
            "p_value": p, "identity_pct": round(info["identity_pct"], 1),
            "query_span": info["query_span"],
            "query_coverage_pct": round(info["query_coverage_pct"], 1),
            "chromosome_position": f"chr10:{info['chrom_start']:,}-{info['chrom_end']:,}",
        }
        if name == "EBLN1 region":
            header = ("Top row ('target' in Biopython's layout): bornavirus nucleoprotein, numbered from 0.\n"
                      "Bottom row: human chromosome 10 DNA translated in frame " + hit["frame"] + ".\n"
                      "| identical   . different   - gap\n\n")
            (RESULTS / "ebln1_alignment.txt").write_text(header + str(info["alignment"]))

    (RESULTS / "summary.json").write_text(json.dumps(summary, indent=2))
    plot(summary, nulls)
    write_report(summary)
    print("\nDone. See results/report.md and results/score_vs_chance.png")


def plot(summary, nulls):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, (name, null) in zip(axes, nulls.items()):
        s = summary[name]
        ax.hist(null, bins=np.arange(null.min(), null.max() + 2, 2), color="#5D6D7E",
                label="shuffled protein (chance)")
        ax.axvline(s["score"], color="#C0392B", lw=2, label=f"real score = {s['score']:.0f}")
        ax.set_title(f"{name}\np = {s['p_value']:.2g}", fontsize=11)
        ax.set_xlabel("best local alignment score (BLOSUM62)")
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("number of shuffles")
    fig.suptitle("Bornavirus nucleoprotein vs human chromosome 10", fontweight="bold")
    fig.tight_layout()
    fig.savefig(RESULTS / "score_vs_chance.png", dpi=200)


def write_report(summary):
    lines = ["# Results", "",
             "| Region | Best frame | Score | Chance (mean / max) | p-value | Identity | Viral protein covered | Position |",
             "|---|---|---|---|---|---|---|---|"]
    for name, s in summary.items():
        lines.append(
            f"| {name} | {s['best_frame']} | {s['score']:.0f} | {s['null_mean']} / {s['null_max']:.0f} | "
            f"{s['p_value']:.2g} | {s['identity_pct']}% | aa {s['query_span'][0]}-{s['query_span'][1]} "
            f"({s['query_coverage_pct']}%) | {s['chromosome_position']} |")
    lines += ["", "![score vs chance](score_vs_chance.png)", "",
              "The EBLN1 alignment is in `ebln1_alignment.txt`."]
    (RESULTS / "report.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
