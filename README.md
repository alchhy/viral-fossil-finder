# Viral fossil finder

Finding a 40-million-year-old virus gene in the human genome with Biopython, and testing whether the match could be chance.

![score vs chance](results/score_vs_chance.png)

## Background

Some viruses leave copies of their genes in their host's DNA. When that happens in a germ cell, the copy can be inherited for millions of years, slowly mutating like any other piece of DNA. These copies are called **endogenous viral elements**: molecular fossils of infections that happened long before humans existed.

The best-known example from an RNA virus is **EBLN1** on human chromosome 10. It is a copy of the nucleoprotein (N) gene of a bornavirus, inserted into the genome of our primate ancestors roughly 40 million years ago (Horie et al., *Nature* 2010). Bornaviruses have no DNA stage in their life cycle, so this was a surprising discovery.

This project asks two questions:

1. Can the fossil be found by searching human DNA with the modern virus protein?
2. How do we know the match is real and not a coincidence?

## Method

| Step | What happens | Why |
|---|---|---|
| 1. Download | The Borna disease virus 1 nucleoprotein (`NP_042020.1`, 370 amino acids), the EBLN1 region of human chromosome 10 (GRCh38, ~29.5 kb), and a control region of the same size from elsewhere on the chromosome, all fetched from NCBI with `Bio.Entrez`. | The control region should contain no fossil, so it shows what a negative result looks like. |
| 2. Six-frame translation | Each DNA region is translated in all three reading frames on both strands (`Bio.Seq.translate`). | We don't know in advance which strand or frame the fossil sits in. |
| 3. Local alignment | The viral protein is aligned to each translated frame with Smith–Waterman local alignment (`Bio.Align.PairwiseAligner`, BLOSUM62, gap open −11 / extend −1). The best score is kept. | Comparing proteins rather than DNA is far more sensitive for ancient sequences, because the genetic code tolerates many silent DNA changes. |
| 4. Significance | The viral protein is shuffled 200 times (same amino acids, random order) and each shuffle is searched against the same DNA. A Gumbel (extreme-value) distribution fitted to these scores gives a p-value for the real score. | Best-of-many alignment scores follow an extreme-value distribution; this is the idea behind BLAST E-values (Karlin & Altschul, 1990). |

## Results

| Region | Best frame | Score | Chance scores (mean / max of 200) | p-value | Identity | Viral protein covered |
|---|---|---|---|---|---|---|
| EBLN1 region | −2 | **634** | 49 / 78 | **4 × 10⁻⁶⁶** | 42% | amino acids 28–349 (87%) |
| Control region | −3 | 50 | 50 / 66 | 0.38 | – | – |

- The viral nucleoprotein aligns to 87% of its length within the EBLN1 gene (chr10:22,208,940–22,209,893), on the reverse strand, where NCBI annotates the gene.
- The fossil is still 42% identical to the modern virus protein at the amino-acid level after about 40 million years.
- The control region's best score sits in the middle of the chance distribution (p = 0.38), so the method doesn't report false positives.

The full alignment is in [`results/ebln1_alignment.txt`](results/ebln1_alignment.txt).

## Limitations and next steps

- **Small search space.** I searched a 29.5 kb window that I already knew contained the fossil. A real search would scan whole genomes, which needs faster heuristic tools such as BLAST or LAST rather than full Smith–Waterman.
- **Shuffling is a simple null model.** Shuffled proteins lose real features such as low-complexity regions, so p-values this small should be read as "certainly not chance" rather than as exact numbers.
- **One virus, one gene.** Next steps would be to search other bornavirus genes (EBLL, EBLM, EBLG) and other genomes, then compare fossil sequences across primates to estimate when the insertion happened.

## Run it yourself

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
export NCBI_EMAIL="you@example.com"   # NCBI asks scripts to identify themselves
python find_viral_fossil.py           # about 1 minute
```

Sequences are cached in `data/` after the first run.

## References

- Horie M. *et al.* (2010). Endogenous non-retroviral RNA virus elements in mammalian genomes. *Nature* 463, 84–87.
- Karlin S. & Altschul S. F. (1990). Methods for assessing the statistical significance of molecular sequence features by using general scoring schemes. *PNAS* 87, 2264–2268.
- Cock P. J. A. *et al.* (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 25, 1422–1423.
