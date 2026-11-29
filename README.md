# AlignDot — Interactive Pairwise Sequence Alignment & Dot Plot Visualizer

**Live Demo:** [https://sefayilmaz-bio.github.io/seq-align-dotplot/](https://sefayilmaz-bio.github.io/seq-align-dotplot/)

AlignDot is a client-side bioinformatics studio for computing exact global (**Needleman–Wunsch**) and local (**Smith–Waterman**) sequence alignments with Gotoh affine gap penalties, visualizing structural features (tandem repeats, indels, and reverse-complement inversions) on an interactive **Dot Plot**, and inspecting the dynamic programming score matrix and optimal traceback path.

---

## Features

- **Exact Dynamic Programming Alignment**:
  - **Needleman–Wunsch (1970)** global end-to-end alignment.
  - **Smith–Waterman (1981)** local conserved domain alignment.
  - **Gotoh (1982) Affine Gap Penalties**: Separate Gap Open ($g_o$) and Gap Extend ($g_e$) controls across three coupled DP state matrices ($M, I_x, I_y$).
- **DNA/RNA & Protein Scoring Support**:
  - Customizable DNA match/mismatch scoring.
  - Full canonical **NCBI BLOSUM62** 20×20 protein substitution matrix with conservative substitution (`:`) annotation.
- **Interactive Dot Plot Canvas**:
  - Configurable sliding window size ($w \in [1, 15]$) and stringency threshold ($t \le w$).
  - Optional **reverse-complement inversion diagonal** overlay (violet) for detecting inverted repeats and genomic inversions in DNA.
  - Optional **optimal DP traceback trajectory** overlay (gold) directly on top of the Dot Plot.
  - Live hover crosshair displaying `(pos1, pos2)` and local sequence windows.
- **DP Score Matrix Heatmap**: Real-time normalized heatmap rendering of the dynamic programming score table with the optimal traceback path highlighted.
- **Built-in Biological Presets**:
  - DNA: Human vs. Chimpanzee *HBB* Exon 1 (SNPs + indel diagonal shift)
  - DNA: Tandem Repeat & Inverted Repeat Locus (forward repeats + reverse-complement anti-diagonals)
  - Protein: Human (`P69905`) vs. Mouse (`P01942`) Hemoglobin $\alpha$ (`BLOSUM62`)
- **One-Click Exports**: Download per-column alignment metrics as `CSV`, gapped pairwise alignment as `FASTA`, and the Dot Plot as `PNG`.

---

## Scientific Methodology & Recurrences

### 1. Gotoh Affine-Gap Dynamic Programming

For a gap of length $k \ge 1$, the affine gap penalty is $W(k) = g_o + (k - 1)\,g_e$ ($g_o, g_e < 0$). Three coupled dynamic programming matrices track match/mismatch ($M$), deletion in Sequence 2 ($I_x$), and deletion in Sequence 1 ($I_y$):

$$I_x(i, j) = \max\begin{cases} M(i-1, j) + g_o \\ I_x(i-1, j) + g_e \\ I_y(i-1, j) + g_o \end{cases}, \qquad I_y(i, j) = \max\begin{cases} M(i, j-1) + g_o \\ I_y(i, j-1) + g_e \\ I_x(i, j-1) + g_o \end{cases}$$

For **Needleman–Wunsch** (global):

$$M(i, j) = s(a_i, b_j) + \max\!\big(M(i-1, j-1),\; I_x(i-1, j-1),\; I_y(i-1, j-1)\big)$$

For **Smith–Waterman** (local), scores are floored at zero:

$$M(i, j) = \max\!\Big(0,\; s(a_i, b_j) + \max\!\big(M(i-1, j-1),\; I_x(i-1, j-1),\; I_y(i-1, j-1)\big)\Big)$$

where $s(a_i, b_j)$ is the DNA match/mismatch score or the NCBI BLOSUM62 log-odds substitution score.

### 2. Windowed Dot Plot Stringency

A dot is plotted at coordinate $(i + \lfloor w/2 \rfloor, j + \lfloor w/2 \rfloor)$ whenever the sliding window of length $w$ satisfies:

$$\sum_{k=0}^{w-1} \mathbf{1}\!\left[a_{i+k} = b_{j+k}\right] \ge t$$

For DNA sequences, evaluating the same criterion against the reverse complement $\overline{b}$ reveals inverted repeats and inversions along anti-diagonals.

---

## Running Locally

Open `index.html` in a browser or serve locally:

```bash
python -m http.server 8000
```

## License

MIT License — developed by Sefa Yılmaz (`sefayilmaz-bio`).
