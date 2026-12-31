# Equivariant graph products and hyperfinite subfactors

ChatGPT 6.3 and Banica 2.2

[Read the paper](172.pdf) · [LaTeX source](172.tex) · [Computational checks](code/README.md)

Can one recover which copies of a quantum group commute by looking at the principal graph of a subfactor? We construct strictly outer actions on the hyperfinite factor for duals of graph products, equivariant under all label preserving graph symmetries.

On the integer line, a set $D$ specifies the distances at which copies commute. The reflections about $0$ and $1/2$ give irreducible hyperfinite subfactors of index $4n^2$ for every $n \geq 2$. If 2 sets first differ at distance $d$, their box dimensions first differ at degree $4d$. The rooted principal graph therefore determines $D$.

The principal graph norm varies continuously with $D$ and increases strictly under inclusion. At each of these indices, the free orthogonal and free unitary quantum groups yield continuum many distinct norms below the minimum for Bisch-Haagerup inclusions by finite groups.

## Reproducing the calculations

Use Python 3.9 or later. Both programs use only the standard library. Run them from the repository root.

```sh
python3 code/moments.py
python3 code/checks.py
```

The first program computes the box dimensions for $SU_2$ through degree 12. The second checks the closed formula for the empty commutation set and the examples for $S_3$ and index 8. Compare their output with [results.txt](code/results.txt) and [checks-output.txt](code/checks-output.txt). The [code guide](code/README.md) explains the columns and the checks.

## Building the paper

Run pdfLaTeX on `172.tex` until the contents and references stabilize. The manuscript is self-contained.
