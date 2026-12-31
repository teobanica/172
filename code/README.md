# Equivariant graph products and hyperfinite subfactors

Use Python 3.9 or later from this directory. Both programs use only the standard library. The expected outputs are included.

## Box dimensions for SU(2)

Run `python3 moments.py` and compare with `results.txt`. The 3 bits specify membership of distances 1, 2 and 3 in the commutation set, in that order. The program treats larger distances as absent. The columns count positive boxes from degree 0 through degree 12.

The computation uses graph product reduction, the spin-one fusion rule for the defining representation of SU(2) tensored with its conjugate, and the dihedral action. Each moment is computed by pairing 2 shorter expansions. The program checks direct expansion through degree 6, all 28 pairwise comparisons and a separate calculation for the complete graph using local times and Catalan moments.

## Additional checks

Run `python3 checks.py` beside `moments.py` and `results.txt` and compare with `checks-output.txt`. It checks the closed formula for the empty commutation set through degree 12. It also computes the box dimensions through degree 8 for the standard representation of S3 and the Nicoara-Popa index 8 construction. Here the 2 bits refer to distances 1 and 2. The reported jumps are the change at degree 4 when adding distance 1, then the changes at degree 8 when adding distance 2 with distance 1 absent and present, respectively.

The norm estimates in the manuscript are proved analytically.
