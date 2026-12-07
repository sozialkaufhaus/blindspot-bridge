# Origin and Mathematical Foundations

While `blindspot-bridge` is a pure bioinformatics tool (2-bit k-mer/minimizer scanning, Ensembl/UCSC/ENCODE REST integration, and formal Lean 4 verification), its algorithmic design originated from a 4-state mathematical and geometric exploration (`4state-nature-geometry`).

This document summarizes the three concrete technical ideas that carried over from that exploration into the genomics pipeline:

## 1. From a 4-State Model to 2-Bit Packing
Modeling discrete systems with four native states (`00`, `01`, `10`, `11`) rather than binary pairs maps directly to DNA nucleotides (`A = 00`, `C = 01`, `G = 10`, `T = 11`):
- 32 nucleotides fit losslessly into a single 64-bit integer register (`dna_2bit_scanner.py`).
- Watson-Crick base pairing (`A <-> T`, `C <-> G`) reduces to a single bitwise XOR/complement (`~x & 0b11`).
- These two properties—lossless bijection, bit-complement symmetry, and reverse-complement involution (`revComp (revComp seq) = seq`)—are formally proved in [`proofs/BlindspotCore.lean`](../proofs/BlindspotCore.lean).

## 2. From Number Sieves to an Evolutionary Filter Cascade
Just as prime and modular sieves (`level5_sieve.py`) separate invariant cores from background noise before expensive checks, `fast_genome_sieve.py` applies a 3-stage filter before touching any web API:
1. Intersect canonical 2-bit minimizers across all reference species (`--refs`).
2. Filter low-complexity repeats locally via Shannon entropy ($H \ge 1.65$).
3. Only pass surviving complex anchors to Ensembl, UCSC `phyloP`, ENCODE cCREs, RepeatMasker (`rmsk`), and ClinVar.

## 3. From 4D Torus Symmetry to Motif & Palindrome Detection
Analyzing sequence symmetry led directly to bitwise reverse-complement and palindrome scanning (`has_2bit_palindrome`, `find_palindromes`) to highlight inverted repeats and developmental transcription-factor binding cores (`MEIS`, `DLX/HOX`, `SOX/TCF`, `TATA`) inside conserved non-coding blindspots.
