# The Goldbach problem for automatic sequences I

Zihao Shen (University of Oxford)

Preprint on Zenodo, with these computations: https://doi.org/10.5281/zenodo.24819962

This repository contains the paper and the computations behind its numerical appendix.

- `paper/The_Goldbach_problem_for_automatic_sequences_I.pdf` is the paper.
- `computations/` holds the scripts, logs and data for the numerical evidence in Appendix B and in the numerical remarks of Section 2. `computations/MANIFEST.md` lists every file with its checksum, how to run it, and which statement of the paper it supports.

## About the paper

We introduce the Goldbach problem for automatic sequences: given automatic sequences *a*, *b* and values *c*, *c′*, represent a large integer *N* as *p* + *p′* with primes *p*, *p′*, *a*(*p*) = *c* and *b*(*p′*) = *c′*.

- **Theorem A.** For every large *N*, the number of primes *p* < *N* with *a*(*N* − *p*) = *c* equals an explicit main term up to *o*(π(*N*)).
- **Theorem B.** With both summands prime, the expected count holds up to *o*(*X*/log² *X*) for all *N* ≤ *X* outside a set of density zero.
- **Theorem C.** With three prime summands, *N* = *p*₁ + *p*₂ + *p*₃ with *a*ᵢ(*p*ᵢ) = *c*ᵢ, the expected count holds up to *o*(*N*²/log³ *N*) for every large *N*; the ternary local obstructions are only congruences and leading-digit conditions.

The main terms count the digital conditions and the small primes jointly. Their zero sets, the digital local obstructions, are computed by finite automata. We conjecture that, outside these obstructions and up to a thin set, every large *N* is represented with the expected asymptotic. For *a* = *b* ≡ 1 this is the binary Goldbach conjecture.

## About the computations

**No step of any proof in the paper uses a computer.** The computations are numerical evidence for the conjectures and consistency checks only.

Every count is an exact integer computation. All scripts use only the Python standard library. Run each one from inside `computations/` with

```
python -I <script>
```

Some scripts take arguments, which are described in each script's header. The runs up to 10^8 take hours.
