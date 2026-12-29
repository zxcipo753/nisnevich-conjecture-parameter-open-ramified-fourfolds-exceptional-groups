# Generically trivial torsors for split simply connected groups of types E6, E7 and E8 on principal opens of regular local fourfolds

**Qian Peng and Peiwei Wu** · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

[Original release under the earlier title](https://doi.org/10.5281/zenodo.25735168)

## Result

Let $R$ be a four-dimensional Noetherian regular local ring with fraction field $K$. For each nonzero nonunit $f$ and each split simply connected group $G$ of type $E_6$, $E_7$ or $E_8$, Theorem 1.1 proves

$$
\ker\big(H^1(R[1/f],G) \longrightarrow H^1(K,G)\big)=\{1\}.
$$

Thus a torsor admitting a section over $K$ admits one over $R[1/f]$. This includes a regular parameter $t$, arbitrary ramification in mixed characteristic and non-Henselian rings. The assertion concerns the neutral fibre. No extension of the torsor over $R$ is assumed.

For a regular parameter, the theorem answers [Česnavičius’s formulation in §3.4.1](https://arxiv.org/pdf/2201.06424#page=23) for these groups in dimension four. It also implies [Nisnevich’s original Conjecture 1.3](https://courant.nyu.edu/~nisnevic/articles/yncr21.pdf#page=2), since a Zariski locally trivial torsor is generically trivial.

The [threefold paper](https://doi.org/10.5281/zenodo.25735172) treats an open of dimension at most two. In dimension three a reflexive module can fail to be locally free at a closed point. The present proof works independently of the threefold result. It leaves one position of a flag undetermined at height two and two adjacent positions at height three. The choices then take place in ranks three and four, respectively.

## Guide to the proof

- Theorem 1.2 and Section 3 construct a partial flag with derived Levi $\mathrm{SL}_3$. A basis of an associated vector bundle need not respect the tensors defining the exceptional group. The proof uses rank-four cancellation after enlargement to $\mathrm{SL}_4$ and is independent of [Li’s freeness theorem for parameter opens](https://arxiv.org/abs/2610.13469).
- Sections 4 and 5 connect flags over a punctured local scheme. Figure 1 shows both arcs of the Weyl fan in type $E_8$.
- Section 6 uses an Artin–Rees estimate for a changing matrix to realize the local moves on the original scheme.
- Section 7 gives a criterion for a single move and a ramified example requiring exactly three, four or five moves, depending on the type.

## Reproducibility

Run the following commands in this directory. The script uses only the Python 3 standard library. Tectonic builds the paper from the single source file, including the diagram and bibliography.

```sh
python3 verify.py
tectonic main.tex
```

The script checks the root systems, the six arcs, opposition at interior rays, the short Weyl words and the upper bounds in Section 5.5. The last column below gives the lengths of the explicit sequences in Proposition 7.2.

| Type | Roots | Height-two bound | Height-three bound | Example length |
| --- | ---: | ---: | ---: | ---: |
| E6 | 72 | 802 | 123 | 3 |
| E7 | 126 | 7,152 | 1,031 | 4 |
| E8 | 240 | 64,791 | 9,272 | 5 |

For a fixed maximal singular subspace in the eight-dimensional hyperbolic space over the binary field, the script tests all 120 singular lines outside this subspace and 7,680 ordered pairs of vectors in the associated hyperplanes. It also checks 80 single-row perturbations, five orders in the precision-loss example and 131 correction steps for 32 matrix perturbations over a finite ramified quotient.

The script checks the inclusions in the explicit flag sequences. Their minimality follows from the Plücker coordinates in the paper. Avoidance, descent in twisted residues, the general approximation argument and the cohomological conclusion are proved in the manuscript. The finite calculations do not certify the general theorem.
