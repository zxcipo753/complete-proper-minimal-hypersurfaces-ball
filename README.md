# Complete proper minimal hypersurfaces in a ball

**Peiwei Wu and Qian Peng** · December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff)

## Results

A complete minimal immersion in the unit ball can stay inside a smaller concentric ball. For a proper immersion, the image must approach the unit sphere along every sequence that leaves all compact subsets of the source.

**Theorem 1.** For each integer $n\ge 3$ there is a smooth complete proper minimal immersion

$$
\Phi\colon \mathbb D\times\mathbb S^{n-2}\longrightarrow B^{n+1}.
$$

Here $\mathbb D$ is the open unit disk. The immersion extends continuously to the closed disk times the sphere, with boundary values on $\mathbb S^n$. Given any $\varepsilon>0$, one can keep $\Phi(z,\omega)$ within $\varepsilon$ of $(0,0,\omega)$ on the whole compact product.

**Theorem 2.** For $n\ge 3$, let $\Omega\subset\mathbb R^2\times\mathbb R^{n-1}$ be a bounded $C^2$ domain invariant under $O(n-1)$ acting on the last factor. Choose any orbit where $(y,w)\mapsto |w|$ attains its maximum on $\overline{\Omega}$. In every neighborhood of this orbit there is a smooth complete equivariant minimal immersion of the same source, proper into $\Omega$, with a continuous extension taking the boundary into $\partial\Omega$.

## How the construction works

The proof rotates a disk profile about a two-plane. In [Møller’s construction](https://arxiv.org/abs/2612.41446), the direction of the oscillation varies along the circle. Proposition 7 keeps this angular dependence and computes the normal displacement through second order. For a perturbation of size $d$ with leading tangent displacement of length $a$, the squared radius in the ball gains $a^2$ from the tangent displacement and $(n-2)a^2/2$ from the normal displacement. The absolute error is $O(d^3)$ uniformly on the closed disk.

Lemma 9 adapts the fixed boundary comparison of [Alarcón, Drinovec Drnovšek, Forstnerič and López, Lemma 4.2](https://doi.org/10.1112/plms/pdv044). Each block of small oscillations adds at least $1/1024$ to the intrinsic crossing distance while keeping the entire profile close to the profile at the start of the block. The profiles converge uniformly on the closed disk. The spinors converge on compact subsets of the open disk and become unbounded along every ray.

## Reproduce the finite checks

Use Python 3 with SymPy. From the repository root, run

```sh
python3 -m pip install sympy
python3 -B verify.py
```

The script checks the spinor identities, radial powers and coefficients, weighted kernel identities and affine deficit bounds symbolically. It tests the height bound for 30 pairs of dimension and Hessian bound. For each pair it evaluates the two ceilings in Lemma 9 at 12 stages, giving 360 exact arithmetic tests of the block length. A successful run ends with `All finite checks passed.`

The proofs of the operator estimates, existence of solutions, convergence, completeness and properness are analytic. The script does not construct a limiting immersion.

To rebuild the paper with [Tectonic](https://tectonic-typesetting.github.io/), run `tectonic main.tex`.

## Citation and license

Peiwei Wu and Qian Peng. *Complete proper minimal hypersurfaces in a ball*. Preprint, 2026. [Repository](https://github.com/zxcipo753/complete-proper-minimal-hypersurfaces-ball).

The paper and accompanying files are distributed under [Creative Commons Attribution 4.0 International](LICENSE).
