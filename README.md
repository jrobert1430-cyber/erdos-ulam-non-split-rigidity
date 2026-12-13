# A Sharp $S$-Integer Generalization of the Erdős–Anning Theorem and Unconditional Non-Split Rigidity on Distance Surfaces

[![Live Summary](https://img.shields.io/badge/GitHub%20Pages-Live%20Summary-38bdf8?style=flat-square)](https://jrobert1430-cyber.github.io/erdos-ulam-non-split-rigidity/)
[![Verification](https://img.shields.io/badge/verify%2Fverify.py-6%2F6%20Suites%20Pass%20(0%20Floats)-4ade80?style=flat-square)](verify/verify.py)
[![Paper](https://img.shields.io/badge/Manuscript-paper%2Fmain.pdf-a78bfa?style=flat-square)](paper/main.pdf)

**Author:** Josh Roberts  
**Repository:** https://github.com/jrobert1430-cyber/erdos-ulam-non-split-rigidity  
**Live Project Page:** https://jrobert1430-cyber.github.io/erdos-ulam-non-split-rigidity/

> [!IMPORTANT]
> **Plain-English Bottom Line:** Every non-collinear rational-distance set of squarefree area characteristic $k \ge 1$ embeds inside $K = \mathbb{Q}(\sqrt{-k})$. Whenever a prime $p$ **does not split** in $K$, the circular points at infinity $I, J = [1 : \pm\sqrt{-k} : 0]$ are not $\mathbb{Q}_p$-rational, locking $p$-adic distance ratios to $\pm 1$ and forcing multi-anchor general-type distance surfaces to collapse to finite intersections of hyperbolas. This yields an unconditional elementary multi-anchor finiteness bound (allowing infinitely many varying non-split primes), a sharp split-vs-non-split $\mathbb{Z}_S$ Erdős–Anning dichotomy (`Line + 2` / `Line + 1` vs. dense $\mathbb{Z}[1/p]$-circles), exact circle rigidity for *all* finite $S$, and complete exact $\mathbb{Z}[x,y]$ determinations on four concrete general-type surfaces ($B_4, A_4, D_4, A_6$).

![Overview](figures/overview.svg)

## Summary of Main Results

Exploiting the Galois obstruction at the circular points at infinity $I, J = [1 : \pm\sqrt{-k} : 0]$ for primes that do not split in $K = \mathbb{Q}(\sqrt{-k})$, we prove four unconditional theorems:

1. **Master Multi-Anchor Non-Split Finiteness (Theorem 2.2):** Completely elementary finiteness bound $|\mathcal{X}(A_1,\dots,A_N; r)| \le 4\binom{2^{r+1}+1}{3}(2M_0 D + 1)^2$ for $N = 2^{r+1}+1$ non-collinear anchors (or $2^r+2$ in strong general position for $r \ge 1$), allowing infinitely many varying non-split primes and unbounded prime powers with $\omega(\operatorname{den}(d_1)) \le r$. Here $D = \max_{i,j}|A_i A_j|$ and $M_0 = \prod_{p \in \mathcal{P}_{\mathrm{anch}}} p^{C_0(p)}$ depends solely on $k$ and $A_1,\dots,A_N$.
   - *Corollary 2.3:* Any dense rational-distance set of characteristic $k$ must either have $\sup_{P,Q}\omega(\operatorname{den}(|P-Q|)) = \infty$, or have primes splitting in $\mathbb{Q}(\sqrt{-k})$ divide distance denominators infinitely often.
2. **Sharp** $\mathbb{Z}_S$ **Erdős–Anning Dichotomy (Theorem 3.1):** If no $p \in S$ splits in $\mathbb{Q}(\sqrt{-k})$, every infinite non-collinear $\mathbb{Z}_S$-distance set lies on a line plus $\le 2$ ($k=1$, mirror pair across $L$) or $\le 1$ ($k>1$) points (both sharp; closed, discrete, and elementary when $|S|=1$, with $X \cap L$ dense in $L$ iff $|S| \ge 2$). Conversely, if any $p \in S$ splits in $\mathbb{Q}(\sqrt{-k})$, there exists an infinite $\mathbb{Z}[1/p]$-distance set of characteristic $k$ dense on a circle of radius $1/\sqrt{k}$.
3. **Exact Circle Rigidity over** $\mathbb{Z}_S$ **for All Finite** $S$ **(Theorem 3.2):** For *every* finite $S$ (split or non-split), any $\mathbb{Z}_S$-distance set meeting a circle $C$ with center $O$ infinitely often satisfies $X \subset C \cup \{O\}$ ($k=1$) or $X \subset C$ ($k>1$), both sharp (contrasting with $\mathbb{Q}$, where circle inversion of Huff's line $+ 4$ configuration yields up to 4 points outside $C \cup \{O\}$).
4. **Concrete General-Type Surface Determinations (Section 4):** Complete exact $\mathbb{Z}[x,y]$ determinations across all non-split primes ($p \in \{2\} \cup \{4m+3\}$) and arbitrary prime powers ($M_0 = 2$) for $B_4, A_4, D_4$ ($r=1$) and $A_6$ ($r=2$, $1{,}869$ conic pairs):

| Anchor Set $A \subset \mathbb{Z}^2$ (Strong GP) | $r$ | Conic Pairs Checked | Complete Exact Set $\mathcal{X}(A; r)$ |
| :--- | :---: | :---: | :--- |
| $B_4 = \{(0,0),(1,0),(0,1),(2,5)\}$ | $1$ | $201$ | $\emptyset$ ($0$ points; $3$ raw $\mathbb{Q}$-points filtered) |
| $A_4 = \{(0,0),(1,0),(0,1),(2,3)\}$ | $1$ | $141$ | $\{(3/4, 0),\; (0, -3/4)\}$ |
| $D_4 = \{(0,0),(1,0),(0,1),(3,5)\}$ | $1$ | $216$ | $\{(-3/4, 0),\; (15/8, 0)\}$ ($3$ raw $\mathbb{Q}$-points) |
| $A_6 = \{(0,0),(1,0),(0,1),(-1,1),(1,-2),(2,-3)\}$ | $2$ | $1{,}869$ | $\emptyset$ ($0$ raw $\mathbb{Q}$-intersections) |

## Repository Layout

| Path | Description |
| :--- | :--- |
| `paper/main.tex`, `paper/main.pdf` | Research manuscript, complete proofs, bibliography (`references.bib`, `main.bbl`) |
| `verify/verify.py` | Standalone zero-float (`int`, `Fraction`, SymPy `ZZ`/`QQ`) verification suite (6 suites) |
| `figures/overview.svg`, `docs/overview.svg` | High-contrast dark-mode overview diagram |
| `docs/index.html` | Static GitHub Pages summary site |
| `CITATION.cff`, `LICENSE` | Citation metadata and dual license (Apache-2.0 code / CC-BY-4.0 manuscript) |

## Assumptions, Verification & How to Challenge / Reproduce

### Reproduction Commands

Requires Python 3 and SymPy (`pip install sympy` or `uv run --with sympy`). Runtime is $\approx 4.2\text{--}5.0\,\text{s}$ with **zero floating-point arithmetic**:

```bash
python3 verify/verify.py
# Or without modifying the global Python environment:
uv run --with sympy python3 verify/verify.py
```

Running `verify/verify.py` deterministically executes all six verification suites:
1. **Suite 1:** Symbolic verification of the 3-anchor Cramer formulas ($\Delta_{23} = 4k(x_2\tilde{y}_3 - x_3\tilde{y}_2)$), unit-frame denominators ($B_2 = 1$), and the circle-inversion distance identity.
2. **Suite 2:** Exhaustive verification of the Key $p$-adic Non-Split Lemma (Lemma 2.1): exhaustive $\bmod\,8$ check at $p = 2$ ($k \equiv 1, 2, 3, 5, 6 \pmod 8$, plus split contrast $k \equiv 7 \pmod 8$), $45$ odd-inert $(p, k)$ pairs across $p \in \{3, 5, 7, 11, 13, 17, 19, 23\}$, and $21$ high-valuation stress points across all 4 non-split regimes.
3. **Suite 3:** Symbolic discriminants for Circle Rigidity ($R^4 w^2(R^2 - |w|^2)^2$) and Line Rigidity ($16 b_1^2 b_2^2 ((a_1-a_2)^2 + (b_1-b_2)^2)^2 ((a_1-a_2)^2 + (b_1+b_2)^2)^2$).
4. **Suite 4:** Six split-prime dense-circle constructions (`11` points, `55/55` pairs in $\mathbb{Z}[1/p]$, including $h_K = 2, 3$ and cube-lifting at $k=11$, plus center $O=(0,0)$ at $p=5, k=1$) and six non-split `Line + 2` ($k=1$) and `Line + 1` ($k=3,7,10$) sharpness constructions.
5. **Suite 5:** Complete exact $\mathbb{Z}[x,y]$ determinations for $B_4$, $A_4$, and $D_4$ ($r=1, M_0=2$).
6. **Suite 6:** Complete exact $\mathbb{Z}[x,y]$ determination for $A_6$ ($r=2, M_0=2$, $1{,}869$ conic pairs).

To recompile the manuscript locally (`paper/main.pdf`):

```bash
cd paper && pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
```

### Explicit Assumptions, Scope Boundaries & Audit Hooks

- **Where Erdős–Ulam Remains Open:** Primes splitting in $\mathbb{Q}(\sqrt{-k})$ make $I, J$ $\mathbb{Q}_p$-rational and allow asymmetric $p$-adic poles (realized on dense $\mathbb{Z}[1/p]$-circles in Theorem 3.1(iii)). Ruling out Zariski-dense rational points off lines and circles on $4$-anchor general-type surfaces unconditionally (without Bombieri–Lang) remains open.
- **Siegel–Mahler vs. Elementary Proof:** Theorem 2.2 and the $|S| = 1$ discreteness case of Theorem 3.1(i) are purely elementary; Theorems 3.1(i) (for $|S| \ge 2$) and 3.2 invoke Siegel–Mahler on smooth genus-$1$ curves whose discriminants are verified symbolically in Suite 3.
- **Zero-Blindspot Conic Solver (`solve_strong_gp_surface`):** For lattice sets $A \subset \mathbb{Z}^2$ containing $(0,0), (1,0), (0,1)$ in strong general position ($M_0 = 2$), `exact_rational_intersections_ZZ` explicitly handles $\deg_y = 0$ and leading-coefficient roots $\operatorname{lc}_y(x) = 0$ before univariate factorization over $\mathbb{Z}[x]$.
- **How to Falsify / Audit:** Any proposed counterexample can be checked directly against `is_split_in_Q_sqrt_neg_k`, `exact_sqrt_frac`, and `solve_strong_gp_surface` in `verify/verify.py`, or by feeding candidate $(x, y) \in \mathbb{Q}^2$ directly into the distance-denominator and $\omega(\operatorname{den}(d_1)) \le r$ predicates.

## AI-Assistance Disclosure

In preparing this research note and exact verification suite, the author used custom locally trained reasoning models and an automated verification harness developed by the author, alongside general-purpose large language model assistants (Gemini and Claude), to assist with literature cross-checking, algebraic proof structuring, and SymPy verification engineering. Every mathematical claim is deterministically verified by `verify/verify.py`; no LLM or external service is required to reproduce any result.

## License

Dual-licensed: code and verification scripts under **Apache-2.0**, manuscript prose (`paper/`) under **CC-BY-4.0**. See `LICENSE`.
