# A Sharp $S$-Integer Generalization of the Erdős–Anning Theorem and Unconditional Non-Split Rigidity on Distance Surfaces

**Author:** Josh Roberts  
**Repository:** https://github.com/jrobert1430-cyber/erdos-ulam-non-split-rigidity

## Summary of Main Results

Exploiting the Galois obstruction at the circular points at infinity $I, J = [1 : \pm\sqrt{-k} : 0]$ for primes that do not split in $K = \mathbb{Q}(\sqrt{-k})$, we prove four unconditional theorems:

1. **Master Multi-Anchor Non-Split Finiteness (Theorem 2.2):** Completely elementary finiteness bound $|\mathcal{X}(A_1,\dots,A_N; r)| \le 4\binom{2^{r+1}+1}{3}(2M_0 D + 1)^2$ for $N = 2^{r+1}+1$ non-collinear anchors (or $2^r+2$ in strong general position), allowing infinitely many varying non-split primes and unbounded prime powers with $\omega(\operatorname{den}(d_1)) \le r$.
2. **Sharp $\mathbb{Z}_S$ Erdős–Anning Dichotomy (Theorem 3.1):** If no $p \in S$ splits in $\mathbb{Q}(\sqrt{-k})$, every infinite non-collinear $\mathbb{Z}_S$-distance set lies on a line plus $\le 2$ ($k=1$) or $\le 1$ ($k>1$) points (both sharp; discrete and elementary when $|S|=1$). Conversely, if any $p \in S$ splits in $\mathbb{Q}(\sqrt{-k})$, there exists a $\mathbb{Z}[1/p]$-distance set dense on a circle of radius $1/\sqrt{k}$.
3. **Exact Circle Rigidity over $\mathbb{Z}_S$ (Theorem 3.2):** For *every* finite $S$ (split or non-split), any $\mathbb{Z}_S$-distance set meeting a circle $C$ infinitely often satisfies $X \subset C \cup \{O\}$ ($k=1$) or $X \subset C$ ($k>1$).
4. **Concrete General-Type Surface Determinations (Section 4):** Complete exact $\mathbb{Z}[x,y]$ determinations for $B_4, A_4, D_4$ ($r=1$) and $A_6$ ($r=2$, $1{,}869$ conic pairs).

## Reproduction

```bash
python3 verify/verify.py
```

Requires Python 3 and SymPy (`pip install sympy`, runtime $\approx 4.2$\,s, zero floating-point arithmetic).

## AI-Assistance Disclosure

In preparing this research note and exact verification suite, the author used custom locally trained reasoning models and an automated verification harness developed by the author, alongside general-purpose large language model assistants (Gemini and Claude), to assist with literature cross-checking, algebraic proof structuring, and SymPy verification engineering. Every mathematical claim is deterministically verified by `verify/verify.py`; no LLM or external service is required to reproduce any result.

## License

Dual-licensed: code and verification scripts under **Apache-2.0**, manuscript prose (`paper/`) under **CC-BY-4.0**. See `LICENSE`.
