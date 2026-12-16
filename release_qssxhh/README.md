# Uniform Exponential Two-Point Chowla Conjecture in Characteristic Three

**Author:** Zihao Shen (University of Oxford, `zihao.shen@bnc.ox.ac.uk`)  
**Date:** December 16, 2026  
**Status:** Working preprint (not yet externally peer-reviewed; not yet formalized in Lean 4)

---

## Overview

Building upon Part I of Luo–Du–Wang (*Hexagon Math* `2612.02389v1`, repository snapshot `57ae778`, which established exponential two-point Chowla cancellation over $\mathbb{F}_3[T]$), this repository establishes **unconditional exponential cancellation for the two-point Chowla and Goldbach-reflection correlations** of the Möbius function $\mu$ and the Liouville function $\lambda_{\mathrm{L}}$ over **every finite field of characteristic three** $\mathbb{F}_{3^k}[T]$ ($k \ge 1$), with **decay exponents and large-degree prefactors completely uniform in $q = 3^k$**.

In particular, this upgrades all four proper characteristic-three extension fields $\mathbb{F}_9, \mathbb{F}_{27}, \mathbb{F}_{81}, \mathbb{F}_{243}$ left open by large-$q$ monodromy methods from the polynomial bound $O_q(n^{-1/500})$ (Part II of Luo–Du–Wang) to full $q$-uniform exponential decay:
$$\left|q^{-n}\sum_{f \in \mathcal{M}_n} \psi(f - T^n)\, g_1(f)\, g_2(\lambda f + h)\right| \le C_{\mathrm{unif}}\, q^{-c_0 (n - n_0)_+}$$
uniformly over all $q = 3^k$ ($k \ge 1$), $n \ge 1$, $\lambda \in \mathbb{F}_q^\times$, nonzero $h \in ((1-\lambda)T^n + \mathbb{V}_n)\setminus\{0\}$, unitary additive characters $\psi$, and all four mixed pairs $(g_1, g_2) \in \{\mu, \lambda_{\mathrm{L}}\}^2$.

### Key Contributions

1. **Four structural characteristic-three extension mechanisms (K1–K4)** resolving every step where $c^3 = c$ or $q = 3$ fails in proper extensions $\mathbb{F}_{3^k}$ ($k \ge 2$):
   - **K1:** Inverse-Frobenius Hankel recurrence twisting $p(T) = \prod_{e=0}^2 (p_e^{\mathrm{rec}})^{\mathrm{Fr}^{-1}}(T)$ in the low-rank Hankel elimination lemma.
   - **K2:** Inverse-Frobenius $\mathbb{F}_q$-linearization $g(u) = \mathrm{Fr}^{-1}(\ell(u^3))$ restoring codimension-$\le 1$ $\mathbb{F}_q$-hyperplanes in the composite-modulus twisted Burgess moment.
   - **K3:** Absolute-trace residue duality $\mathbf{e}_q([D]_B) = \exp(\frac{2\pi i}{3}\operatorname{Tr}_{\mathbb{F}_q/\mathbb{F}_3}([D]_B))$ for arbitrary nonzero moduli $B$, general-$\mathbb{F}_q$ Pellet–Wronskian factorization, and an all-$q$ static-axis obstruction family.
   - **K4:** General-$q$ Liouville square-divisor anti-difference identity with exact sum $q^2(q+1)/(q-1)^3 \le 9/2$.
2. **Full $q$-uniformity & mixed-pair strengthening (§8 of `main.pdf`, §12 of `main_zh.pdf`):**
   - Uniform macroscopic bilinear triangle $18(d+e) \le (1-\eta)n$ and individual coprime progressions $19(d+e)+6\min(d,e) \le (1-\eta)n$ for all four pairs $(g_1, g_2) \in \{\mu, \lambda_{\mathrm{L}}\}^2$.
   - Enlarged admissible linear-form slope range $\alpha < 1/42$ for mixed pairs with joint divisor weights.
   - Sharpened unweighted four-factor Selberg sieve bound $O_\sigma(((1 + \log_q n)/n)^4)$ on $[0, 1/6 - \sigma]^2$ (yielding $O_\sigma(n^{-4})$ whenever $q \ge n$), with explicit $O(n^{63} q^{-Y_0/2})$ remainder control.
3. **Wiener-algebra automatic-sequence / digit-constraint applications (Corollary 1.5):**
   - Exponential two-point cancellation along arbitrary linear constraints and non-squarefree moduli of degree up to $(c_q - \eta)n$, exponentially sparse missing-block Cantor sets in base $q^L$, and full-length two-sided unbordered forbidden-word and sparse-trigger parity constraints.

---

## Repository Contents

| Path | Description |
|---|---|
| `paper/main.pdf` / `paper/main.tex` | Complete 46-page English manuscript (compiled with `pdflatex`, 0 errors/warnings/overfulls). |
| `paper/main_zh.pdf` / `paper/main_zh.tex` | Complete 56-page Chinese companion manuscript (compiled with `xelatex`, 0 errors/overfulls). |
| `scripts/verify_2A_final_tex_check.py` | Pure-Python exact-arithmetic verification suite parsing `paper/main.tex` (8/8 PASS, 1,908 assertions across $\mathbb{F}_3, \mathbb{F}_9, \mathbb{F}_{27}, \mathbb{F}_{81}, \mathbb{F}_{243}$). |
| `scripts/verify_uniform.py` | Exact integer checks for Section 8 / Section 12 Selberg weights, local divisor moments, Schur cutoffs, parity-support examples, and TeX cross-reference integrity. |
| `scripts/verify_2A_core_lemmas.py` | Standalone finite-field verification of core mechanisms K1–K4 over $\mathbb{F}_9[T]$ and $\mathbb{F}_{27}[T]$. |
| `SHA256SUMS.txt` | SHA-256 checksums for all manuscript and script files. |

---

## Reproducing the Verification Scripts

All scripts require only **Python 3.10+** (standard library only, no third-party dependencies):

```bash
python scripts/verify_2A_final_tex_check.py
python scripts/verify_uniform.py
python scripts/verify_2A_core_lemmas.py
```

To recompile the manuscripts locally (TeX Live 2023+):

```bash
# English manuscript
cd paper && pdflatex main.tex && pdflatex main.tex && pdflatex main.tex

# Chinese companion manuscript
cd paper && xelatex main_zh.tex && xelatex main_zh.tex && xelatex main_zh.tex
```

---

## Provenance, Relation to v0.3.0 (`5b0ce55`), and Honest Disclaimer

- **Architectural Baseline (v0.2.0 / `57ae778`):** The core Part I architecture (Frobenius cube-branch packing, moving Wronskian witnesses, 4D value–derivative jet completion, 2D Laurent torus sums, composite-modulus twisted Burgess moments, four-branch single-row Selberg assembly, and small-slope Liouville/Schur transfers) originates in Part I of Z. Luo, C. Du, and H. Wang, *Two independent proofs of the two-point Chowla conjecture in characteristic three*, Hexagon Math `2612.02389v1` ([https://hexagonmath.org/abs/2612.02389](https://hexagonmath.org/abs/2612.02389), snapshot `57ae778` at [https://github.com/429349613/fq-char3-two-point-chowla](https://github.com/429349613/fq-char3-two-point-chowla), CC BY 4.0).
- **Relation to Subsequent v0.3.0 (`5b0ce55`) Companion Preprints:** In the subsequent `v0.3.0` update ([snapshot `5b0ce55`](https://github.com/429349613/fq-char3-two-point-chowla/blob/5b0ce5551471475fe798567d15c7ba88207220fb/README.md)), C. Du, H. Wang, and Z. Shen posted companion preprints including fixed-field exponential Chowla cancellation over $\mathbb{F}_{3^k}[T]$ alongside $\mathbb{F}_3[T]$ Goldbach/Cartier-slice almost-prime results and odd-characteristic one-sided shifted-prime estimates. Relative to `5b0ce55`, the distinctive contributions of this self-contained repository are:
  1. **Full $q$-uniformity** across all $q = 3^k$ ($k \ge 1$) of decay exponents, shifted large-degree prefactors, divisor bounds, and the sharpened four-factor Selberg bound $O_\sigma(((1+\log_q n)/n)^4)$ (yielding $O_\sigma(n^{-4})$ for $q \ge n$);
  2. **Arbitrary $\lambda \in \mathbb{F}_q^\times$** (covering both Chowla shifts $\lambda = +1$ and Goldbach reflections $\lambda = -1$) and **all four mixed pairs $(g_1, g_2) \in \{\mu, \lambda_{\mathrm{L}}\}^2$** with joint divisor weights, individual coprime progressions, and enlarged linear-form slope range $\alpha < 1/42$ (§8 of `main.pdf`, §12 of `main_zh.pdf`);
  3. **Wiener-algebra automatic-sequence, missing-block Cantor, and two-sided unbordered forbidden-word / parity correlation theorems** (Corollary 1.5).
- **AI Assistance:** AI systems (Gemini/Antigravity and OpenAI Codex/GPT) assisted in mathematical derivation, internal adversarial auditing, LaTeX typesetting, and exact finite-field verification scripting.
- **Verification Boundaries:** The Python scripts check finite algebraic identities, exact small-degree tables, and transcribed constants; no finite computation can certify an asymptotic theorem. This repository contains a working preprint that has **not** yet undergone external peer review or Lean 4 formalization of the $\mathbb{F}_{3^k}[T]$ extension.

---

## 简介（中文）

本仓库在 Luo–Du–Wang（Hexagon Math `2612.02389v1`，提交 `57ae778`）三元域 $\mathbb{F}_3[T]$ 第一部分架构的基础上，通过逆 Frobenius Hankel 消元（K1）、逆 Frobenius $\mathbb{F}_q$-线性化（K2）、绝对迹留数对偶与全 $q$ 障碍族（K3）及一般 $q$ Liouville 反差分恒等式（K4），将特征三二点 Chowla 与 Goldbach 反射相关的无条件指数抵消完整推广至**全部特征三有限域 $\mathbb{F}_{3^k}[T]$（$k \ge 1$）**。注：上游仓库后续 `v0.3.0`（提交 `5b0ce55`）中由 Du、Wang 与本作者合著的伴随预印本亦给出了固定特征三扩域的指数 Chowla 及 $\mathbb{F}_3[T]$ 近素数/Cartier 切片结果；相对而言，本自包含仓库的独立核心增量在于**全 $q=3^k$ 一致常数与 $O_\sigma(((1+\log_q n)/n)^4)$ 筛界**、**任意 $\lambda \in \mathbb{F}_q^\times$（含 Goldbach 反射）与四种 $\{\mu,\lambda_{\mathrm{L}}\}^2$ 混合除数权/$\alpha<1/42$ 斜率加强**，以及 **Wiener 代数自动序列/禁词推论**。仓库包含 46 页英文主稿（`paper/main.pdf`）、56 页中文伴随版（`paper/main_zh.pdf`）及全部纯 Python 精确有限域验证脚本。本文为预印工作稿，尚未经过外部同行评审或扩域部分的 Lean 4 形式化验证。
