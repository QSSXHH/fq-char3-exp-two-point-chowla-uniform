# Uniform Same-Degree Prime Pairs and Binary Goldbach over All Fixed Odd Finite Fields $\mathbb{F}_q[T]$

# 全奇特征固定有限域 $\mathbb{F}_q[T]$ 上的同次双素数与二元哥德巴赫一致渐近成稿导读

---

## 1. Overview / 论文总览

This directory contains the publication-grade LaTeX manuscript (`amsart`, `pdflatex`-compatible) and the accompanying zero-float Python verification package establishing universal existence, high-precision two-sided uniform asymptotics, and exact $1 + o(1)$ asymptotics for same-degree monic prime pairs $(P, \lambda P + h) \in \mathcal{P}_n^2$ over **every** fixed finite field $\mathbb{F}_q$ of odd characteristic ($q = p^f$, $p \ge 3$, $f \ge 1$), uniformly over all unit slopes $\lambda \in \mathbb{F}_q^\times$ and all admissible shifts $0 \ne h \in (1 - \lambda)T^n + V_n$ (simultaneously unifying same-degree twin primes $\lambda = 1$ and same-degree binary Goldbach representations $\lambda = -1$).

本目录存放面向期刊投递标准的英文 LaTeX 成稿（`amsart`、`pdflatex` 兼容）与配套零浮点 Python 验证包，针对**全部**奇特征固定有限域 $\mathbb{F}_q[T]$（$q = p^f,\ p \ge 3,\ f \ge 1$）、全部单位斜率 $\lambda \in \mathbb{F}_q^\times$ 及全部容许移位 $0 \ne h \in (1-\lambda)T^n + V_n$（同时统一同次孪生素数 $\lambda = 1$ 与同次二元哥德巴赫 $1+1$ 猜想 $\lambda = -1$），给出存在性、高精度双侧一致渐近以及大范围精确 $1 + o(1)$ 渐近定理。

Let
$$\mathcal{E}(q) := \limsup_{n \to \infty} \sup_{\lambda \in \mathbb{F}_q^\times} \sup_{0 \ne h \in (1-\lambda)T^n + V_n} \left|\frac{n^2 N_{n,\lambda}(q; h)}{q^n \mathfrak{S}_q(h)} - 1\right|.$$

### Main Theorems / 三大核心定理

| Theorem | Scope / 覆盖范围 | Certified Result / 核心结论 | Verification Script / 认证脚本 |
|---|---|---|---|
| **Theorem 1.1** (`thm:universal-odd`) | All fixed odd $q = p^f$ ($p \ge 5$, all $f \ge 1$) | **Universal**: $\mathcal{E}(q) \le \mathbf{0.002154}$ ($>99.7846\%$ two-sided accuracy); **$p = 5$**: $\mathcal{E}(5^f) \le \mathbf{0.00001190}$ ($>99.99881\%$); **$p = 7$**: $\mathcal{E}(7^f) \le \mathbf{0.00007229}$ ($>99.99277\%$); plus 16-row table across $p \in \{5, 7, 11, 13, 17, 19, 23, 29, 43\}$ | `verify/AG51_verify.py` |
| **Theorem 1.2** (`thm:char3-exact`) | All fixed characteristic-$3$ fields $q = 3^k$ ($k \ge 1$) | **Exact** $\mathcal{E}(3^k) = 0$ ($1 + o_q(1)$ uniformly in all $\lambda \in \mathbb{F}_{3^k}^\times$ and $0 \ne h \in (1-\lambda)T^n + V_n$, including $h' = 0$) | `verify/check_regions.py` |
| **Theorem 1.3** (`thm:med-large-odd`) | Medium & large odd prime powers ($p \ge 5$) | **(1) Zero Paper~17**: exact $\mathcal{E}(q) = 0$ for all $q \ge \mathbf{1087}$ (all $p \ge 5$) and $q = \mathbf{625}$; **(2) Pure-diagonal (`CERT AG46-DIAG709`)**: exact $\mathcal{E}(q) = 0$ for all $q \ge \mathbf{709}$ (zero narrow-diagonal shift) and $q = 625$ ($82/215$ odd fields $< 1277$ cleared, leaving $133$ fields); sharp single-fiber No-Go wall at $q = 701$ strictly in $(701.40, 701.41)$ | `verify/ag46_709_cert.py` |

**Corollary 1.4 (`cor:universal-existence`)**: For **every** fixed odd finite field $\mathbb{F}_q$ ($p \ge 3$), all $n \ge n_0(q)$, all $\lambda \in \mathbb{F}_q^\times$, and all admissible $h$,
$$0.997846\,\frac{q^n}{n^2}\,\mathfrak{S}_q(h) \le N_{n,\lambda}(q; h) \le 1.002154\,\frac{q^n}{n^2}\,\mathfrak{S}_q(h).$$

---

## 2. Directory Structure / 目录结构

```text
paper_all_odd_fq/
├── main.tex                     # Master LaTeX file / 主控文件
├── preamble.tex                 # Shared AMS packages, theorem environments, macros / 宏包与环境配置
├── references.bib               # BibTeX database / 参考文献库
├── sec1_intro.tex               # §1 Introduction, main theorems & landscape / 引言与三大主定理
├── sec2_setup_inputs.tex        # §2 Notation, measure framework, universal inputs / 记号与上游输入
├── sec3_universal_odd_bound.tex     # §3 Universal <= 0.002154 bilinear kernel & reweighting / 全奇域统一上界
├── sec4_char5_char7_refinements.tex # §4 Char 5 (<= 0.00001190) & Char 7 (<= 0.00007229) refinements / 特征5与7强化
├── sec5_char3_extensions.tex    # §5 Theorem 1.2: Exact 1+o(1) for all F_{3^k}[T] / 特征3全扩域完整证明
├── sec6_medium_large_odd_q.tex  # §6 Theorem 1.3: Zero-Paper-17 q>=1087, Coupled CSM, Paired Toric & DIAG709 / 中大奇域完整证明
├── sec7_verification_open_gap.tex # §7 Zero-float verification package & 133-field open program / 验证包与133域开放纲领
├── README.md                    # This bilingual guide / 本双语导读
└── verify/                      # Standalone zero-float Python 3 verification suite / 零浮点独立验证包
    ├── AG51_verify.py           # Certifies Theorem 1.1, Table 1 (16 rows), low-slot deletion, Goldbach reciprocity
    ├── ag46_709_cert.py         # Certifies Theorem 1.3, Coupled CSM (mu=+-1), CERT AG46-DIAG709, q=701 No-Go, 82/215 census
    └── check_regions.py         # Certifies Theorem 1.2 affine regions, reflection margins (>= 1/270), 1961 low types
```

*(Note: `main.tex`, `preamble.tex`, `references.bib`, and `sec1`–`sec4` are maintained by Seat A; `sec5_char3_extensions.tex`, `sec6_medium_large_odd_q.tex`, `sec7_verification_open_gap.tex`, `README.md`, and `verify/` are maintained by Seat B.)*

---

## 3. Building the PDF / 编译命令

Standard `pdflatex` + `bibtex` toolchain (TeX Live 2023+ or MiKTeX, no XeLaTeX or exotic packages needed):

```bash
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

On Windows PowerShell:

```powershell
pdflatex -interaction=nonstopmode main.tex; bibtex main; pdflatex -interaction=nonstopmode main.tex; pdflatex -interaction=nonstopmode main.tex
```

---

## 4. Running the Zero-Float Verification Package / 零浮点验证脚本运行方式

Requirements: Python 3.9+ standard library only (zero third-party packages, zero floating-point arithmetic). **Do NOT pass `-O`** (all scripts enforce `assert` execution and abort if `-O` is supplied).

From inside `paper_all_odd_fq/`:

```bash
python -B verify/check_regions.py
python -B verify/ag46_709_cert.py
python -B verify/AG51_verify.py
```

Expected behavior (verified on 2026-12-17, ~31s total):
1. **`verify/check_regions.py`** (`exit 0`, <1s): prints exact rational minima for single-row `(1/486, 1/972, 1/1944)`, reflection `(71/1215, 7/1215, 1/270, 49/540)`, low rectangle `(1/50, 1/50, 9/50, 3/100)`, and `1961` low-type identities.
2. **`verify/ag46_709_cert.py`** (`exit 0`, ~20s): prints `ALL AG46 COLD-AUDIT, PURE-DIAGONAL q>=709 CERTIFICATES, q=701 NO-GO & CENSUS PASSED (EXIT 0)`, including `CERT AG46-DIAG709` global min margin `+13,759 × 10^{-9}`, sharp `q = 701` No-Go cliff `(701.40, 701.41)`, and exact `82/215` cleared / `133` remaining census.
3. **`verify/AG51_verify.py`** (`exit 0`, ~10s): prints `ALL AG51 INDEPENDENT ZERO-FLOAT VERIFICATION SUITES PASSED (0 ERRORS)`, confirming all 16 rows of Table 1 (`2153679e-9 < 0.002154`, `11893e-9 < 0.00001190`, `72285e-9 < 0.00007229`), all 6 low-slot deletion bounds, and `1,440` exact $\mathbb{F}_5[T]/\mathbb{F}_7[T]$ binary Goldbach reciprocity identities.

---

## 5. Honest Scope & Review Disclaimer / 学术诚信与评审状态声明

- **Open Gap**: Exact $1 + o(1)$ equality $\mathcal{E}(q) = 0$ remains **open** on the $133$ odd prime powers $q < 709$ ($p \ge 5$, $q \ne 625$), comprising the $124$ primes $p \in [5, 701]$ and the $9$ proper prime powers $\{25, 49, 121, 125, 169, 289, 343, 361, 529\}$. Section~7 outlines the two main open routes (`69 (69.1)` cross-modulus fourth/sixth moments and `191`/`AG35-3`/`Target AG42-S4` M\"obius-free short-row variance).
- **Peer Review & Formalization Status**: This manuscript is an internally cross-audited draft with independent zero-float computational certificates; neither this manuscript nor the unrefereed 2026 preprints (`Chen2026`, `Paper17`, `Shen2026F3`) cited for certain inputs have undergone external human peer review, and none of the main theorems have yet been formalized in Lean~4.
