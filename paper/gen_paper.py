import json

proj = "/srv/work/pc-main/s2-harmonic-gfcn"
with open(f"{proj}/certificates/d425_exact_cert.json") as f:
    d425 = json.load(f)
with open(f"{proj}/certificates/x15_exact_cert.json") as f:
    x15 = json.load(f)

arr_id = "ARR-2026-5EM298P9SY8Q69BV"
repo_url = "https://github.com/lluiseriksson/s2-harmonic-gfcn"

# Build exact 26-row table of (c^2, W_c) in two 13-row columns
c2_list = d425["c2_list"]
W_int = d425["W_int"]
table_rows = []
for i in range(13):
    p1, q1 = c2_list[i]
    w1 = W_int[i]
    p2, q2 = c2_list[i + 13]
    w2 = W_int[i + 13]
    c1_str = "0" if p1 == 0 else f"{p1}/{q1}"
    c2_str = f"{p2}/{q2}"
    w1_str = f"{w1:+,d}".replace(",", "\\,")
    w2_str = f"{w2:+,d}".replace(",", "\\,")
    table_rows.append(f"  ${c1_str}$ & ${w1_str}$ & ${c2_str}$ & ${w2_str}$ \\\\")
pair_weights_table = "\n".join(table_rows)

# Build exact 14 orthonormal bases table in 2 columns of 7
rays = d425["rays"]
tris = d425["orthonormal_bases"]
def fmt_v(v): return f"({v[0]},{v[1]},{v[2]})"
basis_rows = []
for i in range(7):
    a1, b1, c1 = tris[i]
    a2, b2, c2 = tris[i + 7]
    basis_rows.append(
        f"  {i+1} & $\\{{{fmt_v(rays[a1])},\\,{fmt_v(rays[b1])},\\,{fmt_v(rays[c1])}\\}}$ & "
        f"{i+8} & $\\{{{fmt_v(rays[a2])},\\,{fmt_v(rays[b2])},\\,{fmt_v(rays[c2])}\\}}$ \\\\"
    )
bases_table = "\n".join(basis_rows)

# Build Appendix A: All 25 indexed rays + ALL 153 compact D4-orbit certificate terms!
n = len(rays)
ray_cells = [f"{i}: ${fmt_v(rays[i])}$" for i in range(n)]
ray_rows = []
for r in range(5):
    row_items = [ray_cells[r + 5 * c] for c in range(5)]
    ray_rows.append("  " + " & ".join(row_items) + " \\\\")
rays_table = "\n".join(ray_rows)

# Parse compact 153 orbit-level terms
compact_entries = []
terms = d425["terms"]
idx = 0
while idx < len(terms):
    t = terms[idx]
    m, c, kind = t["mask"], t["coeff"], t["kind"]
    bits = [b for b in range(n) if (m >> b) & 1]
    if kind == "pt":
        compact_entries.append((f"$\\{{{bits[0]}\\}}$", f"${c:+,d}$".replace(",", "\\,")))
        idx += 1
    elif kind == "pair_rep":
        compact_entries.append((f"$\\{{{bits[0]},{bits[1]}\\}}$", f"${c:+,d}$".replace(",", "\\,")))
        idx += 1
    elif kind == "pair_diff+":
        t2 = terms[idx + 1]
        bits0 = [b for b in range(n) if (t2["mask"] >> b) & 1]
        compact_entries.append((f"$\\{{{bits[0]},{bits[1]}\\}}-\\{{{bits0[0]},{bits0[1]}\\}}$", f"${c:+,d}$".replace(",", "\\,")))
        idx += 2
    elif kind == "k3_diff+":
        t2 = terms[idx + 1]
        bits0 = [b for b in range(n) if (t2["mask"] >> b) & 1]
        compact_entries.append((f"$\\{{{bits[0]},{bits[1]},{bits[2]}\\}}-\\{{{bits0[0]},{bits0[1]},{bits0[2]}\\}}$", f"${c:+,d}$".replace(",", "\\,")))
        idx += 2
assert len(compact_entries) == 153

# Split 153 entries into 2 clean 3-column tables (first 78 = 26 rows x 3 cols, next 75 = 25 rows x 3 cols)
def make_3col_rows(entries):
    m_len = len(entries)
    nrows = (m_len + 2) // 3
    rows = []
    for r in range(nrows):
        cells = []
        for col in range(3):
            pos = r + col * nrows
            if pos < m_len:
                cells.append(f"{entries[pos][0]} & {entries[pos][1]}")
            else:
                cells.append(" & ")
        rows.append("  " + " & ".join(cells) + " \\\\")
    return "\n".join(rows)

app_table_1 = make_3col_rows(compact_entries[:78])
app_table_2 = make_3col_rows(compact_entries[78:])

K_d = f"{d425['K_int']:,}".replace(",", "\\,")
a_d = f"{d425['a_int']:,}".replace(",", "\\,")
W_d = f"{sum(d425['W_int']):,}".replace(",", "\\,")
B_d = f"{d425['B_int']:,}".replace(",", "\\,")
Ka_d = f"{d425['K_int'] - d425['a_int']:,}".replace(",", "\\,")
aW_d = f"{d425['a_int'] + sum(d425['W_int']):,}".replace(",", "\\,")
K0_d = d425["K0_exact_tail"]
du_n, du_d = d425["certified_bound_frac"]
slack_d = (d425["K_int"] - d425["a_int"]) * du_n * du_d + (d425["a_int"] + sum(d425["W_int"])) * du_n * du_n - d425["B_int"] * du_d * du_d
assert slack_d > 0
slack_d_str = f"{slack_d:,}".replace(",", "\\,")

K_x = f"{x15['K_int']:,}".replace(",", "\\,")
a_x = f"{x15['a_int']:,}".replace(",", "\\,")
W_x = f"{sum(x15['W_int']):+,}".replace(",", "\\,")
B_x = f"{x15['B_int']:,}".replace(",", "\\,")
Ka_x = f"{x15['K_int'] - x15['a_int']:,}".replace(",", "\\,")
aW_x = f"{x15['a_int'] + sum(x15['W_int']):,}".replace(",", "\\,")
K0_x = x15["K0_exact_tail"]
x15_un, x15_ud = x15["certified_bound_frac"]

tex = r'''\documentclass[11pt,a4paper]{article}

\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage[a4paper,margin=2.45cm,left=2.65cm]{geometry}
\usepackage{amsmath,amssymb,amsthm,mathtools}
\usepackage{booktabs,array}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{microtype}
\usepackage[hidelinks]{hyperref}

\AddToHook{shipout/firstpage}{%
  \put(0.36in,-0.5\paperheight){%
    \rotatebox[origin=c]{90}{%
      \color[HTML]{4a4a4a}\sffamily\bfseries\fontsize{16.5pt}{18pt}\selectfont
      AIRR.SCIENCE\ \textbar\ ''' + arr_id + r'''\ \textbar\ v1\ \textbar\ 2026-12-09%
    }%
  }%
}

\newtheorem{theorem}{Theorem}[section]
\newtheorem{proposition}[theorem]{Proposition}
\newtheorem{lemma}[theorem]{Lemma}
\newtheorem{corollary}[theorem]{Corollary}
\theoremstyle{definition}
\newtheorem{definition}[theorem]{Definition}
\newtheorem{remark}[theorem]{Remark}

\newcommand{\R}{\mathbb{R}}
\newcommand{\Q}{\mathbb{Q}}
\newcommand{\Z}{\mathbb{Z}}
\newcommand{\N}{\mathbb{N}}
\newcommand{\RP}{\mathbb{R}\mathrm{P}^2}
\newcommand{\mperp}{m_{\perp}(S^2)}
\newcommand{\1}{\mathbf{1}}

\title{\bfseries Spherical-Harmonic Fractional Chromatic Duality\\for Orthonormal-Basis-Avoiding Sets on $S^2$}
\author{Lluis Eriksson\\[3pt]
\small Independent Researcher, \"Ostersund, Sweden\\
\small \texttt{editor@airr.science}}
\date{December 9, 2026}

\begin{document}
\maketitle

\begin{abstract}
Let $\mperp$ denote the supremum of normalized surface measures $\sigma(A)$ of Lebesgue-measurable subsets $A \subseteq S^2$ containing no orthonormal basis of $\R^3$. Beyond the elementary averaging bound $\mperp \le 2/3$, the only previously known upper bound is $\mperp \le 7/11 \approx 0.636364$, recently established by Czifra, D\'ucz, Madarasi, Varga, and Zs\'amboki (2026) via the geometric fractional chromatic number (GFCN) of a 15-ray projective probe $X_{15}$, while the Williams--Constantin scalloped belt gives the conjectured optimal lower bound $\mperp \ge 1 - 1/\sqrt{2} + (\sqrt{2}\log 2)/\pi \approx 0.604919$.

We unify finite-probe congruence duality on $\RP$ with even spherical-harmonic (Legendre $P_{2k}$) Parseval positivity into a single quadratic-to-linear dual framework, \emph{Spherical-Harmonic GFCN Duality}. Exploiting antipodal symmetry to eliminate all odd harmonics, exact rational even-Legendre evaluations $Q_k(c) = P_{2k}(\sqrt{c}) \in \Q$ on integer rays, and a self-contained four-line second-order Bernoulli tail bound $|P_{2k}(t)| \le (1 + \alpha/2)(1 + \alpha)^{-3/2}$ for $\alpha = \frac{k}{2}(1-t^2)$ requiring no transcendental constants in the verification inequalities, we prove:
\[
  \mperp \le \frac{3\,943}{6\,250} = 0.63088 < \frac{7}{11},
\]
using a $D_4$-symmetric 25-ray integer probe $X_{25} \subset \{-2,-1,0,1,2\}^3$ containing 14 orthonormal bases. This improves the $7/11$ bound by $0.005484$, closing $17.4\%$ of the remaining gap to the Williams--Constantin conjecture and achieving $12.8\times$ the improvement over $7/11$ obtained by pure GFCN on the same 25 rays ($0.635936$). As a controlled ablation, we further prove that adding spherical-harmonic duality alone to the original 15-ray probe $X_{15}$ strictly breaks $7/11$ to $\mperp \le 12\,691/20\,000 = 0.63455$. The complete 153-term $D_4$-orbit dual polynomial is printed explicitly in Appendix~\ref{app:cert}, all finite-mask maxima ($7{,}611{,}083$ raw admissible subsets for $X_{25}$ and $15{,}764$ for $X_{15}$), congruence cancellations, and Legendre modes up to $K_0 = 1160$ ($\min H(2k) > 7{,}800$, tail ratio $0.9824 < 1$) are certified in zero-float exact rational arithmetic, and the algebraic duality backbone, tail lemmas, symmetry invariants, congruence cancellations, and infinite-tail bounds are formally verified in Lean~4.36.0 (\texttt{0 sorry}, \texttt{0 native\_decide}).
\end{abstract}

\medskip
\noindent\textbf{Keywords:} orthonormal basis avoidance, spherical harmonics, Legendre polynomials, geometric fractional chromatic number, Kochen--Specker configurations, formal verification (Lean~4).\\
\noindent\textbf{MSC 2020:} 52C10, 42C10, 05C72, 90C05, 68V20.\\
\noindent\textbf{Artifact \& Code:} \url{''' + repo_url + r'''} (MIT license, tag \texttt{v1.0.1}; AIRR ID \texttt{''' + arr_id + r'''}).

\section{Introduction and Main Results}

Let $S^2 = \{x \in \R^3 : \|x\|_2 = 1\}$ be equipped with the normalized rotation-invariant surface measure $\sigma$ ($\sigma(S^2)=1$). A subset $A \subseteq S^2$ is \emph{basis-avoiding} if it contains no orthonormal basis $\{u_1, u_2, u_3\}$ of $\R^3$. Define the extremal independence density
\[
  \mperp := \sup\bigl\{\sigma(A) : A \subseteq S^2 \text{ Lebesgue measurable, basis-avoiding}\bigr\}.
\]
This problem sits directly adjacent to the Kochen--Specker theorem~\cite{KS1967} and Witsenhausen's double cap problem~\cite{Witsenhausen1974,Kalai2015,CDMVZ2026doublecap}. Because any orthonormal basis has at most two vectors in $A$, averaging over Haar-random frames in $O(3)$ yields the trivial upper bound $\mperp \le 2/3$. On the lower-bound side, taking the union of two orthogonal double caps of angular radius $\pi/4$ gives $\mperp \ge 2 - \sqrt{2} \approx 0.585786$, which was improved by Perez~\cite{Perez2019} and most recently by Williams and Constantin~\cite{WC2025}, who constructed an explicit antipodally symmetric ``scalloped belt'' $N_0 \subset S^2$ avoiding all orthonormal bases with measure
\[
  \sigma(N_0) = 1 - \frac{1}{\sqrt{2}} + \frac{\sqrt{2}\log 2}{\pi} \approx 0.604919
\]
and conjectured that $\mperp = \sigma(N_0)$. Higher-dimensional and qualitative aspects of basis avoidance have been studied by Castro-Silva~\cite{CS2023}, Castro-Silva et al.~\cite{CSOFSV2022}, and Zakharov~\cite{Zakharov2025}.

Very recently, Czifra, D\'ucz, Madarasi, Varga, and Zs\'amboki~\cite{CDMVZ2026} introduced a systematic linear-programming framework via the \emph{geometric fractional chromatic number} (GFCN) of finite probes and established the first improvement over $2/3$:
\begin{equation}\label{eq:cdmvz-record}
  \mperp \le \frac{7}{11} = 0.636363\ldots \qquad \text{\cite[Theorem~1.1]{CDMVZ2026}}.
\end{equation}
Their proof applies finite congruence constraints on a 15-ray integer probe $X_{15} \subset \RP$ containing 6 orthonormal bases, without invoking harmonic analysis on $S^2$. In the Euclidean plane $\R^2$, combining finite congruence constraints with radial Fourier ($J_0$) positivity was pioneered by Ambrus, Csisz\'arik, Matolcsi, Varga, and Zs\'amboki~\cite{ACMVZ2024} for unit-distance avoidance, and has recently been applied to unit-equilateral-triangle avoidance as well.

In this paper, we formulate and certify \emph{Spherical-Harmonic GFCN Duality} on $S^2$, coupling finite projective probes with the even Legendre spherical-harmonic Parseval expansion of the $O(3)$-invariant two-point correlation function. This spherical setting enjoys three decisive structural properties:
\begin{enumerate}
  \item \emph{Antipodal parity elimination:} Replacing $A$ by $A \cup (-A)$ preserves basis-avoidance and cannot decrease measure~\cite[Lemma~5.1]{CDMVZ2026}. The indicator $\1_A$ is therefore even on $S^2$, so every odd-degree spherical harmonic coefficient vanishes identically.
  \item \emph{Pure rational zonal harmonics on integer probes:} Whenever a finite probe consists of integer rays $u, v \in \Z^3 \setminus \{0\}$, every squared cosine $c = \cos^2\theta(u,v) = (u\cdot v)^2 / (\|u\|^2 \|v\|^2)$ lies in $\Q \cap [0, 1)$, and because $P_{2k}(t)$ is an even polynomial with rational coefficients, $Q_k(c) := P_{2k}(\sqrt{c}) \in \Q$ obeys an exact rational three-term recurrence directly in $c$ with zero square roots.
  \item \emph{Zero-transcendental infinite-tail certification:} By combining Laplace's integral for $P_{2k}(\cos\theta)$ with a second-order Bernoulli bound $(1-u)^k \le (1 + \tfrac{k}{2}u)^{-2}$, we obtain a completely self-contained, elementary bound
  \[
    |P_{2k}(t)| \le \frac{1 + \alpha/2}{(1 + \alpha)^{3/2}}, \qquad \alpha := \frac{k}{2}(1 - t^2) \quad (k \ge 1,\; |t| < 1),
  \]
  whose square is a strictly decreasing rational function of $\alpha$. Via discrete Cauchy--Schwarz, positivity of the dual harmonic polynomial $H(2k) = a + \sum_c W_c Q_k(c)$ for \emph{all infinitely many} $k > K_0$ reduces to a single exact rational inequality with zero occurrences of $\pi$, $e$, or external asymptotic theorems such as Bernstein's inequality.
\end{enumerate}

Our main result improves the bound~\eqref{eq:cdmvz-record} by $0.005484$:

\begin{theorem}[Upper Bound on $X_{25}$]\label{thm:main}
Every Lebesgue-measurable subset $A \subseteq S^2$ containing no orthonormal basis of $\R^3$ satisfies
\[
  \sigma(A) \le \frac{3\,943}{6\,250} = 0.63088 < \frac{7}{11}.
\]
Consequently, $\mperp \le 3\,943 / 6\,250$.
\end{theorem}

Theorem~\ref{thm:main} closes $17.4\%$ of the open interval $[0.604919, 7/11]$ separating the Williams--Constantin scalloped belt from~\cite{CDMVZ2026}. On the same $D_4$-symmetric 25-ray probe $X_{25}$, pure GFCN without spherical harmonics achieves only $0.635936$ (an improvement of $0.000428$ over $7/11$), whereas spherical-harmonic duality drives the bound down to $0.63088$---a $12.8\times$ amplification of the gain.

To isolate the contribution of spherical-harmonic duality independently of probe enlargement, we also certify an exact ablation theorem on the \emph{exact} 15-ray probe $X_{15}$ of~\cite{CDMVZ2026}:

\begin{theorem}[Controlled Ablation on $X_{15}$]\label{thm:x15}
Applying Spherical-Harmonic GFCN Duality to the exact 15-ray probe $X_{15}$ of~\cite{CDMVZ2026} (whose pure GFCN value is $7/11 = 0.636363\ldots$) yields
\[
  \mperp \le \frac{12\,691}{20\,000} = 0.63455 < \frac{7}{11}.
\]
\end{theorem}

Both Theorems~\ref{thm:main} and~\ref{thm:x15} are backed by exact integer dual certificates with generous verification margins (Theorem~\ref{thm:main} is printed in full in Appendix~\ref{app:cert}), an AST-audited zero-float verification pipeline (combining exact rational Python and an independent zero-symmetry-trust C verifier over all $7{,}611{,}083$ raw admissible subsets of $X_{25}$ and $15{,}764$ of $X_{15}$), and a Lean~4.36.0 formalization of all algebraic duality lemmas, tail bounds, symmetry invariants, congruence cancellations, and infinite-tail inequalities.

\section{Spherical-Harmonic GFCN Duality}

\subsection{Antipodal reduction and even Legendre expansion}

Let $A \subseteq S^2$ be a measurable basis-avoiding set. As noted in~\cite[Lemma~5.1]{CDMVZ2026}, replacing $A$ by $\widetilde{A} := A \cup (-A)$ preserves measurability and basis-avoidance while satisfying $\sigma(\widetilde{A}) \ge \sigma(A)$. Henceforth assume $A = -A$, and set $d := \sigma(A) \in [0, 1]$.

Let $\mu_{O(3)}$ denote the normalized Haar probability measure on the orthogonal group $O(3)$. For any $t \in [-1, 1]$, choose any unit vectors $u, v \in S^2$ with $u \cdot v = t$ and define the $O(3)$-invariant two-point correlation function
\[
  f(t) := \int_{O(3)} \1_A(g u)\,\1_A(g v)\, d\mu_{O(3)}(g).
\]
By $O(3)$-invariance of $\mu_{O(3)}$, $f(t)$ depends only on $t = u \cdot v$; because $A = -A$, $f(-t) = f(t)$, so $f$ depends only on $c := t^2 = (u\cdot v)^2 \in [0, 1]$.

\begin{proposition}[Even Legendre Parseval Representation]\label{prop:parseval}
For every measurable antipodally symmetric set $A \subseteq S^2$ of measure $d = \sigma(A)$, there exist real numbers $c_{2k} \ge 0$ ($k = 1, 2, \dots$) such that:
\begin{enumerate}
  \item $d^2 + \sum_{k=1}^{\infty} c_{2k} = d$ (Parseval identity), and
  \item for every $t \in [-1, 1]$,
  \begin{equation}\label{eq:f-legendre}
    f(t) = d^2 + \sum_{k=1}^{\infty} c_{2k} P_{2k}(t),
  \end{equation}
  where $P_\ell$ denotes the degree-$\ell$ Legendre polynomial normalized by $P_\ell(1) = 1$, and the series converges absolutely and uniformly on $[-1, 1]$.
\end{enumerate}
\end{proposition}

\begin{proof}
Decompose $L^2(S^2, \sigma) = \bigoplus_{\ell=0}^{\infty} \mathcal{H}_\ell$ into orthogonal spaces of spherical harmonics of degree $\ell$. Let $\Pi_\ell$ be the orthogonal projection onto $\mathcal{H}_\ell$, and set $c_\ell := \|\Pi_\ell \1_A\|_{L^2(S^2)}^2 \ge 0$. Since $\mathcal{H}_0$ is spanned by the constant function $1$, we have $\Pi_0 \1_A = \int_{S^2} \1_A\, d\sigma = d$, so $c_0 = d^2$. Because $\1_A(-x) = \1_A(x)$ while every $Y \in \mathcal{H}_\ell$ satisfies $Y(-x) = (-1)^\ell Y(x)$, we have $\Pi_{2k+1}\1_A = 0$ and thus $c_{2k+1} = 0$ for all $k \ge 0$. Parseval's identity on $L^2(S^2, \sigma)$ gives
\[
  d = \int_{S^2} \1_A(x)^2\, d\sigma(x) = \sum_{\ell=0}^{\infty} c_\ell = d^2 + \sum_{k=1}^{\infty} c_{2k}.
\]
Now choose an orthonormal basis $\{Y_{\ell, m}\}_{m=1}^{2\ell+1}$ of $\mathcal{H}_\ell$ in $L^2(S^2, \sigma)$ and write $\Pi_\ell \1_A = \sum_{m=1}^{2\ell+1} \alpha_{\ell, m} Y_{\ell, m}$, so $c_\ell = \sum_m |\alpha_{\ell, m}|^2$. By the spherical harmonic addition theorem~\cite{Szego1975}, for any $u, v \in S^2$,
\[
  \sum_{m=1}^{2\ell+1} Y_{\ell, m}(u)\,\overline{Y_{\ell, m}(v)} = (2\ell + 1)\, P_\ell(u \cdot v).
\]
Averaging $\Pi_\ell \1_A(g u)\,\overline{\Pi_{\ell'} \1_A(g v)}$ over $g \in O(3)$ via Schur orthogonality of the irreducible $O(3)$-representations $\mathcal{H}_\ell$ vanishes for $\ell \ne \ell'$ and yields $\frac{c_\ell}{2\ell+1} \sum_m Y_{\ell,m}(u)\overline{Y_{\ell,m}(v)} = c_\ell P_\ell(u \cdot v)$ when $\ell = \ell'$. Since $|P_{2k}(t)| \le 1$ on $[-1, 1]$ and $\sum_{k=1}^\infty c_{2k} = d - d^2 < \infty$, the series~\eqref{eq:f-legendre} converges absolutely and uniformly on $[-1, 1]$ to $f(t)$ (cf.~Schoenberg~\cite{Schoenberg1942}).
\end{proof}

\subsection{Finite projective probes and multi-probe coupled duality}

A \emph{projective probe} is a finite collection $X = \{u_0, \dots, u_{n-1}\} \subset \R^3 \setminus \{0\}$ of pairwise non-collinear vectors representing distinct points $\bar{u}_i \in \RP$. Write $\hat{u}_i := u_i / \|u_i\|_2 \in S^2$. A subset $M \subseteq \{0, \dots, n-1\}$ is \emph{admissible} (denoted $M \in \mathcal{M}(X)$) if it contains no triple $\{i, j, k\}$ with $u_i \cdot u_j = u_i \cdot u_k = u_j \cdot u_k = 0$. Two subsets $S, S' \subseteq \{0, \dots, n-1\}$ are \emph{$O(3)$-congruent on $\RP$} (written $S \cong S'$) if there exists $Q \in O(3)$ mapping $\{\pm \hat{u}_i : i \in S\}$ bijectively onto $\{\pm \hat{u}_j : j \in S'\}$. For $S \subseteq \{0, \dots, n-1\}$, the random inclusion indicator under a Haar-random placement $g \in O(3)$ is $\1_{S \subseteq M_g}$ where $M_g := \{i : g \hat{u}_i \in A\} \in \mathcal{M}(X)$. By $O(3)$-invariance of $\mu_{O(3)}$ and antipodal symmetry $A = -A$, whenever $S \cong S'$ we have
\[
  \mathbb{E}_{g}\bigl[\1_{S \subseteq M_g}\bigr] = \mathbb{E}_{g}\bigl[\1_{S' \subseteq M_g}\bigr].
\]
For pairs $\{i, j\}$, the $O(3)$-congruence class on $\RP$ is uniquely determined by $c_{ij} := (\hat{u}_i \cdot \hat{u}_j)^2 \in [0, 1)$, and $\mathbb{E}_g[\1_{\{i,j\} \subseteq M_g}] = f(\sqrt{c_{ij}})$. For triples $\{i, j, l\}$, we use the following elementary invariant.

\begin{lemma}[Projective $O(3)$-Congruence of Triples]\label{lem:triple-cong}
Two unordered triples of unit rays $\{\pm \hat{u}_1, \pm \hat{u}_2, \pm \hat{u}_3\}$ and $\{\pm \hat{v}_1, \pm \hat{v}_2, \pm \hat{v}_3\}$ on $\RP$ are $O(3)$-congruent if and only if they share both the same unordered multiset of pairwise squared cosines $\{c_{12}, c_{23}, c_{31}\}$ and the same switching-invariant signed triple product
\[
  \tau(\hat{u}_1, \hat{u}_2, \hat{u}_3) := (\hat{u}_1 \cdot \hat{u}_2)(\hat{u}_2 \cdot \hat{u}_3)(\hat{u}_3 \cdot \hat{u}_1).
\]
\end{lemma}

\begin{proof}
Two ordered triples $(\hat{u}_1, \hat{u}_2, \hat{u}_3)$ and $(\hat{v}_1, \hat{v}_2, \hat{v}_3)$ in $S^2$ are related by $Q \in O(3)$ if and only if their $3 \times 3$ Gram matrices $G_u$ and $G_v$ coincide (since $O(3)$ acts transitively on isometric vector tuples of the same Gram matrix). Thus unordered projective triples are $O(3)$-congruent if and only if, after some permutation $\pi \in S_3$ and diagonal sign-switching $D = \mathrm{diag}(\varepsilon_1, \varepsilon_2, \varepsilon_3) \in \{\pm 1\}^3$, we have $G_v = P_\pi D G_u D P_\pi^\top$. Clearly the multiset $\{c_{12}, c_{23}, c_{31}\}$ and the product $\tau = (G_u)_{12}(G_u)_{23}(G_u)_{31}$ are invariant under every permutation $\pi$ and every switching $D$ (since each $\varepsilon_r$ appears twice in $\tau$).

Conversely, suppose the two triples have the same multiset $\{c_{12}, c_{23}, c_{31}\}$ and the same $\tau$. Choose a permutation $\pi \in S_3$ matching the three squared off-diagonal entries $(G_v)_{rs}^2 = (G_u)_{\pi(r)\pi(s)}^2$ for all $r < s$ (any bijection of edges of a 3-cycle is induced by a vertex permutation $\pi \in S_3$), and relabel so that $b_{rs} := (G_v)_{rs}$ and $a_{rs} := (G_u)_{rs}$ satisfy $|b_{rs}| = |a_{rs}|$ for all $1 \le r < s \le 3$ and $b_{12} b_{23} b_{13} = a_{12} a_{23} a_{13}$. Write $b_{rs} = \sigma_{rs} a_{rs}$ with $\sigma_{rs} \in \{\pm 1\}$, choosing $\sigma_{rs}$ freely whenever $a_{rs} = 0$. If all three $a_{rs} \ne 0$, then $\sigma_{12}\sigma_{23}\sigma_{13} = +1$; if some $a_{rs} = 0$, we may choose its free sign $\sigma_{rs} \in \{\pm 1\}$ so that $\sigma_{12}\sigma_{23}\sigma_{13} = +1$ as well. Setting $\varepsilon_1 := 1$, $\varepsilon_2 := \sigma_{12}$, and $\varepsilon_3 := \sigma_{13}$ then satisfies $\varepsilon_2 \varepsilon_3 = \sigma_{12}\sigma_{13} = \sigma_{23}$, hence $b_{rs} = \varepsilon_r \varepsilon_s a_{rs}$ for every pair $(r,s)$, i.e.\ $G_v = D G_u D$. Therefore the triples are $O(3)$-congruent.
\end{proof}

\begin{theorem}[Multi-Probe Spherical-Harmonic GFCN Duality]\label{thm:duality}
Let $X^{(1)}, \dots, X^{(L)}$ be finite projective probes on $\RP$, and let $\mathcal{C} \subset [0, 1)$ be the finite set of distinct squared cosines $c = (\hat{u}\cdot\hat{v})^2$ occurring among pairs of any probe $X^{(r)}$. Suppose that for each $r \in \{1, \dots, L\}$ we are given real weights $\{c^{(r)}_S\}_{S \subseteq X^{(r)}, |S| \ge 1}$ and reals $B_r, a \in \R$ satisfying:
\begin{enumerate}
  \item \emph{Finite mask bound:} For every $r$ and every admissible mask $M \in \mathcal{M}(X^{(r)})$,
  \[
    p_r(M) := \sum_{S \subseteq M} c^{(r)}_S \le B_r.
  \]
  \item \emph{Higher-order congruence cancellation:} For every $r$ and every $O(3)$-congruence class $\mathcal{K}$ of subsets of size $|S| \ge 3$ in $X^{(r)}$, $\sum_{S \in \mathcal{K}} c^{(r)}_S = 0$.
  \item \emph{Harmonic positivity:} Setting $W_c := \sum_{r=1}^L \sum_{\{i,j\} \subseteq X^{(r)} : c_{ij} = c} c^{(r)}_{\{i,j\}}$ for each $c \in \mathcal{C}$, we have
  \begin{equation}\label{eq:H-pos}
    H(2k) := a + \sum_{c \in \mathcal{C}} W_c\, P_{2k}(\sqrt{c}) \ge 0 \qquad \text{for all integers } k \ge 1.
  \end{equation}
\end{enumerate}
Let $K := \sum_{r=1}^L \sum_{i \in X^{(r)}} c^{(r)}_{\{i\}}$, $W := \sum_{c \in \mathcal{C}} W_c$, and $B := \sum_{r=1}^L B_r$. Then every measurable basis-avoiding set $A \subseteq S^2$ satisfies $d := \sigma(A) \in [0, 1]$ and
\begin{equation}\label{eq:quad-master}
  (K - a)\, d + (a + W)\, d^2 \le B.
\end{equation}
In particular, if $a + W > 0$ and $K - a > 0$, then for any $d_u \ge 0$ with $(K - a) d_u + (a + W) d_u^2 \ge B$, we have $\mperp \le d_u$.
\end{theorem}

\begin{proof}
Replace $A$ by $A \cup (-A)$ without decreasing $\sigma(A)$ and take expectations of $p_r(M_g) \le B_r$ over $g \sim \mu_{O(3)}$. By linearity of expectation and condition~(2), all terms of size $|S| \ge 3$ cancel identically within each $O(3)$-congruence class, leaving
\[
  \sum_{i \in X^{(r)}} c^{(r)}_{\{i\}}\, d + \sum_{c \in \mathcal{C}} \Biggl(\sum_{\substack{\{i,j\} \subseteq X^{(r)}\\ c_{ij} = c}} c^{(r)}_{\{i,j\}}\Biggr) f(\sqrt{c}) \le B_r.
\]
Summing over $r = 1, \dots, L$ gives $K d + \sum_{c \in \mathcal{C}} W_c f(\sqrt{c}) \le B$. Substituting Proposition~\ref{prop:parseval} into $\sum_c W_c f(\sqrt{c})$ and using absolute convergence $\sum_{k=1}^\infty c_{2k} = d - d^2$ together with $c_{2k} \ge 0$ and~\eqref{eq:H-pos} yields
\begin{align*}
  \sum_{c \in \mathcal{C}} W_c f(\sqrt{c})
  &= W d^2 + \sum_{k=1}^{\infty} c_{2k} \sum_{c \in \mathcal{C}} W_c P_{2k}(\sqrt{c}) \\
  &\ge W d^2 - a \sum_{k=1}^{\infty} c_{2k}
   = W d^2 - a(d - d^2).
\end{align*}
Adding $K d$ to both sides yields $(K - a)d + (a + W)d^2 \le B$. When $a + W > 0$ and $K - a > 0$, the function $\phi(t) := (K - a)t + (a + W)t^2$ is strictly increasing on $[0, \infty)$, so $\phi(d) \le B \le \phi(d_u)$ implies $d \le d_u$.
\end{proof}

\begin{remark}[Multi-Probe Complexity and Higher-Dimensional Generalization]
Whereas classical GFCN~\cite{CDMVZ2026} requires taking the union $X^{(1)} \cup X^{(2)}$ (multiplicative mask blowup $|\mathcal{M}(X^{(1)} \cup X^{(2)})| \sim |\mathcal{M}(X^{(1)})| \cdot |\mathcal{M}(X^{(2)})|$), Theorem~\ref{thm:duality} couples incompatible symmetry groups (such as $D_4$, $D_6$, $O$, and icosahedral $I$) through the shared harmonic spectrum at purely additive complexity $\sum_r |\mathcal{M}(X^{(r)})|$. Moreover, by the zonal spherical-harmonic addition theorem and Schoenberg's characterization on $S^{n-1}$~\cite{Schoenberg1942}, the duality framework of Proposition~\ref{prop:parseval} and Theorem~\ref{thm:duality} extends directly to $S^{n-1}$ ($n \ge 3$) upon replacing $P_{2k}(t)$ by the normalized even Gegenbauer polynomials $C_{2k}^{((n-2)/2)}(t) / C_{2k}^{((n-2)/2)}(1)$ (with an analogous infinite-tail estimate derived from the corresponding Gegenbauer integral representation).
\end{remark}

\section{Elementary Rational Tail Bound and Even-Legendre Recurrence}

To certify~\eqref{eq:H-pos} for \emph{all infinitely many} $k \ge 1$ in pure rational arithmetic without invoking external asymptotic estimates (such as Bernstein's inequality) or transcendental constants, we prove a self-contained four-line tail bound.

\begin{lemma}[Second-Order Bernoulli Inequality]\label{lem:bernoulli2}
For every integer $k \ge 0$ and every real $u \in [0, 1]$,
\begin{equation}\label{eq:bernoulli2}
  (1 - u)^k \left(1 + \frac{k}{2} u\right)^2 \le 1.
\end{equation}
\end{lemma}

\begin{proof}
For $u \in [0, 1]$, direct expansion gives
\[
  (1 - u)\left(1 + \frac{u}{2}\right)^2 = 1 - \frac{3}{4} u^2 - \frac{1}{4} u^3 \le 1.
\]
Raising both nonnegative sides to the $k$-th power yields $(1 - u)^k (1 + u/2)^{2k} \le 1$. By ordinary Bernoulli's inequality, $1 + \tfrac{k}{2} u \le (1 + u/2)^k$; squaring gives $(1 + \tfrac{k}{2} u)^2 \le (1 + u/2)^{2k}$, and~\eqref{eq:bernoulli2} follows immediately.
\end{proof}

\begin{proposition}[Elementary Even-Legendre Tail Bound]\label{prop:tail}
For every integer $k \ge 1$ and every $t \in (-1, 1)$, setting $\alpha := \frac{k}{2}(1 - t^2) > 0$, we have
\begin{equation}\label{eq:elem-tail}
  \bigl|P_{2k}(t)\bigr| \le \frac{1 + \alpha/2}{(1 + \alpha)^{3/2}}.
\end{equation}
\end{proposition}

\begin{proof}
Write $t = \cos\theta$ with $\theta \in (0, \pi)$ and $\sin^2\theta = 1 - t^2$. By Laplace's first integral representation of the Legendre polynomials~\cite[Theorem~4.8.2]{Szego1975},
\[
  P_{2k}(\cos\theta) = \frac{1}{\pi} \int_0^{\pi} \bigl(\cos\theta + i\sin\theta \cos\phi\bigr)^{2k}\, d\phi.
\]
For every $\phi \in [0, \pi]$, $|\cos\theta + i\sin\theta \cos\phi|^2 = \cos^2\theta + \sin^2\theta \cos^2\phi = 1 - \sin^2\theta \sin^2\phi$. Taking absolute values, using symmetry of $\sin^2\phi$ around $\pi/2$, and applying Lemma~\ref{lem:bernoulli2} with $u = (1 - t^2)\sin^2\phi \in [0, 1]$ gives
\begin{equation}\label{eq:laplace-step}
  \bigl|P_{2k}(t)\bigr| \le \frac{2}{\pi} \int_0^{\pi/2} \bigl(1 - (1 - t^2)\sin^2\phi\bigr)^k\, d\phi
  \le \frac{2}{\pi} \int_0^{\pi/2} \frac{d\phi}{\bigl(1 + \alpha \sin^2\phi\bigr)^2}.
\end{equation}
For any $\beta > 0$, substituting $s = \tan\phi$ (so $d\phi = ds/(1+s^2)$ and $\sin^2\phi = s^2/(1+s^2)$) evaluates the elementary integral
\[
  I(\beta) := \frac{2}{\pi} \int_0^{\pi/2} \frac{d\phi}{1 + \beta\sin^2\phi}
  = \frac{2}{\pi} \int_0^{\infty} \frac{ds}{1 + (1+\beta)s^2}
  = \frac{1}{\sqrt{1 + \beta}}.
\]
Differentiating under the integral sign with respect to $\beta > 0$ gives
\[
  I'(\beta) = -\frac{2}{\pi} \int_0^{\pi/2} \frac{\sin^2\phi\, d\phi}{(1 + \beta\sin^2\phi)^2} = -\frac{1}{2(1 + \beta)^{3/2}}.
\]
Therefore
\[
  \frac{2}{\pi} \int_0^{\pi/2} \frac{d\phi}{(1 + \alpha\sin^2\phi)^2}
  = \frac{2}{\pi} \int_0^{\pi/2} \frac{(1 + \alpha\sin^2\phi) - \alpha\sin^2\phi}{(1 + \alpha\sin^2\phi)^2}\, d\phi
  = I(\alpha) + \alpha I'(\alpha)
  = \frac{1 + \alpha/2}{(1 + \alpha)^{3/2}}.
\]
Combining this identity with~\eqref{eq:laplace-step} proves~\eqref{eq:elem-tail}.
\end{proof}

\begin{lemma}[Rational Tail Monotonicity and Cauchy--Schwarz Reduction]\label{lem:tail-cs}
Define $\psi(\alpha) := \frac{(2 + \alpha)^2}{4(1 + \alpha)^3}$ for $\alpha \ge 0$. Then $\psi$ is strictly decreasing on $[0, \infty)$. Consequently, for any finite set $\mathcal{C} \subset [0, 1)$, real weights $\{W_c\}_{c \in \mathcal{C}}$, scalar $a > 0$, and integer threshold $K_0 \ge 1$, if the single rational inequality
\begin{equation}\label{eq:rat-tail}
  \Biggl(\sum_{c \in \mathcal{C}} |W_c|\Biggr) \Biggl(\sum_{c \in \mathcal{C}} |W_c|\, \psi\!\left(\frac{K_0 + 1}{2}(1 - c)\right)\Biggr) \le a^2
\end{equation}
holds, then $H(2k) = a + \sum_{c \in \mathcal{C}} W_c P_{2k}(\sqrt{c}) \ge 0$ for every integer $k \ge K_0 + 1$.
\end{lemma}

\begin{proof}
For any $0 \le \alpha \le \beta$, writing $d = \beta - \alpha \ge 0$ and $x = 1 + \alpha \ge 1$, direct algebraic expansion (formally verified in Lean~4 as \texttt{tail\_envelope\_monotone}) gives
\[
  (2 + \alpha)^2(1 + \beta)^3 - (2 + \beta)^2(1 + \alpha)^3
  = d\Bigl[(1+x)x^2(3+x) + d x(3 + 6x + 2x^2) + d^2(1+x)^2\Bigr] \ge 0,
\]
with strict inequality whenever $d > 0$; thus $\psi(\beta) \le \psi(\alpha)$. For any $k \ge K_0 + 1$, let $\alpha_{k,c} := \frac{k}{2}(1-c) \ge \alpha_{K_0+1, c} > 0$. By Proposition~\ref{prop:tail}, the monotonicity of $\psi$, and the discrete Cauchy--Schwarz inequality,
\begin{align*}
  \Biggl|\sum_{c \in \mathcal{C}} W_c P_{2k}(\sqrt{c})\Biggr|^2
  &\le \Biggl(\sum_{c \in \mathcal{C}} |W_c| \sqrt{\psi(\alpha_{k,c})}\Biggr)^2 \\
  &\le \Biggl(\sum_{c \in \mathcal{C}} |W_c|\Biggr)\Biggl(\sum_{c \in \mathcal{C}} |W_c|\, \psi(\alpha_{k,c})\Biggr) \\
  &\le \Biggl(\sum_{c \in \mathcal{C}} |W_c|\Biggr)\Biggl(\sum_{c \in \mathcal{C}} |W_c|\, \psi(\alpha_{K_0+1,c})\Biggr) \le a^2,
\end{align*}
whence $H(2k) \ge a - |\sum_c W_c P_{2k}(\sqrt{c})| \ge 0$ for all $k \ge K_0 + 1$.
\end{proof}

Finally, to check $H(2k) \ge 0$ for all $1 \le k \le K_0$ in exact rational arithmetic without ever taking square roots $\sqrt{c}$, we eliminate the odd Legendre polynomials from the standard three-term recurrence.

\begin{lemma}[Exact Rational Even-Legendre Recurrence]\label{lem:even-rec}
For every $c \in \Q$, define $Q_k(c) := P_{2k}(\sqrt{c})$. Then $Q_0(c) = 1$, $Q_1(c) = \frac{3c - 1}{2}$, and for every integer $k \ge 1$,
\begin{multline}\label{eq:even-rec}
  (2k+2)(2k+1)(4k-1)\, Q_{k+1}(c) \\
  = (4k+1)\bigl[(4k+3)(4k-1)c - (8k^2 + 4k - 1)\bigr] Q_k(c)
  - 2k(2k-1)(4k+3)\, Q_{k-1}(c).
\end{multline}
\end{lemma}

\begin{proof}
Let $x = \sqrt{c}$. Applying the classical Legendre recurrence $(n+1)P_{n+1}(x) = (2n+1)x P_n(x) - n P_{n-1}(x)$ at $n = 2k+1$, $2k$, and $2k-1$ gives
\begin{align*}
  (2k+2)P_{2k+2} &= (4k+3)x P_{2k+1} - (2k+1)P_{2k}, \\
  (2k+1)P_{2k+1} &= (4k+1)x P_{2k} - 2k P_{2k-1}, \\
  2k P_{2k} &= (4k-1)x P_{2k-1} - (2k-1)P_{2k-2}.
\end{align*}
Multiplying the three equations respectively by $(2k+1)(4k-1)$, $(4k+3)(4k-1)x$, and $-2k(4k+3)$ and summing eliminates $P_{2k+1}$ and $P_{2k-1}$ identically, leaving~\eqref{eq:even-rec} (formally verified symbolically in Lean~4 as \texttt{even\_legendre\_recurrence\_identity}).
\end{proof}

\section{The \texorpdfstring{$D_4$}{D4}-Symmetric Probe \texorpdfstring{$X_{25}$}{X25} and Proof of Main Theorems}

\subsection{Construction and symmetry of \texorpdfstring{$X_{25}$}{X25}}

The 15-ray probe $X_{15}$ of~\cite{CDMVZ2026} consists explicitly of the 15 integer rays indexed
\[
  \{0, 1, 2, 3, 4, 5, 7, 9, 11, 12, 13, 15, 22, 23, 24\}
\]
in Table~\ref{tab:rays} (6 orthonormal bases). Let $D_4 \subset SO(3)$ be the 8-element dihedral group stabilizing the $z$-axis (generated by $90^\circ$ rotation around the $z$-axis and $180^\circ$ rotation around the $x$-axis). The exact $D_4$-closure of $X_{15}$ is the 23-ray, 13-basis probe $D_4\text{-}23 = D_4(X_{15})$. Adjoining the two remaining equatorial face-diagonal rays $\{(1,1,0), (1,-1,0)\}$ (indices $14$ and $8$) completes the octahedral orbit $O_6$ and adds the basis $\{(0,0,1),(1,1,0),(1,-1,0)\}$, yielding our 25-ray integer projective probe
\[
  X_{25} := D_4(X_{15}) \cup \{(1,\pm 1,0)\} = O_3 \cup O_4 \cup O_6 \cup D_4(2,1,0) \cup D_4(2,1,1) \subset \{-2,-1,0,1,2\}^3,
\]
comprising seven $D_4$-orbits of projective rays:
\begin{itemize}
  \item $O_3$ (3 rays, two $D_4$-orbits): $(0,0,1)$ and $\{(1,0,0), (0,1,0)\}$;
  \item $O_4$ (4 rays, one $D_4$-orbit): $\{(1,\pm 1,\pm 1)\}$;
  \item $O_6$ (6 rays, two $D_4$-orbits): $\{(1,\pm 1,0)\}$ and $\{(1,0,\pm 1), (0,1,\pm 1)\}$;
  \item $D_4(2,1,0)$ (4 rays, one $D_4$-orbit): $\{(2,\pm 1,0), (1,\pm 2,0)\}$;
  \item $D_4(2,1,1)$ (8 rays, one $D_4$-orbit): $\{(2,\pm 1,\pm 1), (1,\pm 2,\pm 1)\}$.
\end{itemize}
All $\binom{25}{2} = 300$ pairs of rays in $X_{25}$ are projectively distinct, and their pairwise squared cosines take exactly $26$ rational values $c \in [0, 9/10]$ (listed in Table~\ref{tab:weights}). The probe $X_{25}$ contains exactly $14$ orthonormal bases, listed explicitly in Table~\ref{tab:bases}. Out of all $2^{25} = 33{,}554{,}432$ subsets of $X_{25}$, exactly $7{,}611{,}083$ raw subsets avoid all $14$ orthonormal bases, partitioning into $961{,}553$ orbits under $D_4$.

\begin{table}[t]
\centering
\caption{All 14 orthonormal bases contained in the 25-ray integer probe $X_{25}$.}
\label{tab:bases}
\small
\begin{tabular}{rl@{\hspace{1.4em}}rl}
\toprule
\# & Orthonormal basis in $X_{25}$ & \# & Orthonormal basis in $X_{25}$ \\
\midrule
''' + bases_table + r'''
\bottomrule
\end{tabular}
\end{table}

\subsection{Primal--dual synthesis, exact rounding, and proof of \texorpdfstring{Theorem~\ref{thm:main}}{Theorem 1.1}}

Although the validity of Theorem~\ref{thm:main} depends solely on the self-checking dual certificate below, we record the exact computational synthesis pipeline for reproducibility. Let $\mathcal{O}$ denote the $961{,}553$ $D_4$-orbits of $\mathcal{M}(X_{25})$, and for each subset $S \subseteq X_{25}$ define the $D_4$-averaged inclusion indicator $\bar{\1}_S([M]) := \frac{1}{8}\sum_{g \in D_4} \1_{g(S) \subseteq M}$. At a tangent point $d_0 \in (0, 1)$, we solve the primal linear program over nonnegative variables $(p_{[M]})_{[M]\in\mathcal{O}}, d, d_2, s_{\mathrm{q}}, (c_{2k})_{k=1}^{120}, c_{\mathrm{tail}} \ge 0$:
\begin{align*}
  \max\quad & d \\
  \text{s.t.}\quad & \sum_{[M]\in\mathcal{O}} p_{[M]} = 1, \qquad
                     \sum_{[M]\in\mathcal{O}} \bar{\1}_{\{i\}}([M])\, p_{[M]} - d = 0 \quad (\text{7 ray orbits}), \\
                   & \sum_{[M]\in\mathcal{O}} \bar{\1}_{\{i_c,j_c\}}([M])\, p_{[M]} - d_2 - \sum_{k=1}^{120} c_{2k} Q_k(c) = 0 \quad (c \in \mathcal{C}_{26}), \\
                   & \sum_{[M]\in\mathcal{O}} \bigl(\bar{\1}_{S'}([M]) - \bar{\1}_{S}([M])\bigr) p_{[M]} = 0 \quad (\text{28 pair diffs, 92 triple diffs}), \\
                   & d_2 - 2 d_0 d - s_{\mathrm{q}} = -d_0^2, \qquad
                     d_2 - d + \sum_{k=1}^{120} c_{2k} + c_{\mathrm{tail}} = 0.
\end{align*}
Because $d^2 \ge 2 d_0 d - d_0^2$ for all $d \in \R$, every feasible measure $d$ satisfies the linearized constraint; updating $d_0 \leftarrow d^\star$ converges in two iterations to $d^\star = 0.6308557$. We solve this 156-row, $961{,}553$-column LP to exact optimality by column generation, pricing all orbit columns via $y^\top R_{[M]} > 10^{-6}$ at each step until zero violated orbits remain. To convert the floating-point dual vector $y$ into a zero-float certificate, we set $c_r := \mathrm{round}(10^7\, y_r) \in \Z$ independently on each of the $153$ constraint rows ($7$ ray orbits, $26$ pair representatives, $28$ pair-difference rows, and $92$ triple-difference rows). Because each difference row contributes $+c_r$ to $S'$ and $-c_r$ to its congruent partner $S$, exact congruence cancellation is preserved automatically by construction. Multiplying by $|D_4| = 8$ eliminates the orbit-averaging denominator, yielding an explicit integer polynomial $p(M) = \sum_{S \subseteq M} c_S$ with $1{,}423$ nonzero raw terms ($|S| \in \{1,2,3\}$). We then compute $B := \max_{M \in \mathcal{M}(X_{25})} p(M)$ exactly in 64-bit integer arithmetic and choose $a := 4{,}540{,}000$ (with a safety margin of $+7{,}718$ above the LP dual value) and $K_0 := 1160$ so that both $\min_{1 \le k \le K_0} H(2k)$ and the infinite-tail ratio enjoy wide safety cushions.

The resulting exact integer parameters are:
\[
  K = ''' + K_d + r''', \qquad
  a = ''' + a_d + r''', \qquad
  W = \sum_{c \in \mathcal{C}_{26}} W_c = ''' + W_d + r''', \qquad
  B = ''' + B_d + r''',
\]
with the 26 exact pair-angle weight totals $W_c$ recorded in Table~\ref{tab:weights} and all 153 compact $D_4$-orbit terms listed explicitly in Appendix~\ref{app:cert}.

\begin{table}[t]
\centering
\caption{All 26 squared cosines $c = \cos^2\theta \in \Q \cap [0, 9/10]$ occurring in $X_{25}$ and their exact integer pair weights $W_c$ in the certified dual polynomial of Theorem~\ref{thm:main}.}
\label{tab:weights}
\small
\begin{tabular}{rr@{\hspace{2.4em}}rr}
\toprule
$c = \cos^2\theta$ & $W_c$ & $c = \cos^2\theta$ & $W_c$ \\
\midrule
''' + pair_weights_table + r'''
\bottomrule
\end{tabular}
\end{table}

\begin{proof}[Proof of Theorem~\ref{thm:main}]
We verify the hypotheses of Theorem~\ref{thm:duality} (with $L = 1$, $X^{(1)} = X_{25}$) in exact integer and rational arithmetic:
\begin{enumerate}
  \item \emph{Finite mask bound:} Exhaustive integer DFS over all $2^{25}$ subsets avoiding the 14 orthonormal bases of Table~\ref{tab:bases} (implemented independently in C without using $D_4$ quotienting, \texttt{scripts/\allowbreak verify\_raw\_masks.c}) enumerates all $7{,}611{,}083$ raw admissible masks and certifies $\max_{M \in \mathcal{M}(X_{25})} p(M) = B = ''' + B_d + r'''$.
  \item \emph{Exact congruence cancellation:} All 25 singleton coefficients sum to $K = ''' + K_d + r'''$, all 300 pair coefficients grouped by exact rational squared cosine $c_{ij}$ sum to the values $W_c$ in Table~\ref{tab:weights}, and all $k=3$ coefficients sum identically to $0$ within every $O(3)$-congruence class (verified both in exact Python \texttt{Fraction} arithmetic and in Lean~4 via \texttt{d425\_k3\_congruence\_\allowbreak cancellation}).
  \item \emph{Harmonic positivity for all $k \ge 1$:} Using the exact rational recurrence~\eqref{eq:even-rec} (Lemma~\ref{lem:even-rec}), we evaluate $H(2k) = a + \sum_{c \in \mathcal{C}_{26}} W_c Q_k(c) \in \Q$ exactly for every $1 \le k \le K_0 := ''' + str(K0_d) + r'''$ and verify $H(2k) > 7{,}800 > 0$ throughout (the minimum is $H(10) \approx 7{,}818.50$). For all $k \ge ''' + str(K0_d + 1) + r'''$, Lemma~\ref{lem:tail-cs} applies: exact rational evaluation at $K_0 + 1 = ''' + str(K0_d + 1) + r'''$ verifies
  \[
    \Biggl(\sum_{c} |W_c|\Biggr) \Biggl(\sum_{c} |W_c|\, \psi\!\left(\frac{''' + str(K0_d + 1) + r'''}{2}(1-c)\right)\Biggr) \le a^2
  \]
  (with ratio $\approx 0.982447 < 1$, independently certified by the Lean~4 kernel in \texttt{d425\_infinite\_\allowbreak tail\_certified}). Hence $H(2k) \ge 0$ holds for every integer $k \ge 1$.
\end{enumerate}
By Theorem~\ref{thm:duality}, every measurable basis-avoiding set $A \subseteq S^2$ of measure $d = \sigma(A)$ satisfies
\[
  ''' + Ka_d + r'''\, d + ''' + aW_d + r'''\, d^2 \le ''' + B_d + r'''.
\]
Evaluating the left-hand side at $d_u = 3\,943 / 6\,250 = 0.63088$ exceeds $B$ by $+100.19$ (cleared-denominator excess $''' + slack_d_str + r''' > 0$, formally verified in Lean~4 as \texttt{d425\_cert\_\allowbreak quadratic\_\allowbreak ineq}). Because $K - a > 0$ and $a + W > 0$, Theorem~\ref{thm:duality} yields $d \le 3\,943 / 6\,250 < 7/11$.
\end{proof}

\subsection{Controlled ablation on \texorpdfstring{$X_{15}$}{X15}, spectral mechanism, and probe comparison}

\begin{proof}[Proof of Theorem~\ref{thm:x15}]
Applying the identical pipeline to the original 15-ray, 6-basis probe $X_{15}$ of~\cite{CDMVZ2026} produces an exact integer dual polynomial of $554$ nonzero terms ($|S| \le 3$) with parameters
\[
  K = ''' + K_x + r''', \quad
  a = ''' + a_x + r''', \quad
  W = ''' + W_x + r''', \quad
  B = ''' + B_x + r''', \quad
  K_0 = ''' + str(K0_x) + r'''.
\]
Exhaustive zero-float verification over all $15{,}764$ raw admissible masks certifies $\max p(M) = B$; exact rational recurrence certifies $H(2k) > 1{,}400 > 0$ for all $1 \le k \le 360$; and Lemma~\ref{lem:tail-cs} certifies $H(2k) \ge 0$ for all $k \ge 361$ (tail ratio $0.971487 < 1$). Since $K - a = ''' + Ka_x + r''' > 0$ and $a + W = ''' + aW_x + r''' > 0$, evaluating the quadratic bound at $d_u = 12\,691 / 20\,000 = 0.63455$ exceeds $B$ (formally verified in Lean~4 as \texttt{m\_perp\_S2\_x15\_ablation\_bound}), proving $\mperp \le 12\,691 / 20\,000 < 7/11$.
\end{proof}

Table~\ref{tab:ablation} summarizes our systematic exploration across nine projective probe families on $S^2$ (every group-quotiented probe verified for subgroup closure and against empirical realizations of the elementary belt $\{|z| < 1/\sqrt{3}\}$ of measure $1/\sqrt{3} \approx 0.577350$). Three structural findings emerge:
\begin{enumerate}
  \item \emph{Harmonic duality is the primary driver:} On $X_{15}$, $D_4$-23, and $X_{25}$, pure GFCN stalls near $0.636$, while adding even Legendre $P_{2k}$ positivity consistently drops the upper bound by $0.0018$--$0.0051$.
  \item \emph{Spectral mechanism of $X_{25}$:} For the elementary basis-avoiding equatorial belt $\{|z| < 1/\sqrt{3}\}$ ($d = 0.57735$), the leading even Legendre energies are $c_2 \approx 0.1852$, $c_4 \approx 0.0093$, $c_6 \approx 0.0134$, $c_8 \approx 0.0114$, and $c_{10} \approx 0.0002$, heavily concentrated in the quadrupolar mode $P_2$. On $X_{25}$, the primal LP extremal spectrum likewise concentrates in $c_2 = 0.1657$ and $c_6 = 0.0339$ while driving $c_4 = 0$ identically. Replacing the 4 rays $D_4(1,1,2)$ of the 16-basis octahedral probe $\mathrm{Int}_{25\mathrm{b}} = O_3 \cup O_4 \cup O_6 \cup O_{12}(2,1,1)$ by $D_4(2,1,0)$ reduces the basis count from $16$ to $14$ but introduces intermediate rational squared cosines $c \in \{1/5,\allowbreak 4/5,\allowbreak 1/10,\allowbreak 9/10,\allowbreak 1/15,\allowbreak 8/15\}$ aligned with the zeros and extrema of $P_4, P_6, P_{10}$, dropping the harmonic bound sharply from $0.634632$ to $0.63088$.
  \item \emph{Near-saturation of 2-point Legendre constraints:} Adding $k=4$ congruences on $X_{25}$ moves the unrounded LP bound only slightly from $0.630856$ to $0.630791$, and coupling five incompatible-symmetry probes ($X_{25}$, $D_6$-19, Peres-21a, Ico-21, $\mathrm{Int}_{25\mathrm{b}}$) together with continuum 2-point inclusion--exclusion constraints $2d-1 \le f(t) \le d$ via Theorem~\ref{thm:duality} yields $0.630845$. This indicates that $X_{25}$ already captures nearly the full power of two-point spherical-harmonic positivity on $\{0,\pm 1,\pm 2\}^3$ probes.
\end{enumerate}

\begin{table}[t]
\centering
\caption{Comparison of pure GFCN vs.\ Spherical-Harmonic GFCN upper bounds on $\mperp$ across verified projective probes (all values $\le 7/11 = 0.636364$ in bold; $k \le 3$ unless noted).}
\label{tab:ablation}
\footnotesize
\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{lrrrccr}
\toprule
Probe & $n$ & Bases & $|G|$ & Pure GFCN & Harmonic GFCN & Gain vs.\ $7/11$ \\
\midrule
$D_4$-13 ($O_3 \cup O_6$) & 13 & 6 & 16 & $0.666667$ & $0.647850$ & $-0.011486$ \\
$D_6$-19 (pole + eq$_6$ + $45^\circ_{12}$) & 19 & 9 & 24 & $0.648649$ & $0.646776$ & $-0.010412$ \\
$D_8$-25 (pole + eq$_8$ + $45^\circ_{16}$) & 25 & 12 & 32 & $0.666667$ & $0.647002$ & $-0.010638$ \\
$\mathrm{Int}_{25\mathrm{b}}$ ($O_3\cup O_4\cup O_6\cup O_{12b}$) & 25 & 16 & 24 & $0.642857$ & \textbf{0.634632} & $+0.001732$ \\
$X_{15}$ (\cite{CDMVZ2026}; Thm.~\ref{thm:x15}) & 15 & 6 & 1 & $0.636364$ & \textbf{0.634550} & $+0.001814$ \\
$C_4$-19 ($C_4$-closure of $X_{15}$) & 19 & 9 & 4 & --- & \textbf{0.632936} & $+0.003428$ \\
$C_4$-23b ($C_4$-19 $\cup\, C_4(2,1,-5)$) & 23 & 13 & 4 & --- & \textbf{0.631757} & $+0.004607$ \\
$D_4$-23 ($X_{25} \setminus \{(1,\pm 1,0)\}$, $k\le 4$) & 23 & 13 & 8 & $0.636447$ & \textbf{0.631682} & $+0.004682$ \\
\textbf{$X_{25}$ ($D_4$-25, Thm.~\ref{thm:main})} & \textbf{25} & \textbf{14} & \textbf{8} & \textbf{0.635936} & \textbf{0.630880} & $\mathbf{+0.005484}$ \\
\bottomrule
\end{tabular}
\end{table}

\section{Independent Verification and Lean~4.36.0 Formalization}

To guarantee mathematical soundness with zero floating-point trust, the companion repository (\url{''' + repo_url + r'''}, MIT license) provides two independent verification layers:

\paragraph{Layer 1: Zero-float, zero-symmetry-trust exact arithmetic audit.}
{\emergencystretch=1em
The verifier \texttt{scripts/\allowbreak verify\_\allowbreak zero\_\allowbreak float.py} (AST-audited by \texttt{tests/\allowbreak test\_\allowbreak certificates.py} to contain zero floating-point literals or calls to \texttt{float}) reads the exact JSON certificates (\texttt{certificates/\allowbreak d425\_\allowbreak exact\_\allowbreak cert.json} and \texttt{x15\_\allowbreak exact\_\allowbreak cert.json}) and independently checks: (1) distinctness of all projective integer rays via exact cross products; (2) exact enumeration of all orthonormal bases; (3) explicit expansion of all $D_4$-orbit terms into $1{,}423$ raw subsets without trusting group symmetry; (4) exact singleton sum $K$, all $26$ pair-angle totals $W_c$, and exact zero-sum cancellation on all $k=3$ $O(3)$-congruence classes; (5) exhaustive 64-bit integer DFS over all $7{,}611{,}083$ raw admissible masks of $X_{25}$ (and $15{,}764$ of $X_{15}$) via the standalone C verifier \texttt{scripts/\allowbreak verify\_\allowbreak raw\_\allowbreak masks.c}, matching $B$ identically; (6) exact Python \texttt{Fraction} evaluation of $H(2k) \ge 0$ via~\eqref{eq:even-rec} for all $1 \le k \le K_0$; (7) the exact rational Cauchy--Schwarz tail condition~\eqref{eq:rat-tail}; and (8) the exact rational quadratic implication for $d_u$. The complete \texttt{pytest} suite passes $3/3$ tests in $14.5\,\mathrm{s}$.\par}

\paragraph{Layer 2: Lean~4.36.0 formalization (\texttt{0 sorry}, \texttt{0 native\_decide}).}
The standalone Lean~4.36.0 library \texttt{lean/S2HarmonicGFCN} (zero external dependencies, compiling cleanly in $<1\,$min) formally verifies 17 theorems across \texttt{Algebra.lean} and \texttt{ProbeD425.lean}, audited via \texttt{AuditAxioms.lean} (reporting only standard Lean axioms \texttt{propext}, \texttt{Classical.choice}, \texttt{Quot.sound}, with four computational theorems using zero axioms):
\begin{itemize}
  \item \emph{Algebraic duality and tail lemmas (\texttt{Algebra.lean}):} discrete weighted Cauchy--Schwarz (\texttt{cauchy\_schwarz\_int}), integer Bernoulli (\texttt{bernoulli\_int}) and second-order Bernoulli inequality (\texttt{second\_order\_\allowbreak bernoulli\_int}, Lemma~\ref{lem:bernoulli2}), monotonicity of the $m=2$ rational tail envelope (\texttt{tail\_envelope\_\allowbreak monotone}, Lemma~\ref{lem:tail-cs}), symbolic derivation of the even-Legendre recurrence~\eqref{eq:even-rec} (\texttt{even\_legendre\_\allowbreak recurrence\_identity}, Lemma~\ref{lem:even-rec}), and the quadratic density implication (\texttt{harmonic\_gfcn\_\allowbreak quadratic\_bound}, Theorem~\ref{thm:duality}).
  \item \emph{Probe geometry, congruence cancellation, infinite tail, and final bounds (\texttt{ProbeD425.lean}):} kernel-decided verification of all 25 rays (\texttt{rays\_distinct\_\allowbreak projective}), exact enumeration of all 14 bases (\texttt{bases\_14\_exact}), $D_4$ closure and isometry preservation (\texttt{d4\_group\_closed}, \texttt{d4\_preserves\_angles}), exact singleton/pair weights and $k=3$ congruence cancellation (\texttt{d425\_orbit\_weights\_\allowbreak and\_pair\_diffs}, \texttt{d425\_k3\_congruence\_\allowbreak cancellation}), exact rational infinite-tail verification at $K_0 = 1160$ (\texttt{d425\_infinite\_tail\_\allowbreak certified}), and the final density bounds (\texttt{m\_perp\_S2\_record\_bound} for $3\,943/6\,250 < 7/11$ and \texttt{m\_perp\_S2\_x15\_\allowbreak ablation\_bound} for $12\,691/20\,000 < 7/11$).
\end{itemize}
For full transparency of verification boundaries, the exhaustive 7.6-million-mask DFS maximum $B = 32{,}074{,}972$, the 1,160 exact rational even-Legendre mode checks $H(2k) \ge 0$ ($1 \le k \le 1160$), and the continuous analytic inputs (Proposition~\ref{prop:parseval} and Laplace's integral in Proposition~\ref{prop:tail}) are certified by Layer~1 and the self-contained proofs in Sections~2--3, rather than re-formalized inside the Lean kernel.

\section{Discussion and Open Directions}

Our bound $\mperp \le 3\,943/6\,250 = 0.63088$ narrows the interval for $\mperp$ to $[0.604919,\allowbreak 0.63088]$. Our multi-probe coupling experiment indicates that two-point spherical-harmonic positivity on modest integer probes plateaus near $0.6308$. Closing the remaining gap of $\approx 0.0260$ toward the Williams--Constantin conjecture $\sigma(N_0) \approx 0.604919$ remains an open challenge; a natural next step is to couple finite projective probes with three-point $O(2)$-stabilizer spherical-harmonic semidefinite constraints (in the spirit of Bachoc--Vallentin and the recent double-cap bounds~\cite{CDMVZ2026doublecap}), where the 3-point correlation of an antipodally symmetric basis-avoiding set satisfies zonal-azimuthal PSD inequalities at every fixed latitude.

\begin{thebibliography}{13}

\bibitem{ACMVZ2024}
G.~Ambrus, A.~Csisz\'arik, M.~Matolcsi, D.~Varga, and P.~Zs\'amboki,
\emph{The density of planar sets avoiding unit distances},
Math.\ Program.\ \textbf{207} (2024), 303--327.

\bibitem{CS2023}
D.~Castro-Silva,
\emph{Geometrical sets with forbidden configurations},
Forum Math.\ Sigma \textbf{11} (2023), e44.

\bibitem{CSOFSV2022}
D.~Castro-Silva, F.~M.~de Oliveira Filho, L.~Slot, and F.~Vallentin,
\emph{A recursive Lov\'asz theta number for simplex-avoiding sets},
Proc.\ Amer.\ Math.\ Soc.\ \textbf{150} (2022), no.~8, 3307--3322.

\bibitem{CDMVZ2026doublecap}
D.~Czifra, \'A.~D\'ucz, M.~Matolcsi, D.~Varga, and P.~Zs\'amboki,
\emph{Improved bounds for the double cap conjecture},
preprint, arXiv:2605.28709 (2026).

\bibitem{CDMVZ2026}
D.~Czifra, \'A.~D\'ucz, P.~Madarasi, D.~Varga, and P.~Zs\'amboki,
\emph{New bounds on simplex-avoiding sets in two dimensions},
preprint, arXiv:2611.23097 (2026).

\bibitem{Kalai2015}
G.~Kalai,
\emph{Some old and new problems in combinatorial geometry I: around Borsuk's problem},
in Surveys in Combinatorics 2015, London Math.\ Soc.\ Lecture Note Ser.~\textbf{424},
Cambridge Univ.\ Press, Cambridge, 2015, pp.~147--174.

\bibitem{KS1967}
S.~Kochen and E.~P.~Specker,
\emph{The problem of hidden variables in quantum mechanics},
J.\ Math.\ Mech.\ \textbf{17} (1967), 59--87.

\bibitem{Perez2019}
A.-M.~Perez,
\emph{On generalizations of the double cap conjecture},
Research Science Institute report, 2019.

\bibitem{Schoenberg1942}
I.~J.~Schoenberg,
\emph{Positive definite functions on spheres},
Duke Math.\ J.\ \textbf{9} (1942), 96--108.

\bibitem{Szego1975}
G.~Szeg\H{o},
\emph{Orthogonal Polynomials}, 4th ed.,
Amer.\ Math.\ Soc.\ Colloq.\ Publ.~\textbf{23}, Providence, RI, 1975.

\bibitem{WC2025}
T.~Williams and A.~Constantin,
\emph{Maximal non-Kochen--Specker sets and a lower bound on the size of Kochen--Specker sets},
Phys.\ Rev.\ A \textbf{111} (2025), no.~1, 012223.

\bibitem{Witsenhausen1974}
H.~S.~Witsenhausen,
\emph{Spherical sets without orthogonal point pairs},
Amer.\ Math.\ Monthly \textbf{81} (1974), no.~10, 1101--1102.

\bibitem{Zakharov2025}
D.~Zakharov,
\emph{Spherical sets avoiding orthonormal bases},
C.\ R.\ Math.\ Acad.\ Sci.\ Paris \textbf{363} (2025), 1351--1362.

\end{thebibliography}

\clearpage
\appendix
\section{Complete Self-Contained Dual Certificate for \texorpdfstring{Theorem~\ref{thm:main}}{Theorem 1.1}}\label{app:cert}

For complete self-contained reproducibility directly from the manuscript, Table~\ref{tab:rays} indexes all $25$ integer rays of $X_{25}$, and Tables~\ref{tab:cert1}--\ref{tab:cert2} list all $153$ compact $D_4$-orbit terms defining the exact dual polynomial $p(M)$ of Theorem~\ref{thm:main}. Each entry $(S, c)$ contributes $c \sum_{g \in D_4} \1_{g(S) \subseteq M}$ to $p(M)$, and each difference entry $(S_1 - S_0, c)$ contributes $c \sum_{g \in D_4} (\1_{g(S_1) \subseteq M} - \1_{g(S_0) \subseteq M})$, where $D_4 \subset SO(3)$ is the 8-element group generated by $(x,y,z) \mapsto (-y,x,z)$ and $(x,y,z) \mapsto (x,-y,-z)$ acting on projective rays $\pm u$. Expanding all 153 entries over $D_4$ and collecting like subsets yields the 1,423-term integer polynomial with $K = ''' + K_d + r'''$, $W = ''' + W_d + r'''$, $B = ''' + B_d + r'''$, $a = ''' + a_d + r'''$, and $K_0 = ''' + str(K0_d) + r'''$.

\begin{table}[ht]
\centering
\caption{Canonical indexing $0, \dots, 24$ of the 25 integer projective rays of $X_{25}$.}
\label{tab:rays}
\footnotesize
\setlength{\tabcolsep}{5pt}
\begin{tabular}{lllll}
\toprule
''' + rays_table + r'''
\bottomrule
\end{tabular}
\end{table}

\begin{table}[ht]
\centering
\caption{Compact $D_4$-orbit dual certificate for Theorem~\ref{thm:main}, entries 1--78 (7 singleton orbits, 26 pair representatives, 28 pair diffs, and first 17 triple diffs).}
\label{tab:cert1}
\scriptsize
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{lr@{\hspace{1.2em}}lr@{\hspace{1.2em}}lr}
\toprule
Term & Coeff.\ $c$ & Term & Coeff.\ $c$ & Term & Coeff.\ $c$ \\
\midrule
''' + app_table_1 + r'''
\bottomrule
\end{tabular}
\end{table}

\begin{table}[ht]
\centering
\caption{Compact $D_4$-orbit dual certificate for Theorem~\ref{thm:main}, entries 79--153 (remaining 75 triple diffs).}
\label{tab:cert2}
\scriptsize
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{lr@{\hspace{1.2em}}lr@{\hspace{1.2em}}lr}
\toprule
Term & Coeff.\ $c$ & Term & Coeff.\ $c$ & Term & Coeff.\ $c$ \\
\midrule
''' + app_table_2 + r'''
\bottomrule
\end{tabular}
\end{table}

\end{document}
'''

with open(f"{proj}/paper/main.tex", "w", encoding="utf-8") as f:
    f.write(tex)
print("Wrote upgraded paper/main.tex with Appendix A (153 compact terms)! slack_d =", slack_d)
