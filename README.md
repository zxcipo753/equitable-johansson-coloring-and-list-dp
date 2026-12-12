# Deterministic Polynomial-Time Equitable Johansson Coloring, Exact Second-Order Order Thresholds, and Equitable List and DP-Coloring

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au) · December 12, 2026

[Manuscript source](main.tex) · [Repository](https://github.com/zxcipo753/equitable-johansson-coloring-and-list-dp) · [Citation metadata](CITATION.cff)

## Prescribed equitable coloring

An equitable coloring of an $n$-vertex graph with $k$ labels has classes of size $\lfloor n/k\rfloor$ or $Q=\lceil n/k\rceil$. A prescription specifies which labels get which sizes. All unqualified logarithms are natural.

[Kierstead and Mubayi’s Conjecture 11](https://arxiv.org/pdf/1005.4079#page=13) has no order hypothesis. Read with a single absolute constant, it fails for stars and regular complete bipartite graphs. A star forces its center into a singleton. In $K_{\Delta,\Delta}$ with odd $\Delta$, a partition into $\Delta$ independent pairs is impossible.

**Theorem 1.** For triangle-free graphs of maximum degree at most $\Delta\ge2$, a deterministic polynomial-time algorithm realizes every prescribed equitable coloring when

$$
k>2\cdot10^7\frac{\Delta}{\ln\Delta},
\qquad n>2\Delta+3Q-6.
$$

The finite integer tests $\mathcal F_{\le}$ and $\mathcal F_{=}$ characterize the exceptional orders for degree at most and exactly $\Delta$. For $k<4\Delta$ the exact onset is one plus the largest accepted integer in $k<n\le\lfloor k(2\Delta-3)/(k-3)\rfloor$, with maximum zero for an empty set. For $k\ge4\Delta$ the onset is one. The tests can construct obstructions and have no claimed polynomial running time. Even at arbitrarily large orders, ordinary coloring can require $\Omega(\Delta/\ln\Delta)$ colors.

## Equitable lists and correspondence coloring

**Theorem 2.** Put $K=2^{500\cdot4096}$ and $x=2^{\lfloor(\log_2 k)/500\rfloor}$. Suppose

$$
k\ge K,\qquad \Delta(G)\le k\frac{\ln x}{8192},\qquad
n\ge k^{11/10},\qquad e(G[N(v)])\le k^2x^{-20}\quad\text{for every }v.
$$

Each vertex has $k$ distinct names. Each edge may forbid an arbitrary matching between the two lists. A deterministic polynomial-time algorithm avoids every forbidden pair and uses each given name at most $Q$ times. With identical lists it realizes any prescribed equitable quotas, including under correspondence constraints. Matching equal names gives the list-coloring case. The palette bound of Theorem 1 implies the size and degree hypotheses here when $k<4\Delta$.

## Sharp order bounds

**Theorem 3.** Let $p$ be the more frequent quota, taking the smaller one in a tie. Any failure under the palette bound of Theorem 1 satisfies $n\le2\Delta+3p-6$. For every integer $j\ge10$ and $p\ge2^{10^6j^2}$ it also satisfies

$$
2\Delta+3p-n\ge2\sqrt{2(1-1/j)p}.
$$

Connected bipartite examples with equal quotas have $2\Delta+3p-n=2\sqrt{2p}+O(1)$. In particular $n-2\Delta=(3-o(1))Q$ is possible. For every fixed $C\ge2\cdot10^7$, let $M_C(\Delta)$ be the largest order of a triangle-free graph of maximum degree at most $\Delta$ failing for some $k>C\Delta/\ln\Delta$, or zero if there is none. With $w=(\ln\Delta)/C$,

$$
\limsup_{\Delta\to\infty}\frac{M_C(\Delta)-2\Delta-6w}{\sqrt w}=-4.
$$

## Further results

- **Minimum palette, Theorem 4.** For triangle-free graphs, $n\ge\Delta+6(\lfloor\ln\Delta\rfloor+1)^2$ implies $\chi_{=}(G)\le3\cdot10^7\Delta/\ln\Delta$. For each fixed $C>0$ the self-contained local lemma construction gives connected examples with $n-\Delta=\Theta_C((\ln\Delta/\ln\ln\Delta)^2)$ and $\chi_{=}(G)>C\Delta/\ln\Delta$. Using Kim’s Ramsey bound[^kim] with the same star attachments increases the excess to $\Theta_C((\ln\Delta)^2/\ln\ln\Delta)$. For $C=3\cdot10^7$ the sufficient excess proved here is larger than this obstruction scale by a factor of order $\ln\ln\Delta$.
- **Small quotas.** For maximum degree at most $d$, order $m\ge3d$ and $p<m$, the reservoir construction gives deterministic prescribed equitable $p$-colorings in two ranges. The first assumes $p\ge K$, $m<p^{11/10}$, $d/p\le(\ln p)/10^6$ and at most $2p^{8/5}$ edges per neighborhood. For fixed $t\ge3$ the second assumes a $K_t$-free graph, $p\ge2^{10^6t^2}$, $m<p^{1+1/(20t)}$ and $d/p\le(\ln p)/(200t)$.
- **Sparse neighborhoods, Theorem 5.** Assume $1<f\le\Delta^2$ and at most $\Delta^2/f$ edges in each neighborhood. For $n\ge4\Delta$, existence holds when $k>10^9\Delta/\ln f$. For $f\ge2$ a deterministic polynomial-time algorithm works when $k>10^{32}\Delta/\ln f$ and either $n\ge(2+f^{-1/1000})\Delta$ or $n\ge2k\min(k,f)^{1/100}$. In the latter range the splitting stops at palettes of size at most $f^{1/40}$, ensuring the order condition of Theorem 2 at every leaf.

[^kim]: J. H. Kim, [The Ramsey number $R(3,t)$ has order of magnitude $t^2/\log t$](https://doi.org/10.1002/rsa.3240070302), *Random Structures Algorithms* **7** (1995), no. 3, 173–207.

## Verification

Both programs are standalone Python 3 scripts using only the standard library.

~~~sh
python3 -B verify_equitable_johansson_core.py
python3 -B verify_equitable_johansson_envelope.py
~~~

- [Core checks](verify_equitable_johansson_core.py) cover exact parameter bounds, rational inequalities, labeled triangle-free graphs through six vertices, small packing and switching instances, local correspondence trials, safe proposals, slot matchings and cut estimates.
- [Envelope checks](verify_equitable_johansson_envelope.py) cover power comparisons, logarithm intervals, finite obstruction families, difference sets and residue counts for connected examples, and sample local transfers, sampling and fractional assignments.

| Program and routine | Parameters | Checks |
|---|---|---|
| Core `small_polynomials` | $2\cdot10^7$ in (1), $K=2^{500\cdot4096}$ | Cutoff and degree conversion in (9) |
| Core `weight_certificates` | $x\ge2^{4096}$, $h=l=10^6$, $\eta=1/800$ | Dyadic scale, moment and cut bounds, mean error in (28) |
| Core `extension_certificates` | $p\ge K$, $u=173/200$, $(\gamma,a,b,c,\delta,\beta)=(0.10,0.12,0.87,0.11,0.97,10^{-6})$ | Both greedy branches in both pools of Corollary 12.2(i), reservoir margins and packing |
| Envelope `boundary_checks` | $a\ge2^{100}$ and samples $s\in\{2,3,6,12\}$ | Local lemma weights, $k=\lfloor 2n/(2q_0+1)\rfloor$ for $q_0=s$ and every adaptive $s\le\lvert R\rvert<(2s+1)^2$, and exact coverage of $R$ in that range |
| Envelope `mixed_test` | Two independent sides and equal positive quotas | Mixed classes and pure completion compared with exhaustive search |
| Envelope `scale_checks` and `extension_checks` (auxiliary) | $H=10^{12}$, $L=10^{11}$, $K=2H$, $X\ge2^{10^{18}}$ | Power and moment comparisons |
| Envelope `boundary_checks` (auxiliary) | $C=10^{30}$ for the threshold samples, nearest-integer rounding for the comparison palettes | Strict logarithmic inequalities and quota multiplicities |

The envelope JSON names the auxiliary tests under `auxiliary_checks`. Its auxiliary $K$ is local to those tests. The programs check finite instances and numerical estimates. The arguments for arbitrary orders, the asymptotics, the sampling induction, the splitting cutoff and the polynomial running time are analytic. Neither program runs the full coloring algorithm at its theoretical scales.

## Citation and license

Please cite Peiwei Wu and Qian Peng, *Deterministic Polynomial-Time Equitable Johansson Coloring, Exact Second-Order Order Thresholds, and Equitable List and DP-Coloring* (2026). The [citation file](CITATION.cff) identifies the release. The repository is distributed under the [MIT License](LICENSE).

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
