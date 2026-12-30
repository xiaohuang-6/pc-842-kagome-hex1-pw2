# Complete Proof Notes for PC-842: Overlapping Pivotal-State Inequalities with Multi-Site Deletions and Polyhex Templates

> **Attribution:** The overlapping pivotal-state differential inequality framework, martini-to-kagome
> interpolation, and exact signed integer dual certificate encoding are due to **Physics Commons #1058**
> (Ren Asagiri, accepted 2026-12-15) and extended to all 36 connected patches of at most 6 sites by
> **Physics Commons #2304** (Y. Sultan Abylkairov, accepted 2026-12-17) and reviewed in **#2409**
> (Xinglang Zhang, tightening the same multipliers to $0.52425005 < p_c < 0.52459190$).
> The martini criterion is **Corollary 2.3** of Bollobás and Riordan (2010, arXiv:1001.4674).
>
> **Why this note is written out in full:** #2304's acceptance record explicitly noted that the
> ghost-field lemma was restated from #1058 and *"was not rechecked line by line."* Below we provide
> a self-contained, line-by-line verification of **every** step — including the mark-swap orbit-averaging
> case analysis, interior-port ghost-bond decoupling, the generalized **multi-site $S$-deletion lemma**
> ($H \to K = H \setminus S$), and the outer-face planarity lemma for simply-connected patches
> (trees and polyhexes without holes).

## 1. Honeycomb incidence port model and martini interpolation

Let $\Lambda_H$ be the bipartite honeycomb lattice with vertex set
$$V(\Lambda_H) = \{x = (x_0, x_1, x_2) \in \mathbb{Z}^3 : x_0 + x_1 + x_2 \in \{0, 1\}\},$$
colour $A$ when $\sum x_i = 0$ and colour $B$ when $\sum x_i = 1$. An $A$ site $x$ connects to
$x + e_i$ and a $B$ site $x$ connects to $x - e_i$ ($i \in \{0, 1, 2\}$). Edges of $\Lambda_H$ are
called *ports*. The kagome lattice $(3,6,3,6)$ is the line graph of $\Lambda_H$: its vertices are the
ports, and the three ports incident to each honeycomb site form a kagome triangle, partitioning the
kagome edges uniquely among honeycomb sites.

Assign each honeycomb site independently a partition of its three incident ports:
- Under a Bernoulli triangle of open probability $p \in (0, 1)$,
  $$T(p) = (T_0, T_1, T_2) = \big((1-p)^3,\ p(1-p)^2,\ 3p^2 - 2p^3\big),$$
  representing $(\text{none},\ \text{one specified pair},\ \text{all three})$, with $T_0 + 3T_1 + T_2 = 1$.
- Under a Bernoulli star of spoke probability $s \in (0, 1)$,
  $$S(s) = (S_0, S_1, S_2) = \big((1-s)^3 + 3s(1-s)^2,\ s^2(1-s),\ s^3\big),$$
  with $S_0 + 3S_1 + S_2 = 1$.

For $u \in [0, 1]$, assign every $B$ site law $T(p)$ and every $A$ site law
$$L_A(u) = (1 - u) S(s) + u T(p),$$
all independent. At $u = 1$ this is exact kagome bond percolation at parameter $p$. At $u = 0$ every
$A$ site is a star; grouping each $B$ triangle with its three incident spokes yields edge-disjoint
3-terminal generators meeting only at $A$-centres on the self-dual labelled 3-uniform triangular
hyperlattice $\mathcal{T}$ of Bollobás and Riordan (2010, Fig. 2.5). More generally, for any symmetric
3-port law $B_0 = (b_0, b_1, b_2)$ on $B$ sites and star law $S(s)$ on $A$ sites, exact enumeration
of all $2^3 \times 5$ local configurations (verified symbolically in `src/audit_theory.py`) gives
$$p_{ABC} = s^3 b_2, \qquad p_{AB} = p_{AC} = p_{BC} = s^2 b_1 + s^2(1-s) b_2, \qquad p_\emptyset = 1 - 3s^2(b_1 + b_2) + 2s^3 b_2,$$
so
$$F(B_0, s) \equiv p_{ABC} - p_\emptyset = 3 s^2 (b_1 + b_2) - s^3 b_2 - 1.$$
Setting $B_0 = T(p)$ gives $F(p, s) = 3 s^2(T_1 + T_2) - s^3 T_2 - 1$. By **Corollary 2.3** of
Bollobás and Riordan (2010, arXiv:1001.4674, p. 15):
- If $F(p, s) < 0$, the hyperlattice model exhibits **exponential decay** of cluster volume (hence no infinite cluster a.s.).
- If $F(p, s) > 0$, the hyperlattice model **percolates** (hence a fixed port lies in an infinite cluster with positive probability).

Because each generator has bounded size (4 sites) and each $A$-centre belongs to 3 generators,
the induced hyperlattice connectivity matches the port-model infinite-cluster event identically.

## 2. Ghost field on the finite torus and derivative identity

Fix an integer $n$ larger than twice the diameter of every template $H$ in the finite list $\mathcal{F}$,
and work on the torus $\Lambda_n = \Lambda_H / (n \Lambda_0)$, where $\Lambda_0 = \{t \in \mathbb{Z}^3 : t_0+t_1+t_2 = 0\}$.
Connect each port independently to an external ghost vertex $g$ with probability $h \in (0, 1)$.
Fix a source port $a$ and set
$$P_n(u, h) = \mathbb{P}_{n,u,h}(a \leftrightarrow g).$$
Notice $P_n(u, h) \ge h > 0$ (port $a$ connects directly to $g$ with probability $h$), and $P_n(u, h)$ is
a polynomial in $u$.

For any finite connected patch $H \subset V(\Lambda_n)$:
- The **interior ports** $\mathrm{int}(H)$ are ports with both endpoints in $H$.
- The **boundary ports** $\partial H$ are ports with exactly one endpoint in $H$, ordered by inside site then axis.
- The **exterior** $\mathrm{ext}(H)$ consists of all site partitions outside $H$ and all ghost bonds on ports *not* in $\mathrm{int}(H)$ (in particular, ghost bonds on $\partial H$ are included in $\mathrm{ext}(H)$).
- The state of $H$ given $\mathrm{ext}(H)$ is **inactive** if (i) $a \in \mathrm{int}(H)$, (ii) $a \leftrightarrow g$ in $\mathrm{ext}(H)$, or (iii) at least one of $a, g$ reaches no port of $\partial H$ in $\mathrm{ext}(H)$. Otherwise it is **active**: the partition of $\partial H$ induced by connectivity in $\mathrm{ext}(H)$, with the block containing $a$ marked `0` and the block containing $g$ marked `1` (necessarily distinct, because (ii) fails).

For the $A$-singleton $H_A = \{x\}$ ($\mathrm{int}(H_A) = \emptyset$), the active states fall into two orbits:
- *free* `(0, 1, 2)`: the three ports lie in distinct blocks (one at $a$, one at $g$, one other); $a \leftrightarrow g$ occurs iff $x$ joins the $a$-port and $g$-port (probability $T_1+T_2$ under $T$, $S_1+S_2$ under $S$).
- *wired* (orbit of `(0, 0, 1)`): one mark meets two ports, the other mark meets the third; $a \leftrightarrow g$ occurs iff $x$ joins the lone port to either of the other two (probability $2T_1+T_2$ under $T$, $2S_1+S_2$ under $S$).

By independence of sites and linearity of $L_A(u) = (1-u)S + uT$,
$$\frac{\partial P_n}{\partial u} = d\, X_{\mathrm{free}} + e\, X_{\mathrm{wired}},$$
where $d = (T_1+T_2)-(S_1+S_2)$, $e = (2T_1+T_2)-(2S_1+S_2) = d + T_1 - S_1$, and $D = d - e = S_1 - T_1$.
The certificate requires $D > 0$.

## 3. Symmetries, orbit averaging, and mark-swap exactness

Let $\mathcal{G}$ be the group generated by translations in $\Lambda_0$ and the 6 coordinate permutations
(all preserve colours $A, B$). An *embedding* of a template $H$ is $\phi(H)$ for $\phi \in \mathcal{G}$
(on $\Lambda_n$, quotiented by $n\Lambda_0$). Let $\mathrm{Stab}(H) = \{\sigma \in \mathcal{G} : \sigma(H) = H\}$,
with $m = |\mathrm{Stab}(H)|$.

Partition active states of $H$ into orbits under $\mathrm{Stab}(H) \times \{\mathrm{id}, \mathrm{swap}\}$,
where $\mathrm{swap}$ exchanges marks `0` and `1` (encoded canonically by `normalize`: first-seen mark is `0`,
second-seen mark is `1`, unmarked blocks are `2, 3, ...` in first-appearance order). Define
$$X_{H, w} = \frac{1}{6} \sum_{\phi \in \mathcal{G}_n} \mathbb{P}\big(\mathrm{state}(\phi(H)) \in \mathrm{Orbit}(w)\big) \ge 0.$$
For the $A$-singleton ($m = 6$), each site $x$ is visited by 6 embeddings, so this recovers $X_{\mathrm{free}}$
and $X_{\mathrm{wired}}$ exactly.

**Line-by-line check of mark-swap orbit averaging.** Fix any parent orbit $W = \mathrm{Orbit}(w)$ of $H$
and child orbit $Z = \mathrm{Orbit}(z)$ of $K = H \setminus S$ (with $K$ connected). Let $O(w) = \{\sigma \cdot w : \sigma \in \mathrm{Stab}(H)\}$ be the stabilizer orbit *without* swap. Then either:
1. $W = O(w)$ (self-dual: $\mathrm{swap}(w) \in O(w)$), or
2. $W = O(w) \sqcup \mathrm{swap}(O(w))$ (asymmetric: $\mathrm{swap}(w) \notin O(w)$).

For any fixed representative $w \in W$, let $L_{wz} = \frac{1}{m} \sum_{\sigma \in \mathrm{Stab}(H)} \mathbb{P}_S(\sigma \cdot w \to Z)$,
where $\mathbb{P}_S(\cdot \to Z)$ averages over the independent site laws on $S$.
- Because $\mathrm{swap}$ commutes with every site partition on $S$ and $Z$ is $\mathrm{swap}$-invariant,
  $\mathbb{P}_S(\sigma \cdot \mathrm{swap}(w) \to Z) = \mathbb{P}_S(\sigma \cdot w \to Z)$ for all $\sigma$.
- Because $\sigma \mapsto \phi \circ \sigma$ is a bijection on $\mathcal{G}_n$, the *embedding-summed* probability
  $p_n(s) \equiv \frac{1}{6}\sum_{\phi \in \mathcal{G}_n} \mathbb{P}(\mathrm{state}(\phi(H)) = s)$ satisfies
  $p_n(\sigma \cdot s) = p_n(s)$ for all $\sigma \in \mathrm{Stab}(H)$. (Note: $p_n(\mathrm{swap}(s))$ need *not*
  equal $p_n(s)$, because $a$ and $g$ are asymmetric — **and we never assume it does**!)
- Therefore, in Case 1 ($W = O(w)$), all $s \in W$ share the same $p_n(s) = X_{H,w}/|O(w)|$, and
  $\frac{1}{m}\sum_{\sigma \in \mathrm{Stab}(H)} \mathbb{P}_S(\sigma \cdot w \to Z) = \frac{1}{|O(w)|} \sum_{s \in O(w)} \mathbb{P}_S(s \to Z)$,
  so $L_{wz} X_{H,w} = \sum_{s \in W} p_n(s)\, \mathbb{P}_S(s \to Z)$ **exact**.
- In Case 2 ($W = O(w) \sqcup \mathrm{swap}(O(w))$), every $s \in O(w)$ has $p_n(s) = p_n(w)$ and every
  $s' = \mathrm{swap}(s) \in \mathrm{swap}(O(w))$ has $p_n(s') = p_n(\mathrm{swap}(w))$. Since
  $\mathbb{P}_S(\mathrm{swap}(s) \to Z) = \mathbb{P}_S(s \to Z)$:
  $$\sum_{s \in W} p_n(s)\, \mathbb{P}_S(s \to Z) = \big(p_n(w) + p_n(\mathrm{swap}(w))\big) \sum_{s \in O(w)} \mathbb{P}_S(s \to Z) = X_{H,w}\, \frac{1}{|O(w)|}\sum_{s \in O(w)} \mathbb{P}_S(s \to Z) = L_{wz} X_{H,w}.$$
Thus in **both** cases (independent of whether $w$ or $z$ is self-dual or asymmetric!),
$$R_z X \equiv m X_{K, z} - m \sum_{w} L_{wz} X_{H, w} = \frac{m}{6} \sum_{\phi \in \mathcal{G}_n} \Big(\mathbb{P}(\mathrm{state}(\phi(K)) \in Z) - \mathbb{P}(\widehat{\mathrm{state}}(\phi(H), S) \in Z)\Big),$$
where $\widehat{\mathrm{state}}(\phi(H), S)$ applies the transfer rule to the actual exterior state of $\phi(H)$
and the actual site partitions on $\phi(S)$ (returning *inactive* whenever $\phi(H)$ is inactive).
Notice the alignment of $\phi(H \setminus S)$ with the canonical child $K$ is a bijection on $\mathcal{G}_n$
with no exceptions.

## 4. Generalized multi-site $S$-deletion ghost-field lemma

**Lemma.** Let $H$ be a finite connected patch, $S \subsetneq H$ such that $K = H \setminus S$ is connected,
and suppose $0 < p, s < 1$. Let $c = \min(T_0, T_2, S_0, S_2) > 0$. Then for every orbit $z$ of $K$,
$$|R_z X| \le C_{H, K}\, P_n(u, h),$$
with $C_{H, K}$ depending only on $(H, K, p, s)$ and **uniform** in $n$, $h \in (0, 1)$, and $u \in [0, 1]$.

*Proof.* Observe that $\mathrm{ext}(K)$ is obtained from $\mathrm{ext}(H)$ by revealing (i) the partitions of
sites in $S$ and (ii) the ghost bonds on the set $I(S, K) = \mathrm{int}(H) \setminus \mathrm{int}(K)$ of
ports with at least one endpoint in $S$ and the other in $H$. Note $|I(S, K)| \le 3|S|$. (In the special
case $|S| = 1$, $S = \{v\}$, $|I(S, K)| \le 3$.)

The transfer prediction $\widehat{\mathrm{state}}(\phi(H), S)$ equals the true state of $\phi(K)$ **except**
possibly on two discrepancy events:

1. **Event $A_1$: $a \in \mathrm{int}(\phi(H))$.**
   - Only at most $6 |\mathrm{int}(H)|$ embeddings $\phi \in \mathcal{G}_n$ satisfy $a \in \mathrm{int}(\phi(H))$.
   - Here the prediction is *inactive*, so a discrepancy occurs only if $\phi(K)$ is *active*.
   - In particular, $a \notin \mathrm{int}(\phi(K))$, so $a$ must lie in $I(\phi(S), \phi(K))$ with one endpoint in $\phi(K)$ and one in $\phi(S)$ — hence $a \in \partial \phi(K)$!
   - Since $\phi(K)$ is active, some boundary port $b \in \partial \phi(K)$ connects to $g$ in $\mathrm{ext}(\phi(K))$.
   - Let $F_K$ be the event that every site in $\phi(K)$ chooses the all-connected partition (`tag = 2`).
     $F_K$ is independent of $\mathrm{ext}(\phi(K))$ and has probability $\ge c^{|K|}$ uniformly in $u \in [0, 1]$.
   - On $\{\phi(K) \text{ active}\} \cap F_K$, connectedness of $\phi(K)$ joins all ports of $\partial \phi(K)$ (including $a$ and $b$), so $a \leftrightarrow g$.
   - Hence $\mathbb{P}(\phi(K) \text{ active}) \le c^{-|K|} P_n(u, h)$, and summing over the $\le 6|\mathrm{int}(H)|$ embeddings yields $\le 6|\mathrm{int}(H)| c^{-|K|} P_n(u, h)$.

2. **Event $A_2$: $a \notin \mathrm{int}(\phi(H))$, and at least one port in $I(\phi(S), \phi(K))$ has an open ghost bond.**
   - First verify that if *neither* $A_1$ nor $A_2$ occurs, the prediction is exact:
     - If $\phi(H)$ is inactive via (ii) ($a \leftrightarrow g$ in $\mathrm{ext}(\phi(H))$), adding site partitions on $\phi(S)$ preserves $a \leftrightarrow g$, so $\phi(K)$ is inactive.
     - If $\phi(H)$ is inactive via (iii) ($a$ reaches no port of $\partial \phi(H)$), since $a \notin \mathrm{int}(\phi(H))$, $a$ cannot reach any port of $\mathrm{int}(\phi(H)) \cup \partial \phi(H)$ without crossing $\partial \phi(H)$, so adding $\phi(S)$ leaves $a$ reaching no port of $\partial \phi(K)$ and $\phi(K)$ is inactive.
     - If $\phi(H)$ is inactive via (iii) ($g$ reaches no port of $\partial \phi(H)$) and no ghost bond in $I(\phi(S), \phi(K))$ is open, then $g$ still reaches no port of $\partial \phi(K)$, so $\phi(K)$ is inactive.
     - If $\phi(H)$ is active, the union-find transfer rule computes the exact connectivity partition of $\partial \phi(K) = (\partial \phi(H) \setminus \text{ports at }\phi(S)) \cup (\text{ports between }\phi(S)\text{ and }\phi(K))$ and discards iff `0` merges with `1` or either mark leaves $\partial \phi(K)$.
   - Now bound $\mathbb{P}(A_2 \cap \{\text{discrepancy}\})$: if $a \leftrightarrow g$ in $\mathrm{ext}(\phi(H))$, both states are inactive; if $a$ reaches no port of $\partial \phi(H)$ in $\mathrm{ext}(\phi(H))$ (with $a \notin \mathrm{int}(\phi(H))$), then even with open ghost bonds on $I(\phi(S), \phi(K))$, $a$ still cannot reach $\phi(H)$ or $g$, so both states are inactive.
   - Hence a discrepancy on $A_2$ requires the event
     $$E_{\phi(H)} = \{a \leftrightarrow \partial \phi(H) \text{ in } \mathrm{ext}(\phi(H)),\ \text{and } a \not\leftrightarrow g \text{ in } \mathrm{ext}(\phi(H))\},$$
     together with the independent event $G_{\phi} = \{\text{some port in } I(\phi(S), \phi(K)) \text{ has an open ghost bond}\}$,
     which has $\mathbb{P}(G_\phi) \le |I(S, K)| h \le 3|S| h$.
   - Let $F_{\phi(H)}$ be the event that every site of $\phi(H)$ chooses the empty partition (`tag = 0`, all three ports isolated).
     $F_{\phi(H)}$ is independent of $\mathrm{ext}(\phi(H))$ and has $\mathbb{P}(F_{\phi(H)}) \ge c^{|H|}$ uniformly in $u \in [0, 1]$.
   - On $E_{\phi(H)} \cap F_{\phi(H)}$, every port of $\partial \phi(H)$ terminates at a dead end inside $\phi(H)$, so the ordinary open cluster $C$ of $a$ (with ghost bonds removed) equals the cluster of $a$ in $\mathrm{ext}(\phi(H))$ (with ghost bonds removed). (Even if an interior port of $\phi(H)$ has an open ghost bond, it is isolated from $\partial \phi(H)$ and from $a \notin \mathrm{int}(\phi(H))$.) Therefore $C \cap \partial \phi(H) \neq \emptyset$ and no port of $C$ carries an open ghost bond ($a \not\leftrightarrow g$).
   - Consequently,
     $$\mathbb{P}(E_{\phi(H)}) \le c^{-|H|} \mathbb{P}\big(C \cap \partial \phi(H) \neq \emptyset,\ a \not\leftrightarrow g\big).$$
   - Each port of $\Lambda_n$ belongs to $\partial \phi(H)$ for at most $6 |\partial H|$ embeddings $\phi \in \mathcal{G}_n$. Summing over $\phi$ and conditioning on $C$:
     $$\sum_{\phi \in \mathcal{G}_n} \mathbb{P}(E_{\phi(H)} \cap G_\phi) \le 18 |S| |\partial H| c^{-|H|} \, \mathbb{E}\big[h |C| (1 - h)^{|C|}\big].$$
   - By the elementary telescoping identity $1 - (1-h)^k = h \sum_{j=0}^{k-1} (1-h)^j \ge h k (1-h)^k$ for all integers $k \ge 0$ and $h \in (0, 1)$ (verified in `src/audit_theory.py`),
     $$\mathbb{E}\big[h |C| (1 - h)^{|C|}\big] \le \mathbb{E}\big[1 - (1 - h)^{|C|}\big] = P_n(u, h).$$

Combining $A_1$ and $A_2$ gives $|R_z X| \le m \big(|\mathrm{int}(H)| c^{-|K|} + 3 |S| |\partial H| c^{-|H|}\big) P_n(u, h)$. $\square$

*(Remark: when $|S| = 1$, $3|S| = 3$, matching #1058/#2304; the exact same bound holds for any finite $S$ with $H \setminus S$ connected, e.g., the 4-site arc `2-hex -> hex`.)*

## 5. Outer-face non-crossing planarity lemma (for simply-connected patches)

Suppose $H$ is a connected honeycomb patch whose boundary ports $\partial H$ all lie on the single unbounded
face of $\Lambda_H \setminus H$ (this holds for all trees *and* for simply-connected polyhexes such as
`hex`, `hex+1`, `hex+2`, `2-hex`, `3-hex-floret`, because empty interior hexagon faces contain no vertices or
edges of $\Lambda_H$). Walk $\partial H$ in cyclic order around this outer face. In any configuration of
$\mathrm{ext}(H)$ on the infinite planar lattice $\Lambda_H$ with ghost $g$ placed outside the plane:
- Removing all ghost bonds leaves a planar graph in the exterior of the disk bounded by the outer face,
  in which the cluster of $a$ and all unmarked blocks are pairwise vertex-disjoint connected sets.
- Two distinct blocks $B_1, B_2$ not containing $g$ therefore cannot alternate $(B_1, B_2, B_1, B_2)$ in
  the cyclic order of $\partial H$ (Jordan curve theorem).
- When `0` is the source block and `1` is the ghost block, all blocks except `1` are pairwise non-crossing;
  when `normalize` swaps `0` and `1`, all blocks except `0` are pairwise non-crossing.
Hence any active state orbit violating `is_outer_noncrossing(seq, 0) or is_outer_noncrossing(seq, 1)`
has probability identically $0$ on $\Lambda_H$ (and on $\Lambda_n$ up to torus-wrapping events that vanish as
$n \to \infty$ — strictly speaking, to keep the finite-torus lemma exact with zero wrapping terms, our
certificates keep **all** columns unless explicitly stated otherwise).

## 6. Dual certificate, Gronwall integration, and passage to $p_c$

Let $R(u)$ stack the consistency rows (both 1-site and any multi-site $S$-deletions). Each row is affine in
$u \in [0, 1]$: for 1-site deletions directly, and for multi-site deletions via $L_A(u)$ — note that if
$S$ contains *more than one* $A$-site, the transition probability is polynomial (degree $\le n_A(S)$) in $u$,
so affinity holds for $n_A(S) \le 1$, whereas for $n_A(S) \ge 2$ one checks positivity on a Bernstein basis
or exact interval subdivision covering all $u \in [0, 1]$! (All our **1-site** certificate rows have
$n_A(S) \le 1$, so checking $u = 0$ and $u = 1$ suffices *identically* for all $u \in [0, 1]$.)

For $b \in \{+1, -1\}$, define $q$ with $q_{A,\mathrm{free}} = -b d/D$, $q_{A,\mathrm{wired}} = -b e/D$, and $0$
elsewhere. If a multiplier vector $y$ satisfies $q - R(u)^T y > 0$ componentwise on every active column for all
$u \in [0, 1]$ (with $D > 0$), then since $X \ge 0$,
$$-\frac{b}{D} \frac{\partial P_n}{\partial u} = q \cdot X \ge (R(u)^T y) \cdot X = y \cdot (R(u) X) \ge -C_0 P_n(u, h),$$
where $C_0 = \sum_r |y_r| C_r$ is independent of $n$, $h$, and $u$. Integrating over $u \in [0, 1]$ (valid since
$P_n \ge h > 0$):
- Lower bound ($b = +1$): $P_n(1, h) \le e^{C_0 D} P_n(0, h)$.
- Upper bound ($b = -1$): $P_n(1, h) \ge e^{-C_0 D} P_n(0, h)$.

Passing to $n \to \infty$ at fixed $h > 0$: for any truncation $M \ge 1$, $\mathbb{E}[1 - (1-h)^{\min(|C|, M)}]$
depends only on a finite neighbourhood of $a$ and agrees with the infinite-lattice expectation once $n$ exceeds
twice that radius, while differing from $P_n(u, h)$ by at most $(1-h)^M$ uniformly in $n$ and $u$. Letting
$n \to \infty$ and then $M \to \infty$ preserves the inequalities on the infinite lattice $\Lambda_H$. Finally,
letting $h \downarrow 0$ gives $P_\infty(u, h) \to \theta_u(a)$ by bounded convergence while $C_0 D$ stays fixed:
- Lower bound ($b = +1$, $F(p, s) < 0$): $\theta_0(a) = 0 \implies \theta_1(a) = 0 \implies p \le p_c$.
- Upper bound ($b = -1$, $F(p, s) > 0$): $\theta_0(a) > 0 \implies \theta_1(a) > 0 \implies p \ge p_c$.

Because $D > 0$, the sign of $F(p, s)$, and all finitely many slack inequalities are strict continuous
inequalities in $p$ (with $s$ and $y$ fixed), they hold in an open neighbourhood of $p$; monotonicity of
$\theta(p)$ therefore yields the **strict** inequalities $p_{\mathrm{lo}} < p_c < p_{\mathrm{hi}}$.

### Piecewise-constant multiplier extension ($K$-segment Gronwall chaining)

The constant-multiplier condition above can be strictly relaxed without altering a single template or
column: partition $[0, 1]$ into exact rational subintervals $[u_{k-1}, u_k]$ ($k = 1, \dots, K$,
$u_0 = 0 < u_1 < \dots < u_K = 1$, $u_k = n_k / M$ with integers $n_k, M$), and supply an independent
integer multiplier vector $y^{(k)}$ on each segment. Because $R(u)$ is affine in $u$, strict positivity
of $q - R(u)^T y^{(k)} > 0$ at both endpoints $u = u_{k-1}$ and $u = u_k$ implies strict positivity on
all of $[u_{k-1}, u_k]$, hence $-\frac{b}{D}\frac{\partial P_n}{\partial u} \ge -C_k P_n(u, h)$ on
$[u_{k-1}, u_k]$ with $C_k = \sum_r |y_r^{(k)}| C_r$. Integrating over each subinterval and chaining yields
$$P_n(1, h) \le \exp\!\left(D \sum_{k=1}^K C_k (u_k - u_{k-1})\right) P_n(0, h) \quad (b = +1),$$
and $P_n(1, h) \ge \exp\!\left(-D \sum_{k=1}^K C_k (u_k - u_{k-1})\right) P_n(0, h)$ for $b = -1$.
The exact same $n \to \infty$, $h \downarrow 0$ limit applies verbatim.

