# Certified Upper Bound for the Beardwood–Halton–Hammersley Euclidean TSP Constant ($C_{12a} \le 2085559/2500000 = 0.8342236^*$)

## 1. Statement of Result

Let $C_{12a} = \beta_2$ be the Beardwood–Halton–Hammersley (BHH) planar Euclidean TSP constant `[BHH1959]`: for $n$ i.i.d. uniform points in $[0, 1]^2$, the shortest tour length $L_n$ satisfies $L_n / \sqrt{n} \to \beta_2$ a.s. and in expectation. Using a window-6 strip-TSP Markov decision process (MDP), Edmundson–Madansky edge majorization, cycle-free two-way symmetric side attachments, and separately written IEEE-754 `FE_UPWARD` Bellman verification over $18{,}101{,}898{,}144$ retained states, we obtain

$$
\beta_2 = C_{12a} \le \frac{2085559}{2500000} = 0.8342236^*.
$$

### Prior Bounds and Verification Standard

Classically, `[BHH1959]` proved $\beta_2 \le 0.92117$, `[S2015]` added zigzag corrections, `[YC2023]` proved $< 0.90304$ in the 2023 preprint ($0.9038$ in the 2026 journal version), and `[GG2026]` introduced band crossovers ($0.90367$). Recent computer-assisted bounds (`*`) reached $0.8810$ (`[DC2026]`), $0.8618^*$ (`[O2026]`), $0.845488771640^*$ (`[Kir2026b]`, Poisson MDP with GMP/Arb), $0.844356219167^*$ (`[O2026b]`), and $0.8356^*$ (`[KC2026]`, window-5 spur MDP over $6{,}752{,}305{,}152$ states, $g = 0.8355995493792606$).

Our $0.8342236^*$ lowers the bound of `[KC2026]` by approximately $0.00137595$. Building on `[GG2026]`, `[O2026]`, `[Kir2026b]`, and `[KC2026]`, we use $w=6$ linear forests ($T = 159$, $833$ actions), $N_y = 11$ symmetric heights ($6/11$ first-bin reflection reduction), cycle-free `2way_sym` side attachments, a zero-`libm`-trust C11 table auditor, and `uint16/4096` block Gauss–Seidel C11 programs. This is a computer-assisted certificate (`*`), not a proof-assistant kernel proof.

---

## 2. Unit-Intensity Poisson Strip Model and Exact Symmetric Discretization

Let $K := \lceil \sqrt{n} / W \rceil$, $W = 2.45$ (enclosed in $[W_{\mathrm{dn}}, W_{\mathrm{up}}] = [\mathrm{nextafter}(W, -\infty), \mathrm{nextafter}(W, +\infty)] \ni 49/20$). Embed $[0, \sqrt{n}]^2$ into $[0, \sqrt{n}] \times [-W, (K + 1) W]$ and partition it into $K + 2$ full-width horizontal strips $S_0, \dots, S_{K+1}$ of width $W$ with an independent unit-intensity planar Poisson process (auxiliary points outside $[0, \sqrt{n}]^2$ are shortcut out at the end without increasing tour length). Couple each $S_m \subset [0, \infty) \times [0, W]$ to an independent unit-intensity Poisson extension on $(-\infty, 0) \times [0, W]$, forming a horizontally unbounded unit-intensity Poisson strip $\widetilde{\Pi}_m$ on $\mathbb{R} \times [0, W]$. Ordering $S_m$'s arrivals on $[0, \infty)$ by $0 < X_1 < X_2 < \dots$ gives:

- i.i.d. gaps $G_k \sim \mathrm{Exp}(1)$ with $\Delta X_k = X_k - X_{k-1} = G_k / W$, and
- i.i.d. heights $U_k \sim \mathrm{Uniform}[0, 1]$ with $Y_k = W U_k$.

### Exact Rational Discretization and State Space

1. **Gap bins ($N_g = 6$)**: Exact cutpoints $a_0 = 0, a_1 = \frac{4}{25}, a_2 = \frac{11}{25}, a_3 = \frac{41}{50}, a_4 = \frac{13}{10}, a_5 = \frac{19}{10}, a_6 = \infty$, with $p_g(j) = e^{-a_j} - e^{-a_{j+1}}$ ($j < 5$), $p_g(5) = e^{-a_5}$.
2. **Height bins ($N_y = 11$, `edge0.075`)**: Exact cutpoints $u_0 = 0, u_1 = \frac{3}{40}, u_k = \frac{27 + 34(k - 1)}{360}$ ($k = 2, \dots, 9$), $u_{10} = \frac{37}{40}, u_{11} = 1$ (outer width $3/40 = 0.075$, nine interior bins of width $17/180$), satisfying exact integer symmetry $u_k + u_{11-k} = 1$ (checked by `c12a_table_audit`).
3. **Linear-forest state space ($w = 6$)**: The window tracks $5$ observed points $\{0, \dots, 4\}$ via a pairing topology $\tau \in \{0, \dots, T-1\}$ on slots $\{0, \dots, 5\}$ (degree-0, degree-1 partner, completed `-1`, starting at `(1, 0, 0, 0, 0, 0)`), four gap bins $(g_1, \dots, g_4)$, and five height bins $(y_0, \dots, y_4)$. BFS over cycle-free actions (shift degree-2 slot 0; side-skip `atype=3` from degree-0 $y_0 \in \{0, 10\}$; doubled internal spur `atype=4` onto a non-isolated or interior slot $u \in \{1, \dots, 5\}$; degree-1 extension `atype=1`; cycle-free degree-0 insertion `atype=2`) yields $T = 159$ topologies and $833$ actions.
4. **First-bin reflection reduction ($6/11$ retained state set)**: Reflection $U \mapsto 1 - U$ ($y \mapsto N_y - 1 - y$) preserves the Poisson law, $p_y(y) = p_y(N_y - 1 - y)$, `2way_sym` side costs, and Euclidean lengths. Restricting $y_0 \in \{0, \dots, 5\}$ ($N_{y,\mathrm{half}} = 6$) retains
   $$N = 159 \times 6^4 \times 11^4 \times 6 = 18{,}101{,}898{,}144$$
   states $\mathcal{S}$ ($6/11$ of $33{,}186{,}813{,}264$). This is a partial reduction, not the full orbit quotient: when $y_0 = 5$ (central bin) and a later bin $y_k \neq 5$, both reflected tuples remain in $\mathcal{S}$ as harmless redundancy.

---

## 3. Adapted Post-Observation Bellman Inequality and Reduction to $\beta_2 \le g$

### 3.1 Exact Bellman Operator Verified by `verify_c12a.c`

To run the reduced-state policy on physical coordinates, maintain an orientation sign $\omega_t \in \{+1, -1\}$ ($\omega_1 = +1$ if $y_0^{\mathrm{phys}} \le 5$, else reflecting the window with $\omega_1 = -1$). From $s = (\tau, g_1, \dots, g_4, y_0, \dots, y_4) \in \mathcal{S}$, slot $5$ arrives with independent $(g_{\mathrm{new}}, y_{\mathrm{new}})$ (oriented by $\omega_t$). **After observing $(g_{\mathrm{new}}, y_{\mathrm{new}})$**, the policy picks cycle-free $a \in \mathcal{A}(s, y_{\mathrm{new}})$, pays $\bar{c}(s, g_{\mathrm{new}}, y_{\mathrm{new}}, a)$, and shifts forward: if $y_1 \ge 6$, reflect the successor window and flip $\omega_{t+1} = -\omega_t$; if $y_1 \le 5$ (including central bin $y_1 = 5$), do not reflect and keep $\omega_{t+1} = \omega_t$. Because `atype=3` requires canonical $y_0 = 0$ ($y_0 \le 5$ in $\mathcal{S}$, `skip_mask` allows only $\{0, 10\}$), $\omega_t$ recovers the physical skip side unambiguously: $\omega_t = +1 \Rightarrow B_m$ ($y_0^{\mathrm{phys}} = 0$), $\omega_t = -1 \Rightarrow T_m$ ($y_0^{\mathrm{phys}} = 10$). Write $S'(s, g_{\mathrm{new}}, y_{\mathrm{new}}, a) \in \mathcal{S}$ for the deterministic successor.

Let $\bar{p}_g(j) \ge p_g(j)$, $\bar{p}_y(k) \ge p_y(k)$ be audited upper probability enclosures (`+ 1e-14`) and $V : \mathcal{S} \to [0, M]$ be a bounded nonnegative potential (`uint16_t / 4096`, exact in binary64). Across every retained state $s \in \mathcal{S}$, `verify_c12a.c` certifies under `FE_UPWARD` the **post-observation Bellman inequality**:

$$
\sum_{g_{\mathrm{new}}=0}^{N_g - 1} \sum_{y_{\mathrm{new}}=0}^{N_y - 1} \bar{p}_g(g_{\mathrm{new}}) \, \bar{p}_y(y_{\mathrm{new}}) \min_{a \in \mathcal{A}(s, y_{\mathrm{new}})} \Big( \bar{c}(s, g_{\mathrm{new}}, y_{\mathrm{new}}, a) + V\big(S'(s, g_{\mathrm{new}}, y_{\mathrm{new}}, a)\big) \Big) - V(s) \le g \qquad \forall s \in \mathcal{S}.
$$

Since $\bar{c}, V \ge 0$ and $\bar{p}_g \ge p_g, \bar{p}_y \ge p_y$, the same inequality holds for exact expectation $\mathbb{E}_{(g_{\mathrm{new}}, y_{\mathrm{new}})}[\min_a(\bar{c} + V(S'))] - V(s) \le g$.

### 3.2 Measurability, Conditional Independence, and Convex-Order Majorization

Let $\pi^*(s, g_{\mathrm{new}}, y_{\mathrm{new}}) \in \arg\min_{a \in \mathcal{A}(s, y_{\mathrm{new}})} (\bar{c} + V(S'))$ be the stationary adapted policy. Then:

1. **Bin-measurability**: At step $t$, $\pi^*$ depends only on discrete bins $\mathcal{F}^{\mathrm{bin}} = \{(g_k, y_k)\}_{k \ge 1}$ up to $t + w - 1$, never on sub-bin positions $(G_k, U_k)$.
2. **Conditional independence**: Given $\mathcal{F}^{\mathrm{bin}}$, $G_k \sim \mathrm{Exp}(1) \mid [a_{g_k}, a_{g_k+1})$ and $U_k \sim \mathrm{Uniform}[u_{y_k}, u_{y_k+1}]$ remain mutually independent.
3. **Convex-order majorization**: For an internal edge between $t$ and $t + r$ ($1 \le r \le 5$, or $2\times$ for a doubled spur), joint convexity of $\phi(\Delta x, \Delta y) = \sqrt{\Delta x^2 + \Delta y^2}$ gives
   $$\mathbb{E}\!\left[\sqrt{\left(\frac{1}{W}\sum_{i=1}^{r} G_{t+i}\right)^2 + W^2 (U_t - U_{t+r})^2} \;\middle|\; \mathcal{F}^{\mathrm{bin}}\right] \le \bar{d}_r(g_{t+1}, \dots, g_{t+r}; y_t, y_{t+r}),$$
   replacing truncated gaps by two-point Edmundson–Madansky majorants, uniform height bins by trapezoidal majorants, exact dyadic convolution ($h = 2^{-6}$ in `c12a_table_audit.c`), and bounding the exponential tail $[a_5 + T_{\mathrm{tail}}, \infty)$ via $\sqrt{\Delta x^2 + \Delta y^2} \le \Delta x + |\Delta y|$.

### 3.3 Joint Realization of Cycle-Free Two-Way Side-Strip Attachments (`2way_sym`)

On the padded full-width strips $S_0, S_1, \dots, S_K, S_{K+1}$, every interior strip $S_1, \dots, S_K$ has exact full-width neighbors on both sides. We realize `atype=3` side-skips jointly without cycles or double counting:

1. **Backbone invariance**: In each interior strip $S_m$ ($1 \le m \le K$), the safe interior $I_m$ ($1 \le y_k \le N_y - 2$) is ineligible for `atype=3` (enforced by `skip_mask == (1 << 0) | (1 << (Ny - 1))` in `c12a_table_audit.c` and `verify_c12a.c`), leaving only outer skip zones $B_m$ ($y_k = 0$, width $\tau_{\mathrm{bot}} = u_1 W$) and $T_m$ ($y_k = N_y - 1$, width $\tau_{\mathrm{top}} = (1 - u_{N_y-1}) W$). Because `atype=4` forbids attaching an internal doubled spur to any degree-0 vertex in a skip bin, every point in $I_m$ and every non-skipped point in $B_m \cup T_m$ lies in the connected strip graph $G_m$ (a backbone path $P_m$ decorated with doubled internal spurs, §3.4).
2. **Global random parity**: Draw one fair coin $\sigma_0 \in \{0, 1\}$ independent of $\{\widetilde{\Pi}_m\}$ and $\pi^*$. Across boundary $(S_m, S_{m+1})$ ($0 \le m \le K$), let parity be $(m + \sigma_0) \bmod 2$:
   - Parity $0$: skipped $p \in T_m$ target their nearest point in the coupled unbounded band $\widetilde{I}_{m+1} \subset \widetilde{\Pi}_{m+1}$ (vertical slice $[\tau_{\mathrm{bot}}, W - \tau_{\mathrm{top}}]$); skipped $q \in B_{m+1}$ target $\widetilde{I}_m \cup \widetilde{T}_m \subset \widetilde{\Pi}_m$ (slice $[0, W - \tau_{\mathrm{bot}}]$).
   - Parity $1$: roles reverse — skipped $q \in B_{m+1}$ target $\widetilde{I}_m$ (slice $[\tau_{\mathrm{top}}, W - \tau_{\mathrm{bot}}]$), and skipped $p \in T_m$ target $\widetilde{B}_{m+1} \cup \widetilde{I}_{m+1}$ (slice $[0, W - \tau_{\mathrm{top}}]$).
3. **Acyclicity & parity**: For *either* value of $\sigma_0$, near-mode skipped points attach either to a safe-interior (or padding-strip) backbone vertex or to a safe-mode skipped point that attaches directly to the opposite safe interior. Thus side attachments form a depth-$\le 2$ forest of doubled edges rooted on the strip backbones: all endpoint degrees change by $+2$ (even), every skipped point connects to a backbone, and no isolated cycle forms.
4. **Exact unbounded-band expectation**: Because $\pi^*$ ignores $\sigma_0$ and adjacent strips, and each target band $\mathrm{Band}(\widetilde{\Pi}_{m\pm 1}) \subset \mathbb{R} \times [0, W]$ is horizontally unbounded on $\mathbb{R}$, the unrestricted nearest neighbor $q^*_\infty \in \mathrm{Band}(\widetilde{\Pi}_{m\pm 1})$ of any skipped $p \in T_m$ has exact $\sigma_0$-averaged expected doubled distance
   $$\frac{1}{2}\mathbb{E}\big[2 D(p, \widetilde{B}_{m+1} \cup \widetilde{I}_{m+1})\big] + \frac{1}{2}\mathbb{E}\big[2 D(p, \widetilde{I}_{m+1})\big] \le \frac{1}{2}(c_{\mathrm{top}, D} + c_{\mathrm{top}, D_{\mathrm{safe}}}) \le \text{side}[N_y - 1],$$
   and symmetrically $\le \text{side}[0]$ for $B_m$, where for distance $\delta$ to an unbounded parallel band $[b_{\mathrm{lo}}, b_{\mathrm{hi}}]$ of thickness $H = b_{\mathrm{hi}} - b_{\mathrm{lo}}$, $\mathbb{E}[D] = d_0 + \int_0^\infty e^{-A(d_0 + t)}\,dt$ with $d_0 = \delta + b_{\mathrm{lo}}$, $A(r) = \mathrm{cap}(r, d_0) - \mathrm{cap}(r, d_1)$, and $dA/dr \ge 2H$ for $r \ge d_1$ (matching `c12a_table_audit.c` exactly).
5. **Finite-prefix coupling, fallback rule, and unconditional deterministic-slab $o(n)$ bound**: With deterministic horizon $M_n := \lceil W\sqrt{n} + 4(W\sqrt{n})^{2/3} \rceil$, define two deterministic cutoffs bracketing $\mathbb{E}[X_{m,M_n}] = M_n/W$:
   $$X_{\mathrm{lo}} := \sqrt{n} + 2 W^{-1}(W\sqrt{n})^{2/3}, \qquad X_{\mathrm{hi}} := \sqrt{n} + 6 W^{-1}(W\sqrt{n})^{2/3},$$
   and the good-horizon event $\mathcal{G}_n := \bigcap_{m=0}^{K+1} \{ X_{\mathrm{lo}} \le X_{m, M_n} \le X_{\mathrm{hi}} \}$. By Gamma/Chernoff bounds, $\mathbb{P}(\mathcal{G}_n^c) \le 2(K+2) e^{-\Omega(n^{1/6})}$; on $\mathcal{G}_n^c$, a naive deterministic tour of $[0, \sqrt{n}]^2$ contributes $O(n e^{-\Omega(n^{1/6})}) = o(1)$. On $\mathcal{G}_n$, every retained point $p = (x_p, y_p) \in (B_m \cup T_m)$ among the first $M_n$ arrivals of interior strip $S_m$ ($1 \le m \le K$) lies in $[0, X_{\mathrm{hi}}]$, and $X_{m,M_n} \ge X_{\mathrm{lo}} > \sqrt{n}$ holds for all $0 \le m \le K+1$. Let $H_0 := 0.85 W = 2.0825$ be the thickness of each safe interior $I_m$. For each policy side-skip $p$, let $q^*_\infty$ be its unrestricted nearest neighbor in the coupled unbounded band $\mathrm{Band}(\widetilde{\Pi}_{m\pm 1})$ (thickness $H \ge H_0 = 2.0825$). If $x(q^*_\infty) \in [0, X_{m\pm 1, M_n}]$ (so $q^*_\infty$ is a real point among the first $M_n$ arrivals of $S_{m\pm 1}$), attach $p$ to $q^*_\infty$ by a doubled edge. Otherwise — i.e., if $x(q^*_\infty) < 0$ (in the $x < 0$ extension) or $x(q^*_\infty) > X_{m\pm 1, M_n}$ — apply the **left-interior fallback**: attach $p$ by a doubled edge of length $d_{\mathrm{fb}}(p)$ to the rightmost point $q_{\mathrm{fb}}(p)$ of $I_m \cap [0, x_p)$ (or $L_m$, which has initial degree $1$ and is never skipped, if empty), preserving even degree, acyclicity, and membership in the first $M_n$ arrivals of $S_m$. Because $2\|p - q^*_\infty\| \ge 0$, each policy skip's realized cost satisfies
   $$\mathbf{1}_{\{\text{success}\}}\, 2\|p - q^*_\infty\| + \mathbf{1}_{\{\text{fallback}\}}\, d_{\mathrm{fb}}(p) \le 2\|p - q^*_\infty\| + \mathbf{1}_{\{\text{fallback}\}}\, d_{\mathrm{fb}}(p).$$
   In expectation, summing the first term over all policy skips pays at most the bin-averaged table charge `side[0]`/`side[Ny-1]` (item 4), absorbed directly into the adapted Bellman sum (§3.4). To bound the fallback term without conditioning on $M_n$, note that on $\mathcal{G}_n$ every retained skip has $x_p \in [0, X_{\mathrm{hi}}]$ and $d_{\mathrm{fb}}(p) \le 2(W + E_p)$ pointwise (since $0 \le x(L_m) \le x_p$), where $E_p := \inf\{x_p - x : (x,y) \in \widetilde{I}_m,\, x < x_p\} \sim \mathrm{Exp}(H_0)$ on the coupled unbounded safe interior $\widetilde{I}_m$ is unconditionally independent of $B_m \cup T_m$ and $\widetilde{\Pi}_{m\pm 1}$ (with $\mathbb{E}[2(W + E_p)] = 2(W + 1/H_0) = O(1)$). Summing unconditionally over *all* outer points $p \in (B_m \cup T_m) \cap [0, X_{\mathrm{hi}}]$ across three deterministic slabs:
   - **Interior slab $J_{\mathrm{int}} := [2\log n,\, X_{\mathrm{lo}} - 2\log n]$**: On $\mathcal{G}_n$, $x(q^*_\infty) \notin [0, X_{m\pm 1, M_n}]$ implies $B(p, 2\log n) \cap \mathrm{Band}(\widetilde{\Pi}_{m\pm 1}) = \emptyset$ (independent of $S_m$). For $\log n > 2W$, this disk contains $[x_p - \log n, x_p + \log n] \times \mathrm{Band}(\widetilde{\Pi}_{m\pm 1})$ of area $2H\log n$, giving fallback probability $\le n^{-2H} \le n^{-2H_0} = n^{-4.165}$ and unconditional Mecke expectation $O(\sqrt{n}\cdot n^{-4.165})$ per strip ($o(1)$ total).
   - **Left slab $J_{\mathrm{L}} := [0, 2\log n]$** (covering $x(q^*_\infty) < 0$): Unconditional Mecke expectation over $(B_m \cup T_m) \cap J_{\mathrm{L}}$ is $O(\log n)$ per strip ($O(\sqrt{n}\log n)$ total).
   - **Right slab $J_{\mathrm{R}} := [X_{\mathrm{lo}} - 2\log n,\, X_{\mathrm{hi}}]$**: Deterministic width $X_{\mathrm{hi}} - X_{\mathrm{lo}} + 2\log n = 4 W^{-1}(W\sqrt{n})^{2/3} + 2\log n = O(n^{1/3})$, giving unconditional Mecke expectation $O(n^{1/3})$ per strip using the unconditional rate $H_0$ of $I_m$.
   Across $K = \Theta(\sqrt{n})$ interior strips plus the $\mathcal{G}_n^c$ exception, total expected fallback cost is $O(K(n^{1/3} + \log n)) = O(n^{5/6}) = o(n)$.

### 3.4 Deterministic-Horizon Closure, Connected Backbone-Plus-Spurs Graph, and De-Poissonization

1. **Deterministic-horizon telescoping (no optional stopping)**: On each interior strip $S_m$ ($1 \le m \le K$), run $\pi^*$ for the fixed deterministic horizon $M_n := \lceil W\sqrt{n} + 4(W\sqrt{n})^{2/3} \rceil$. Finite linearity of expectation telescopes $V$:
   $$\mathbb{E}\!\left[\sum_{t=1}^{M_n} \mathrm{cost}_t(\pi^*)\right] \le g M_n + \mathbb{E}[V(S_1) - V(S_{M_n+1})] \le g W\sqrt{n} + 4 g(W\sqrt{n})^{2/3} + g + \|V\|_\infty.$$
   On $\mathcal{G}_n$, $X_{m,M_n} \ge X_{\mathrm{lo}} > \sqrt{n}$, so all points of $S_m \cap ([0, \sqrt{n}] \times [0, W])$ lie in $\{1, \dots, M_n\}$ (extra points beyond $\sqrt{n}$ are shortcut out at the end).
2. **Outer padding strips, interior backbone-plus-spurs splicing, and serpentine joining**: On the two outer padding strips $S_0$ and $S_{K+1}$ (no MDP skips), simply join the first $M_n$ arrivals in horizontal order into a single path $P_m$ from $L_m = p_{m,1}$ to $R'_m = p_{m,M_n}$; each step has expected length $\le 1/W + W = O(1)$, contributing $2 M_n (1/W + W) = O(\sqrt{n})$ total expected length and connecting every anchor in $S_0$ or $S_{K+1}$ used by side-skips from $S_1$ or $S_K$. On each interior strip $S_m$ ($1 \le m \le K$), initial topology `(1, 0, 0, 0, 0, 0)` gives $L_m = p_{m,1}$ odd degree $1$, while every MDP action preserves linear-forest parity without cycles. After $M_n$ steps, the terminal $w = 6$ window contains one open endpoint $R_m$ linked back to $L_m$, $k \in \{0, 1, 2\}$ disjoint internal open paths $(a_1, b_1), \dots, (a_k, b_k)$, and $r \in \{0, \dots, 5\}$ degree-0 vertices $z_1, \dots, z_r$. Splice these sequentially onto $R_m$:
   $$R_m \to a_1 \leadsto b_1 \to \dots \to a_k \leadsto b_k \to z_1 \to \dots \to z_r =: R'_m.$$
   This adds $\le 5$ short window edges ($O(1)$ per strip, $O(\sqrt{n})$ total) and produces a **connected strip graph $G_m$ consisting of a backbone path $P_m$ from $L_m$ to $R'_m$ with attached doubled internal spurs**, covering every non-skipped point of $S_m$ with even degree everywhere except odd degree at $L_m, R'_m$ (degree $1$ in the skeleton path $P_m$). Link $P_0, P_1, \dots, P_{K+1}$ in alternating serpentine order ($R'_0\text{--}R'_1$, $L_1\text{--}L_2$, $R'_2\text{--}R'_3$, ...) and close the remaining outer pair by one perimeter edge of length $O(\sqrt{n})$. Because $X_{m,M_n} \sim \mathrm{Gamma}(M_n, W)$ has standard deviation $\Theta(n^{1/4})$, serpentine right-end joins total $\Theta(n^{3/4})$ across all strips, while the horizon allowance and fallback costs total $O(n^{5/6})$ in $[0, \sqrt{n}]^2$. Together with the depth-$\le 2$ doubled side attachments rooted on the backbones $P_0, \dots, P_{K+1}$, every retained vertex has even degree in **one connected spanning Eulerian multigraph** with zero isolated cycles. Eulerian shortcutting, deletion of auxiliary points outside $[0, \sqrt{n}]^2$, and rescaling by $1/\sqrt{n}$ back to $[0, 1]^2$ give
   $$\mathbb{E}[L_{\mathrm{Pois}}(N)] \le \frac{g n + O(n^{5/6}) + \Theta(n^{3/4}) + O(\sqrt{n}\log n)}{\sqrt{n}} = g \sqrt{n} + O(n^{1/3}).$$
3. **De-Poissonization**: Coupling $n$ i.i.d. uniform points in $[0, 1]^2$ with the $\mathrm{Poisson}(n)$ sample deletes or inserts $|N - n|$ points (deletion never increases tour length; inserting $m$ points adds $O(\sqrt{m})$). Since $\mathbb{E}[\sqrt{|N - n|}] = O(n^{1/4})$,
   $$\beta_2 = \lim_{n \to \infty} \frac{\mathbb{E}[L_n]}{\sqrt{n}} \le \lim_{n \to \infty} \frac{g\sqrt{n} + O(n^{1/3}) + O(n^{1/4})}{\sqrt{n}} = g.$$

---

## 4. Verification Architecture and Scope

1. **Table Builder (`c12a_em_tables.py`)**: Builds `t_w6_Ng6_Ny11_W245.bin` ($159$ topologies, $833$ actions, probabilities, `2way_sym` side costs, $1{,}128{,}930$ distance entries; Python 3 + NumPy).
2. **Table Auditor (`c12a_table_audit.c`)**: Parses rational cutpoints into outward binary64 enclosures, enforces outer-only `skip_mask`, verifies exact $u_k + u_{N_y-k} = 1$, encloses $W \pm 1\text{ ULP}$, verifies `(pg+1e-14)_dn`/`(py+1e-14)_dn`, audits side-strip integrals and all $1{,}128{,}930$ distances via signed-term-safe moments, dyadic $h = 2^{-6}$ convolution, outward height intervals, and zero `libm` rounding trust (`sqrt`, alternating-Taylor `exp`, half-angle `acos`, Machin $\pi/2$).
3. **CPU Constructor (`c12a_strip_mdp_cpu.c`)**: C11/`pthreads` block Gauss–Seidel solver; enforces outer-only `skip_mask`, quantizes $V$ to dyadic `uint16/4096`, and reports a candidate `FE_UPWARD` residual with `!isfinite` rejection.
4. **Separately Written Verifier (`verify_c12a.c`)**: C11/`pthreads`; enforces outer-only `skip_mask`, validates `trans_off` bounds (`trans_off[0]=0`, monotone, `trans_off[T]=total_acts`) before indexing `acts[]`, re-enumerates all $159$ topologies and $833$ actions, parses `g_claim` under `FE_DOWNWARD`, checks finiteness/nonnegativity and the adapted Bellman inequality across all $18{,}101{,}898{,}144$ retained states under per-thread `FE_UPWARD`, and runs five perturbation checks (`--nc`, including cycle injection and malformed `trans_off`). The $36.20\text{ GB}$ witness is omitted and regenerable by `c12a_strip_mdp_cpu`.

---

## 5. References

- **[BHH1959]** J. Beardwood, J. H. Halton, J. M. Hammersley. *The shortest path through many points*. Proc. Cambridge Philos. Soc. 55(4) (1959), 299–327. DOI: `10.1017/S0305004100034095`.
- **[S2015]** S. Steinerberger. *New bounds for the traveling salesman constant*. Adv. in Appl. Probab. 47(1) (2015), 27–36. DOI: `10.1239/aap/1427814579`.
- **[YC2023]** J. Yu, J. G. Carlsson. *A new upper bound for the Euclidean TSP constant*. Preprint, Optimization Online (June 2023, reporting $< 0.90304$); published in *INFORMS Journal on Computing* (2026, reporting $0.9038$), DOI: `10.1287/ijoc.2024.0538`.
- **[GG2026]** J. Gaudio, C. K. Guan. *An improved upper bound for the Euclidean TSP constant using band crossovers*. Preprint, `arXiv:2602.11250` (2026).
- **[DC2026]** Z. Dong, J. Cao. *New bounds for the Euclidean TSP constant*. Preprint, `arXiv:2610.02809` (2026).
- **[O2026]** D. O'Keefe. *An upper bound for the Euclidean travelling salesman constant*. Preprint & code (`github.com/devinokeefe/travelling-salesman-constant-bounds`, commit `f5d1842`, 2026).
- **[Kir2026b]** W. Kirschenman. *A rigorous upper bound for the Beardwood–Halton–Hammersley Euclidean TSP constant via sliding-window Poisson MDP* (`0.845488771640*`, `github.com/willk30/optimization-certificates`, commit `ab5bedb`, 2026).
- **[O2026b]** D. O'Keefe. *Certified bounds on the planar Euclidean travelling salesman constant* (`0.844356219167*`, release `bhh-2026-11-23`, 2026).
- **[KC2026]** Ö. B. Kır, B. Çetin. *Bounds $0.6656 \leq \beta \leq 0.8356$ for the Euclidean traveling salesman constant*. Preprint (draft 28 Nov 2026, rev. 30 Nov 2026); code & certificate (`github.com/ozgunbaris/bhh-tsp-bounds`, releases `v1.2`/`v1.4`, commit `0790699`, 10 Dec 2026), DOI: `10.5281/zenodo.24704779`.
