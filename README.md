# Beardwood–Halton–Hammersley Planar Euclidean TSP Constant Upper Bound (`C_12a`)

This package provides a self-contained multi-threaded C11/POSIX CPU constructor, a separately written C11 certified-interval Edmundson–Madansky table auditor, a separately written C11/POSIX Bellman verifier, and a Python/NumPy table builder for the upper bound

$$
\beta_2 = C_{12a} \le \frac{2085559}{2500000} = 0.8342236^*
$$

for the Beardwood–Halton–Hammersley planar Euclidean TSP constant (`teorth/optimizationproblems`, `constants/12a.md`), using a window-6 strip-TSP Markov decision process with vertical reflection symmetry ($N = 18{,}101{,}898{,}144$ retained states — partial $6/11$ first-bin reflection reduction of the $33{,}186{,}813{,}264$ full states by restricting $y_0 \in \{0, \dots, 5\}$ out of $N_y = 11$ height bins with middle bin $5$ fixed under reflection — $T = 159$ linear-forest topologies, $833$ actions, $W = 2.45$, $N_g = 6$, $N_y = 11$, `2way_sym`).

This lowers the bound by approximately $0.00137595$ compared with the prior starred upper bound $0.8356^*$ ($g = 0.8355995493792606$) of Kır and Çetin (`[KC2026]`, preprint rev. 30 Nov 2026, `github.com/ozgunbaris/bhh-tsp-bounds` commit `0790699`, DOI `10.5281/zenodo.24704779`), building on the band-crossover / strip-MDP line of `[GG2026]`, `[O2026]`, `[Kir2026b]`, and `[KC2026]`.

> **Verification status & dependencies**: Computer-assisted Markov decision process certificate (`*` not formally checked in a proof assistant). Building and running the pipeline requires a 64-bit POSIX C11 compiler (`gcc`/`clang` with `pthreads` and hardware IEEE-754 directed rounding) plus **Python 3 with `NumPy`** (required by `c12a_em_tables.py`). The $36.20\text{ GB}$ binary potential witness (`uint16_t` scaled by $4096$) is omitted from this source archive; see the regeneration recipe and recorded CPU validation runs below.

## Files

- `c12a_em_tables.py` — Python/NumPy table constructor computing Edmundson–Madansky convex-order edge distance upper bounds, cycle-free `2way_sym` side-strip costs, and linear-forest topology transitions (deterministic on a given platform/NumPy build; cross-platform SIMD reduction may vary by 1 ULP, and every generated table is audited independently by `c12a_table_audit --nc`).
- `c12a_table_audit.c` — Separately written pure C11 certified-interval table auditor (`FE_UPWARD`/`FE_DOWNWARD`, exact rational cutpoint & symmetry check, strict outer-only `skip_mask` validation, signed-term-safe truncated moments, exact dyadic $h = 2^{-6}$ convolution, outward convex-combination height intervals, and self-contained hardware-squared `sqrt` + Taylor-interval `exp`/`acos`/Machin $\pi/2$ with zero `libm` rounding trust; `--nc` enables perturbation checks).
- `c12a_strip_mdp_cpu.c` — Multi-threaded C11/POSIX CPU block Gauss–Seidel relative value-iteration constructor (enforces outer-only `skip_mask`, loads serialized transitions, quantizes to dyadic `uint16/4096`, and reports a candidate `FE_UPWARD` Bellman residual with explicit `!isfinite` rejection; authoritative numerical certification rests with `c12a_table_audit` and `verify_c12a`).
- `verify_c12a.c` — Separately written standalone C11/POSIX CPU `FE_UPWARD` Bellman verifier (enforces outer-only `skip_mask`, validates serialized `trans_off` row-offset bounds before indexing `acts[]`, independently re-enumerates all linear-forest topologies and cycle-free actions, parses `g_claim` under `FE_DOWNWARD`, computes `FE_UPWARD` probability padding, checks finiteness/nonnegativity, checks thread lifecycle, and runs five perturbation checks under `--nc`, including cycle-closing action injection and malformed `trans_off` rejection).
- `Makefile` — Builds all three C11 binaries with strict IEEE-754 rounding flags (`-fno-fast-math -ffp-contract=off -frounding-math`).
- `PROOF.md` — Complete mathematical proof of the adapted post-observation Bellman reduction, `2way_sym` joint realization, finite-strip closure, de-Poissonization transfer, and references.
- `SHA256SUMS.txt` — SHA-256 manifest for all tracked files.

## Build and Exact-Rational Table Verification

```bash
make
python3 c12a_em_tables.py t_w6_Ng6_Ny11_W245.bin 6 2.45 \
    custom:0,0.16,0.44,0.82,1.30,1.90 6 edge0.075 11 2way_sym 1
./c12a_table_audit t_w6_Ng6_Ny11_W245.bin \
    0,4/25,11/25,41/50,13/10,19/10 \
    0,3/40,61/360,95/360,129/360,163/360,197/360,231/360,265/360,299/360,37/40,1 \
    2way_sym --nc
```

The regenerated `t_w6_Ng6_Ny11_W245.bin` verifies exact rational reflection symmetry $u_k + u_{11-k} = 1$, exact outer-only `skip_mask = 0x401`, and passes `c12a_table_audit --nc` (zero `libm` rounding trust) across all `1,128,930` distance entries (`failures = 0`, `min_margin >= +1.208e-7`, `side margin >= +1.400e-4`). (Exact table SHA-256 can vary by 1 ULP across NumPy/SIMD builds; every generated table is independently certified by `c12a_table_audit --nc`.)

### Reduced-Grid End-to-End Test (`w=5, Ng=5, Ny=7`, ~30 s on 32 CPU threads, ~16 MB RAM)

The exact same sources run end-to-end from all-zero initialization for 80 full sweeps and pass separately written table audit, Bellman verification (`viol = 0`), and `5/5` perturbation checks:

```bash
python3 c12a_em_tables.py t_w5_Ng5_Ny7.bin 5 2.45 custom:0,0.22,0.65,1.25,1.95 5 edge0.08 7 2way_sym 1
./c12a_table_audit t_w5_Ng5_Ny7.bin 0,0.22,0.65,1.25,1.95 0,0.08,0.248,0.416,0.584,0.752,0.92,1 2way_sym --nc
./c12a_strip_mdp_cpu t_w5_Ng5_Ny7.bin 80 1 w5_Ng5_Ny7 0.90 1 32
./verify_c12a t_w5_Ng5_Ny7.bin w5_Ng5_Ny7.v16 1 0.849613308 32 1 --nc
```

### Full-Scale `w=6, Ng=6, Ny=11` Regeneration Recipe

Full-scale witness generation (`18,101,898,144` canonical states, `36.20 GB` `uint16_t` table) requires approximately `48–64 GiB` host RAM (`~34.2 GiB` measured peak RSS). On a 32-thread CPU, each block Gauss–Seidel sweep takes `~10 min` and the final `FE_UPWARD` certification pass takes `~13–15 min`, so an 80-sweep regeneration from all-zero takes approximately `13–14 hours`:

```bash
./c12a_strip_mdp_cpu t_w6_Ng6_Ny11_W245.bin 80 1 w6_Ng6_Ny11_W245 0.90 1 32
./verify_c12a t_w6_Ng6_Ny11_W245.bin w6_Ng6_Ny11_W245.v16 1 0.8342236 32 1 --nc
```

### Recorded CPU Validation Summary

All tests below were executed on 32 CPU threads. Items 1–2 were executed with the current binaries built by `make` and are reproducible directly from this archive in ~3.5 minutes total (`184.48 s` for the zero-`libm`-trust `w=6` table audit plus `~30 s` for the `w=5` end-to-end run). Items 3–4 are previously recorded full-scale runs on the same mathematical Bellman operator, executed with the prior build before adding the defensive `trans_off` bounds check and the fifth perturbation check (with item 4 using `--init-witness` on the omitted 36.20 GB witness file):

1. **Full-size table build and certified-interval audit**: `c12a_em_tables.py` built `t_w6_Ng6_Ny11_W245.bin` (`T = 159`, `833` actions, `1,128,930` distance entries); `c12a_table_audit --nc` (zero `libm` rounding trust) verified exact rational reflection symmetry `u_k + u_{11-k} = 1`, exact outer-only `skip_mask = 0x401`, and passed all `1,128,930` entries (`failures = 0`, `min_margin >= +1.208e-7`, `side margin >= +1.400e-4`, `NC_table` rejected, `184.48 s`).
2. **Reduced-grid full-round run** (`w=5, Ng=5, Ny=7, sym_y=1, N = 7,031,500`, 80 sweeps from all-zero): `c12a_table_audit --nc` passed (`38,220` entries, `failures = 0`); `c12a_strip_mdp_cpu` completed 80 sweeps + candidate `FE_UPWARD` residual (`15 MiB` peak RSS) yielding candidate `max_g = 0.849612307941 < 0.849613308` (diagnostic `min_g = 0.849340391439`); `verify_c12a --nc` confirmed `T = 41, acts = 168`, `neg_v_err = 0`, `viol = 0`, certified `FE_UPWARD` `max_g = 0.849612307941 <= 0.849613308`, and `5/5` perturbation checks rejected (including malformed `trans_off` rejection).
3. **Full-size all-zero single sweep** (`N = 18,101,898,144`, `36.20 GB`, `--skip-cert`, prior build): completed 1 full sweep in `9m53s` (`34.15 GiB` peak RSS, `V in [0.000, 6.250]`, exit 0), exercising full-scale allocation and one Gauss–Seidel pass (certification disabled).
4. **Full-size warm-start fixed-point check** (`N = 18,101,898,144`, `--init-witness` on the omitted 36.20 GB witness, 1 Gauss–Seidel sweep + candidate residual + disk dump, prior build): completed in `23m39s` (`34.15 GiB` peak RSS), preserving `max_g = 0.834223590829 < 0.8342236` (diagnostic `min_g = 0.833922800544`, `V_shifted in [0.000, 11.2251]`). Separately written `verify_c12a --nc` (prior build, prior to the defensive `trans_off` check) on the dumped 36.20 GB witness completed in `14m47s` (`33.73 GiB` peak RSS) with `T = 159, acts = 833`, `neg_v_err = 0`, `viol = 0`, certified `FE_UPWARD` `max_g = 0.834223590829 < 0.8342236`, and `4/4` perturbation checks rejected.

## AI Assistance

Prepared with AI assistance.

---

## License

This work is licensed under [CC-BY-NC-SA-4.0](LICENSE) (Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International).
