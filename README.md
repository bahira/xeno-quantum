# XENO quantum

A sparse state-vector quantum circuit simulator that runs the Hadamard
evolution in compressed space.

[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

## Measured (from the Linux run)

```
20-qubit circuit (2^20 states) : 1.5 KiB RAM for the compressed state (vs 8 MiB)
                                 unit norm 1.000000
15-qubit Grover with Hölder pruning : 99.6% states pruned, |21845> found
```

## Honest scope

- This is a **simulator**, not quantum hardware. It reproduces a state vector on
  a classical machine.
- "1.5 KiB vs 8 MiB" is a compressed-state figure for a specific circuit
  (mostly-zero amplitudes), not a general 20-qubit simulation.
- The code lives inside `top20.c` (20 miracles in one binary); this repo keeps
  the whole program so the quantum sections can be extracted.

## Build and run

```bash
gcc -O3 -mavx2 -mbmi2 -mfma -ffp-contract=off -fopenmp top20.c -lm -lpsapi -o top20
./top20
```

Verified on Windows 2C/4T: 20/20 miracles complete, RC=0.

## Verified here (Windows 10, MinGW gcc 15.2, 2C/4T)

Built with the command above and ran: `20/20 MIRACLES COMPLETE IN 7.52 s |
PEAK OS RAM VmHWM = 105.9 MiB | EXIT RC = 0`. The quantum lines are:

```
[#15] 20-Qubit (2^20 = 1M states) Compressed Hadamard Circuit : 1.5 KiB RAM vs 8 MiB | Norm=1.000000
[#10] RoPE KV-Cache Hoelder Pruning (32K ctx, D=64)           : Pruned=98.44% (8/512 kept) | Recall=8/8
```

So the "1.5 KiB vs 8 MiB, unit norm" claim is reproduced. The README's Grover
line ("15-qubit Grover with Hölder pruning: 99.6% states pruned, |21845> found")
is **not** produced by this binary: `top20.c` contains no Grover code. Treat
that line as unverified.

## SU(4) Center-Modulo-ℤ₄ MITM & T-Count Pareto Compiler (`su4_mitm_compiler.c`)

Standalone pure C99 compiler (zero dependencies beyond `libc` + `libm`) adapted from [`xeno-algebraic-jewels`](https://github.com/bahira/xeno-algebraic-jewels). Because $\mathfrak{su}(4)$ is traceless, projecting the trace onto the center $\mathbb{Z}_4 = \{1, i, -1, -i\}$ loses only $O(\epsilon^6)$ near target gates; triangle inequality bounds $\|U_A U_B - \mu_A \mu_B\|_F \le R_A + R_B$ certify exact retrieval and zero-rebuild Dinkelbach T-count Pareto sweeps.

```bash
gcc -O3 -march=native -std=gnu11 -Wall -Wextra -Werror su4_mitm_compiler.c -lm -o su4_mitm_compiler
./su4_mitm_compiler
```

Measured (WSL Ubuntu `gcc 13.3 -O3 -march=native -Werror`, also ASAN/UBSAN clean):

| Benchmark (`512×512` = 262,144 pairs) | MITM (ms) | BF (ms) | Speedup | Blocks Opened | Exact? |
| :--- | ---: | ---: | ---: | ---: | :---: |
| Coset MITM (`512×512`) | **0.218** | 9.14 | **41.92×** | 1 / 1,024 | YES (`fid=0.999988`) |
| Dinkelbach Pareto (`c_T=2.0`) | **0.572** | 9.41 | **16.45×** | 9 / 1,024 | YES (`T=2`) |
| Dinkelbach Pareto (`c_T=0.5`) | **0.517** | 9.39 | **18.15×** | 9 / 1,024 | YES (`T=2`) |
| Real Clifford+T BFS (`512×512`) | 8.281 | 8.99 | 1.09× | 1,014 / 1,024 | YES (`fid=1.0, T=3`) |

*Honest note:* On the 512-gate BFS Clifford+T library, metric pruning just begins (`10/1,024` blocks pruned, `1.09×`).

### Deeper T-Count Stratified Compiler (`su4_clifford_compiler.c`)

Grows the real 2-qubit Clifford+T BFS library to **`1,024` unique gates modulo $\mathbb{Z}_4$** (`1,048,576` composed circuits, built in `14.8 ms`, `max T=3`), stratifies blocks by exact `T`-count before leader clustering, and runs exact Dinkelbach Pareto sweeps:

| `c_T` (`1024²` = 1.05M circuits) | MITM (ms) | BF (ms) | Ratio | Blocks Opened | Exact? |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `0.5` | 44.46 | 37.32 | 0.84× | **4,978 / 12,288 (40.5%)** | YES (`fid=0.8536, T=0`) |
| `2.0` | 43.62 | 36.45 | 0.84× | **4,978 / 12,288 (40.5%)** | YES (`fid=0.8536, T=0`) |
| `8.0` | 133.84 | 37.81 | 0.28× | 7,666 / 12,288 (62.4%) | YES (`fid=0.8536, T=0`) |

Stratification cuts **59.5% of block-pairs** on real discrete Clifford+T gates; however, because `avg_r = 2.56` across 3 Dinkelbach iterations, wall-clock stays below brute force (`0.28×–0.84×`) — motivating the explicit $C_2$ quotient below.

### Exact 2-Qubit Clifford Quotient (`|C_2| = 11,520`) — `su4_c2_quotient.c`

Phase 2 pure C99 compiler enumerating **all 11,520 elements of $C_2 \subset PSU(4)$** via an exact 20-bit Pauli-conjugation symplectic tableau (`|Sp(4, F_2)| = 720`, `|C_1 × C_1| = 576`, index `20`, `max_unitarity_err = 4.22e-15`, `closure = PASS` in `50.6 ms`). Computes exact quotient fidelity $F_{C_2}(U, V) = \max_{C \in C_2} |\mathrm{Tr}(C^\dagger U V^\dagger)| / 4$ via **`720 × WHT16`** (`max|fast − brute| = 4.44e-16`, `6.18×` faster).

```bash
gcc -O3 -std=gnu11 -Wall -Wextra -Werror su4_c2_quotient.c -lm -o su4_c2_quotient
./su4_c2_quotient
```

Measured (WSL Ubuntu `gcc 13.3 -O3 -Werror`, also ASAN/UBSAN clean):

- **Canonical left-$C_2$ cosets (Pauli-$T$ layers, built in `13.1 ms`):** `T=0: 1`, `T=1: 15`, `T=2: 165` (`≤2: 181`), `T=3: 1,695` (`≤3: 1,876`).

| Benchmark | Circuit Space | Latency | Speedup vs Exhaustive $F_{C_2}$ | Exact? |
| :--- | ---: | ---: | ---: | :---: |
| Exact $T$-optimal MITM (`T ≤ 4`) | **377,406,720** | **0.850 ms** | **1,515.04×** (`~1.3 s` BF) | **20/20** (`F=1.0`) |
| Exact $T$-optimal MITM (`T ≤ 5`) | **3,911,685,120** | **0.831 ms** | — (O(1) coset-hash lookup) | **10/10** (`F=1.0`) |
| Approx B&B $C_2$ Pure-Fid (`181²`) | 377M eq. | 1,332.5 ms | 0.98× (`144/144` blks) | YES (`F=0.975798, T=4`) |
| Approx Dinkelbach `c_T=0.5 / 2.0 / 8.0` | 377M eq. | 1,358–1,954 ms | 0.67–0.96× (**`146/432 = 33.8%` blks**) | YES (`F=0.8946, T=0`) |

*Honest conclusion:* Quotienting by $C_2$ cuts average cluster radius by **`−55.4%` (`avg_r: 2.56 → 1.143`)** and powers **`1,515×` exact $T$-optimal synthesis over 3.91 billion `Clifford+T` circuits in `< 1 ms`** via $O(1)$ adjoint-channel coset hashing. For *approximate* continuous-target B&B on only `181` cosets with `BS=16`, `avg_rA + avg_rB = 2.285` still spans much of $SU(4)/C_2$, so pruning reaches `66.2%` of Dinkelbach blocks without beating wall-clock brute force (`0.67–0.98×`).

### Finite Subgroup Saturation Certificate (`subgroup_saturation_cert.c`)

Computes level-by-level subgroup growth and exact quotient residual $\log_2(|C_2| / |\langle S \rangle_m|)$ inside `|C_2| = 11,520`, stopping cleanly at $|\langle S \rangle_{m+1}| = |\langle S \rangle_m|$ (ASAN/UBSAN + `-O3 -Werror` clean):

| Candidate Gate Set | Final Order | Sat. Depth | Residual (bits) | Certificate |
| :--- | ---: | ---: | ---: | :---: |
| `{H0, H1, S0, S1}` | 576 | 12 | `4.3219` | `INCOMPLETE` |
| `{H0, H1, S0, S1, SWAP}` | 1,152 | 13 | `3.3219` | `INCOMPLETE` |
| `{X0, Z0, X1, Z1, CNOT}` | 32 | 4 | `8.4919` | `INCOMPLETE` |
| `{H0, H1, S0, S1, CNOT}` | **11,520** | 13 | **`0.0000`** | **`CERTIFIED_COMPLETE`** |

## License

MIT.
