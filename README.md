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

## License

MIT.
