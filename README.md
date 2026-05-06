# sieve2dmono

A high-performance experimental 2D lattice siever for a one side Number Field Sieve (NFS). This repository contains tools for generating sieve bases and performing lattice sieving with integrated cofactorization.

## Overview

This project implements:

- A **2D lattice siever** using special-q techniques
- Efficient **radix-sorted bucket sieving**
- Integrated **trial division + cofactorization** (Pollard p-1 and ECM variants)
- Support for **GMP big integers** and optional `int128` fast paths

The code is tuned for performance (`-O3`, `znver2` target) and intended for experimentation with NFS-style relation collection.

---

## Repository Contents

- `sieve2dmono.cc` - Main sieving program
- `makesievebasemono.cc` - Factor base generator
- `mpz_poly.*`, `intpoly.*` - Polynomial arithmetic
- `L2lu64.*` - LLL-style lattice reduction (L2 algorithm)
- `factorsmall.*` - Small factor handling
- `countcc.py` - Utility script (likely for counting relations)
- `*.monopoly`, `*.sb` - Example polynomial and sieve base files
- `run*` -Sample output runs

---

## Build

### Requirements

- `g++` with C++11 support
- GMP (`libgmp`, `libgmpxx`)
- `libquadmath`

### Compile

```bash
make
```

This builds:

- `sieve2dmono`
- `makesievebasemono`

### Debug build

```bash
make debug
```

### Clean

```bash
make clean
```

---

## Usage

### 1. Generate Sieve Base

```bash
./makesievebasemono polyfile.monopoly sbb sievebasefile t
```

**Arguments:**

- `polyfile.monopoly` - Polynomial input file
- `sbb` - Sieve bound parameter
- `sievebasefile` - Output factor base file
- `t` - Threshold parameter

---

### 2. Run 2D Lattice Sieve

```bash
./sieve2dmono inputpoly fb imin q_min q_max lpb th0 cofbits Abits Bbits switchab
```

**Arguments:**

- `inputpoly` - Polynomial file
- `fb` - Factor base file
- `imin` - Starting index in factor base
- `q_min`, `q_max` - Range of special-q primes
- `lpb` - Large prime bound
- `th0` - Sieving threshold
- `cofbits` - Cofactorization smoothness bound (in bits)
- `Abits`, `Bbits` - Lattice dimensions (log2)
- `switchab` - Swap roles of a/b (0 or 1)

---

## Example

```bash
make
./makesievebasemono c90.monopoly 100000 fb.out 20
./sieve2dmono c90.monopoly fb.out 10 100000 200000 32 20 20 10 10 0
```

---

## Output

The siever prints:

- Progress per special-q
- Number of sieve hits and candidates
- Relations in the format:

```text
a,b:factor1,factor2,...
```

These correspond to valid NFS relations after cofactorization.

---

## Notes

- Requires **128-bit integer support** (`__int128`)
- Optimized for modern x86-64 CPUs (Zen2 tuning)
- Currently supports **single-side sieving**
- Factor base parsing assumes a specific `.sb` format

---

## Disclaimer

This is experimental research code. It is not production-hardened and may require adaptation for large-scale NFS jobs.

---

## License

(Todo)

---

## Author

Oisin Robinson (for 'tis me)

